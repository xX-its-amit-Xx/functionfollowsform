from concurrent.futures import ThreadPoolExecutor
import json

import pytest

from variantbox.lab import LabError, LandscapeLab
from conftest import finish, post, pre


def test_no_free_measurements(landscape):
    _, lab = landscape
    session = lab.create_run()
    rid = session["run_id"]
    assert lab.observations(rid) == []
    variant = sorted(lab.menu)[0]
    assert lab.purchase(rid, variant)["status"] == "wrong_state"
    assert lab.budget(rid)["spent"] == 0


def test_matching_pre_and_post_required(ready):
    _, lab, rid, engine = ready
    first, second = sorted(lab.menu)[:2]
    assert lab.purchase(rid, first)["status"] == "pre_entry_required"
    entry = pre(lab, rid, first)
    assert lab.purchase(rid, second, entry)["status"] == "pre_entry_required"
    result = lab.purchase(rid, first, entry)
    assert result["charge"] == 1
    assert {o["variant_id"] for o in result["observations"]} == {first}
    assert lab.purchase(rid, second)["status"] == "update_required"
    with pytest.raises(LabError):
        lab.submit(rid, engine.predictions())
    with pytest.raises(LabError):
        lab.append_note(rid, {"phase": "post", "result_event_id": "another_result", "revision": "Change it."})
    post(lab, rid, result)
    with pytest.raises(LabError, match="checkpoint"):
        pre(lab, rid, second)


def test_concurrent_retry_charges_once(ready):
    cfg, lab, rid, _ = ready
    variant = sorted(lab.menu)[0]
    entry = pre(lab, rid, variant)
    other = LandscapeLab(cfg.path("public"), cfg.path("oracle_private"))
    try:
        with ThreadPoolExecutor(max_workers=8) as pool:
            results = list(pool.map(lambda i: (lab if i % 2 else other).purchase(rid, variant, entry), range(8)))
        assert sum(r["charge"] for r in results) == 1
        assert len({r["event_id"] for r in results}) == 1
        assert lab.budget(rid)["spent"] == 1
        assert len(lab.observations(rid)) == 1
    finally:
        other.close()


@pytest.mark.parametrize("mutation", ["missing", "duplicate", "extra", "nan", "infinity", "boolean"])
def test_reject_invalid_predictions(landscape, mutation):
    cfg, lab = landscape
    from variantbox.engine import LandscapeEngine
    predictions = LandscapeEngine(cfg.path("public")).predictions()
    if mutation == "missing":
        predictions.pop()
    elif mutation == "duplicate":
        predictions[-1] = dict(predictions[0])
    elif mutation == "extra":
        predictions[0]["variant_id"] = "X999Z"
    else:
        predictions[0]["score"] = {"nan": float("nan"), "infinity": float("inf"), "boolean": True}[mutation]
    with pytest.raises(LabError):
        lab.submit(lab.create_run()["run_id"], predictions)


def test_checkpoint_immutable_and_final_frozen(ready):
    _, lab, rid, engine = ready
    predictions = engine.predictions()
    assert lab.submit(rid, predictions)["cached"]
    predictions[0]["score"] += 1
    with pytest.raises(LabError, match="frozen"):
        lab.submit(rid, predictions)
    finish(lab, rid, engine.predictions())
    assert lab.submit(rid, engine.predictions(), "final")["cached"]
    with pytest.raises(LabError, match="frozen"):
        lab.append_note(rid, {"phase": "initial"})
    assert lab.purchase(rid, sorted(lab.menu)[0])["status"] == "wrong_state"


def test_missing_endpoints_and_invalid_calls(ready):
    _, lab, rid, _ = ready
    assert lab.purchase(rid, "INVALID")["status"] == "invalid"
    entirely_missing = next(iter(lab.variants-lab.menu))
    assert lab.purchase(rid, entirely_missing)["status"] == "not_measured"
    variant = next(v for v in lab.menu if len(lab._values[v]) == 1)
    result = lab.purchase(rid, variant, pre(lab, rid, variant))
    assert result["charge"] == 1
    assert sorted(o["status"] for o in result["observations"]) == ["not_measured", "observed"]


def test_notes_require_expected_outcomes_and_alternatives(ready):
    _, lab, rid, _ = ready
    with pytest.raises(LabError):
        lab.append_note(rid, {"phase": "pre", "planned_experiment": {"variant_id": sorted(lab.menu)[0]}})


def test_budget_exhausted(ready):
    _, lab, rid, engine = ready
    for variant in sorted(lab.menu)[:4]:
        result = lab.purchase(rid, variant, pre(lab, rid, variant))
        post(lab, rid, result)
        lab.submit(rid, engine.predictions())
    assert lab.budget(rid)["remaining"] == 0
    assert lab.purchase(rid, sorted(lab.menu)[5])["status"] == "budget_exhausted"


def test_runs_have_distinct_credentials_and_reveals(ready):
    _, lab, rid, _ = ready
    second = lab.create_run()
    with pytest.raises(PermissionError):
        lab.authenticate(rid, second["token"])
    first_variant = sorted(lab.menu)[0]
    lab.purchase(rid, first_variant, pre(lab, rid, first_variant))
    assert lab.observations(second["run_id"]) == []
    lab.authenticate(second["run_id"], second["token"])


def test_target_overrides_rejected(landscape):
    _, lab = landscape
    lab.manifest["role"] = "target"
    with pytest.raises(LabError):
        lab.create_run(engine={"anything": 1}, calibration=True)
