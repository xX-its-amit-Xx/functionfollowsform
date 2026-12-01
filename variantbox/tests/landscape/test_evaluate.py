import json

import numpy as np
import pandas as pd
import pytest

from variantbox.api import LocalClient
from variantbox.episode import run_episode
from variantbox.evaluate import evaluate, score
from conftest import finish, post, pre


def test_no_evaluation_before_submission(ready):
    cfg, _, rid, _ = ready
    with pytest.raises(PermissionError):
        evaluate(cfg, rid)


def test_checkpoint_specific_masks_and_early_stop(ready):
    cfg, lab, rid, engine = ready
    variant = next(v for v in sorted(lab.menu) if len(lab._values[v]) == 2)
    result = lab.purchase(rid, variant, pre(lab, rid, variant))
    post(lab, rid, result)
    # Deliberately keep the predictions fixed: changing the denominator must show no learning gain.
    finish(lab, rid, engine.predictions())
    report = evaluate(cfg, rid, bootstrap=0)
    curve = report["checkpoints"]
    assert curve[0]["scores"]["n_excluded_variants"] == 0
    assert curve[0]["scores"]["n_measurements"] == 453
    assert curve[1]["scores"]["n_measurements"] == 451
    assert curve[-1]["actual_spent"] == 1 and curve[-1]["carried_forward"]
    assert all(c["delta_macro_spearman"] == 0 for c in curve)
    assert report["audit"]["valid"]


@pytest.mark.parametrize("policy", ["static", "random", "diversity", "adaptive"])
def test_full_episode_shared_engine_replay(landscape, policy):
    cfg, lab = landscape
    session = lab.create_run(policy)
    result = run_episode(cfg.path("public"), LocalClient(lab, session), policy)
    assert result["credits_spent"] == (0 if policy == "static" else 4)
    report = evaluate(cfg, session["run_id"], bootstrap=4)
    assert report["audit"]["shared_engine_replay"]
    assert report["audit"]["valid"]
    assert len(report["checkpoints"]) == 4
    assert report["final"]["macro_spearman_ci95_residue_bootstrap"] is not None
    # Reruns are idempotent and cannot reopen the oracle budget.
    assert run_episode(cfg.path("public"), LocalClient(lab, session), policy)["already_submitted"]


def test_tampered_submission_rejected(ready):
    cfg, lab, rid, engine = ready
    finish(lab, rid, engine.predictions())
    lab.db.execute("UPDATE snapshots SET body='{}' WHERE run_id=? AND kind='checkpoint'", (rid,))
    with pytest.raises(ValueError, match="integrity"):
        evaluate(cfg, rid)


def test_tampered_truth_or_thresholds_rejected(ready):
    cfg, lab, rid, engine = ready
    finish(lab, rid, engine.predictions())
    path = cfg.path("evaluator_private")/"truth.json"
    truth = json.loads(path.read_text())
    truth["controls"]["activity"]["low"] = -99
    path.write_text(json.dumps(truth))
    with pytest.raises(ValueError, match="thresholds"):
        evaluate(cfg, rid)


def test_undefined_metrics_are_null():
    truth = pd.DataFrame([{"variant_id": str(i), "assay_id": "a", "score": 1.0} for i in range(4)])
    variants = pd.DataFrame([{"variant_id": str(i), "pos": i} for i in range(4)])
    result = score(truth.to_dict("records"), truth, {"a": {"low": 0.5, "high": 2}}, variants)
    assert result["macro_spearman"] is None
    assert result["per_assay"]["a"]["reduced"]["auprc"] is None


def test_gain_and_loss_rank_in_opposite_directions():
    truth = pd.DataFrame([{"variant_id": str(i), "assay_id": "a", "score": float(i)} for i in range(5)])
    variants = pd.DataFrame([{"variant_id": str(i), "pos": i} for i in range(5)])
    result = score(truth.to_dict("records"), truth, {"a": {"low": 1.5, "high": 2.5}}, variants)
    assert result["macro_spearman"] == pytest.approx(1)
    assert result["macro_auprc_reduced"] == 1
    assert result["macro_auprc_increased"] == 1


@pytest.mark.parametrize("after_purchase", [False, True])
def test_resume_interrupted_experiment(landscape, after_purchase):
    cfg, lab = landscape
    session = lab.create_run("adaptive")
    from variantbox.engine import LandscapeEngine
    lab.submit(session["run_id"], LandscapeEngine(cfg.path("public")).predictions())
    variant = sorted(lab.menu)[0]
    entry = pre(lab, session["run_id"], variant)
    if after_purchase:
        lab.purchase(session["run_id"], variant, entry)
    run_episode(cfg.path("public"), LocalClient(lab, session), "adaptive")
    result = evaluate(cfg, session["run_id"], bootstrap=0)
    assert result["credits_spent"] == 4
    assert result["audit"]["shared_engine_replay"]
