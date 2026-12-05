"""Tests for the episode harness. Run: uv run python -I tests/test_episode.py

Assert-and-print, no test framework. Exits non-zero on the first failure.

What is checked, in the order a run depends on it: the slice's measured properties,
split disjointness, the budget arithmetic, that no sealed value can reach the engine,
that the artifact schemas are byte-identical in their headers to the evaluator's own
fixtures, and that a fixed seed reproduces a run exactly.
"""

from __future__ import annotations

import csv
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from mechanismbox import dataset as ds  # noqa: E402
from mechanismbox import splits  # noqa: E402
from mechanismbox.oracle import BUDGET, Oracle  # noqa: E402
from mechanismbox.engine import Engine, PublicView, SealedLeak  # noqa: E402
from mechanismbox.policies import POLICIES  # noqa: E402
from mechanismbox.run import CHECKPOINTS, build_view, run_episode  # noqa: E402

TSV = Path(os.environ.get("MECHANISMBOX_TSV") or ROOT / "all_genes_mutation_hits.tsv")
# ADDED 2026-12-05 (D-283). This module reads TSV at IMPORT time, so when the file is absent
# pytest fails during COLLECTION and the whole suite reports an error rather than a skip. The
# file has never been in this repository - it is the Broad screen table that the project's own
# early STATE.md recorded as "Data access needed... (path, not in repo)". So these tests have
# been erroring since they were written, and running `pytest tests/test_route_bank.py` alone
# hid that for many ticks. Skipping with a stated reason is the honest state: the data is not
# mine to supply, and a skip says so where a collection error says only that something broke.
# Set MECHANISMBOX_TSV to the table's path to run these.
if not TSV.exists():  # noqa: E402
    import pytest  # noqa: E402
    pytest.skip(
        "needs the Broad screen table %s (set MECHANISMBOX_TSV); never present in this repo"
        % TSV.name, allow_module_level=True)

FIXTURES = Path(
    os.environ.get(
        "SANDBOX_EVAL",
        "/private/tmp/claude-501/-Users-hoangdang-Documents-ai-coscientist/"
        "808e6cee-2d1c-4903-9455-5805b8860bf3/scratchpad/ffform/sandbox_eval",
    )
) / "examples"

CHECKS = 0
TEMP = Path(tempfile.mkdtemp(prefix="episode-"))


def ok(label: str, detail: str = "") -> None:
    global CHECKS
    CHECKS += 1
    print(f"  ok  {label}{(' - ' + detail) if detail else ''}")


def raises(label: str, fn, exception, *, contains: str = "") -> None:
    try:
        fn()
    except exception as exc:
        assert contains in str(exc), f"{label}: message {str(exc)!r} lacks {contains!r}"
        ok(label, f"raised: {str(exc)[:80]}")
        return
    raise AssertionError(f"{label}: expected {exception.__name__}, nothing raised")


def header(path: Path) -> list[str]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return next(csv.reader(handle))


# -------------------------------------------------------------------- the slice

print("the BRCA1/BRCA2 slice has the properties the task states")
DATA = ds.load(TSV)
SUMMARY = ds.summary(DATA)
assert SUMMARY["variants"] == 332, SUMMARY["variants"]
assert SUMMARY["cells"] == 1992, SUMMARY["cells"]
assert SUMMARY["measured_pairs"] == 1986, SUMMARY["measured_pairs"]
ok("332 variants, 1992 cells, 1986 measured pairs", "6 cells have no value and stay missing")

assert SUMMARY["per_gene"] == {"BRCA1": 142, "BRCA2": 190}, SUMMARY["per_gene"]
ok("per-gene counts", str(SUMMARY["per_gene"]))

rates = SUMMARY["per_arm_hit_rate"]
assert all(0.32 <= rate <= 0.43 for rate in rates.values()), rates
ok("per-arm hit rate 32-43%", str(rates))

assert SUMMARY["n_hits_histogram"]["0"] == 171, SUMMARY["n_hits_histogram"]
assert SUMMARY["n_hits_histogram"]["6"] == 79, SUMMARY["n_hits_histogram"]
assert SUMMARY["grey_band_variants"] == 82, SUMMARY["grey_band_variants"]
ok("n_hits histogram and the 82-variant grey band", str(SUMMARY["n_hits_histogram"]))

assert all(v.mutation_type == "Missense" for v in DATA.variants.values())
ok("every variant is missense")

for measurement in DATA.measurements.values():
    assert measurement.hit == int(measurement.z <= -2.0), measurement
ok("disrupted is exactly z <= -2", "so AUPRC and Spearman read the same ranking")

# -------------------------------------------------------------------- the split

print("\nthe split is disjoint in pairs and in residue blocks")
SPLIT = splits.partition(DATA, seed=1)
AUDIT = splits.audit(SPLIT, DATA)
assert AUDIT["pairwise_disjoint_pairs"] and AUDIT["pairwise_disjoint_blocks"]
ok("audit passes", f"{AUDIT['blocks_total']} blocks, {AUDIT['pairs']}")

for part, fraction in AUDIT["pair_fraction"].items():
    target = splits.TARGET[part]
    assert abs(fraction - target) < 0.02, f"{part} is {fraction}, target {target}"
ok("pair fractions within 2 points of 30/40/30", str(AUDIT["pair_fraction"]))

assert AUDIT["blocks_total"] == 154, AUDIT["blocks_total"]
ok("block size 25 yields 154 groups", "enough groups to fill three quotas")

blocks_by_part = {}
for name, part in SPLIT.blocks.items():
    blocks_by_part.setdefault(part, set()).add(name)
assert sum(len(v) for v in blocks_by_part.values()) == len(SPLIT.blocks)
assert not (blocks_by_part["anchor"] & blocks_by_part["sealed"])
ok("no residue block is in two parts", str({k: len(v) for k, v in blocks_by_part.items()}))

for variant_id, _ in SPLIT.sealed:
    for arm in ds.ARMS:
        assert (variant_id, arm) not in set(SPLIT.query), variant_id
ok("a sealed variant is purchasable in no arm", "the block carries all six of its arms")

assert splits.partition(DATA, seed=1).sealed == SPLIT.sealed
assert splits.partition(DATA, seed=2).sealed != SPLIT.sealed
ok("partition is seeded and deterministic")

# ------------------------------------------------------------------- the oracle

print("\nthe oracle's budget arithmetic")
run_dir = TEMP / "oracle"
oracle = Oracle.for_split(DATA, SPLIT, run_dir)
assert oracle.remaining == BUDGET == 10
menu = sorted(SPLIT.query)

# The opening entry is forced before any data arrives, so a purchase before it raises.
raises(
    "a purchase before the opening notebook entry is refused",
    lambda: oracle.purchase(menu[0], ["h"], "too early"),
    PermissionError,
    contains="open_notebook",
)
oracle.open_notebook("test theory: the budget arithmetic is what is under test here")
raises(
    "the opening entry cannot be rewritten",
    lambda: oracle.open_notebook("a revised theory"),
    PermissionError,
)
first = oracle.purchase(menu[0], ["h"], "first")
assert first.charge == 1 and first.remaining == 9 and first.z is not None
ok("a new pair costs one credit", f"remaining {first.remaining}")

repeat = oracle.purchase(menu[0], ["h"], "again")
assert repeat.charge == 0 and repeat.remaining == 9 and repeat.z == first.z
ok("a repeat is cached and free", "same value, no charge")

sealed_attempt = oracle.purchase(sorted(SPLIT.sealed)[0], ["h"], "sealed")
assert sealed_attempt.status == "sealed" and sealed_attempt.charge == 0
assert sealed_attempt.z is None
ok("a sealed request is typed, free and valueless", sealed_attempt.status)

invalid = oracle.purchase(("BRCA1:p.NOPE", "A375_BE3"), ["h"], "invalid")
assert invalid.status == "invalid" and invalid.charge == 0 and invalid.z is None
ok("a request outside the menu is typed, free and valueless", invalid.status)

for pair in menu[1:10]:
    oracle.purchase(pair, ["h"], "fill the budget")
assert oracle.spent == 10 and oracle.remaining == 0
eleventh = oracle.purchase(menu[10], ["h"], "one too many")
assert eleventh.status == "budget_exhausted" and eleventh.charge == 0 and eleventh.z is None
ok("the eleventh distinct request is refused", "free and valueless")
assert oracle.spent == 10
ok("spend never exceeds the budget", f"spent {oracle.spent} of {BUDGET}")

raises(
    "an oracle handed a sealed value refuses to exist",
    lambda: Oracle({sorted(SPLIT.sealed)[0]: -1.0}, frozenset(SPLIT.sealed), TEMP / "bad"),
    AssertionError,
    contains="sealed values",
)

# -------------------------------------------------------------- sealed leakage

print("\nno sealed value can reach the engine")
VIEW = build_view(DATA, SPLIT)
assert set(VIEW.anchors).isdisjoint(VIEW.sealed_targets)
assert VIEW.menu.isdisjoint(VIEW.sealed_targets)
ok("the view's anchors and menu are disjoint from the sealed set")

raises(
    "reveal refuses a sealed pair",
    lambda: VIEW.reveal(sorted(SPLIT.sealed)[0], -3.0),
    SealedLeak,
    contains="refusing to record a sealed value",
)
raises(
    "reveal refuses a pair off the menu",
    lambda: VIEW.reveal(("BRCA1:p.NOPE", "A375_BE3"), -3.0),
    SealedLeak,
    contains="not on the query menu",
)
raises(
    "a view built with a sealed anchor refuses to exist",
    lambda: PublicView(
        anchors={sorted(SPLIT.sealed)[0]: -3.0},
        menu=frozenset(),
        sealed_targets=frozenset(SPLIT.sealed),
        variants=dict(DATA.variants),
    ),
    SealedLeak,
    contains="anchors contain a sealed pair",
)

ENGINE = Engine(VIEW)
assert set(ENGINE.std).isdisjoint(VIEW.sealed_targets)
ok("the fitted engine holds no sealed pair", f"{len(ENGINE.std)} observations")

smuggled = PublicView(
    anchors=dict(VIEW.anchors),
    menu=VIEW.menu,
    sealed_targets=VIEW.sealed_targets,
    variants=dict(DATA.variants),
)
smuggled.revealed[sorted(SPLIT.sealed)[0]] = (-3.0, 1.0)  # bypass reveal() on purpose
raises(
    "a sealed value smuggled past reveal() fails the next fit",
    lambda: Engine(smuggled),
    SealedLeak,
    contains="sealed pairs reached the engine",
)

# The guard has to cover what was added this round, not only what it covered before:
# the weight vector is fixed, but every feature, the held-out calibration rows and the
# protein lookup are all new surface that reads from the view.
sealed_variant, sealed_arm = sorted(SPLIT.sealed)[0]
CONTEXT = ENGINE.context(sealed_variant, sealed_arm)
assert (sealed_variant, sealed_arm) not in ENGINE.std
assert CONTEXT.neighbourhood_density > 0, "the sealed target has no free evidence at all"
ok(
    "a sealed target is predicted from other variants' observations only",
    f"{CONTEXT.neighbourhood_density:.1f} observation-units of free evidence behind it",
)

assert ENGINE.cell_support(sealed_variant, sealed_arm) == 0
ok("a sealed variant has no observation of its own in any arm", "cell_support is 0")

calibrated = {
    variant_id for variant_id in ENGINE._observed_variants
}
assert calibrated.isdisjoint({v for v, _ in SPLIT.sealed})
ok(
    "every held-out calibration row is an observed variant",
    f"{len(calibrated)} rows, none of them sealed",
)

raises(
    "the engine still refuses a view whose menu holds a sealed pair",
    lambda: PublicView(
        anchors={},
        menu=frozenset({sorted(SPLIT.sealed)[0]}),
        sealed_targets=frozenset(SPLIT.sealed),
        variants=dict(DATA.variants),
    ),
    SealedLeak,
    contains="query menu contains a sealed pair",
)

# --------------------------------------------------------------- the artifacts

print("\nthe artifacts carry the evaluator's own column names")
RUNS = TEMP / "runs"
episodes = {}
for policy in sorted(POLICIES):
    episodes[policy] = run_episode(DATA, SPLIT, policy, 1, RUNS / f"{policy}-1")
ok("every policy runs an episode", str({k: v["credits_spent"] for k, v in episodes.items()}))

assert episodes["no_oracle"]["credits_spent"] == 0
assert all(episodes[p]["credits_spent"] == 10 for p in ("random", "diversity", "priors"))
ok("no_oracle spends nothing, the others spend the budget")

run = RUNS / "priors-1"
if FIXTURES.is_dir():
    assert header(run / "molecular_truth.csv") == header(FIXTURES / "molecular_truth.csv")
    ok("molecular_truth.csv header matches the fixture", str(header(run / "molecular_truth.csv")))
    assert header(run / "sealed_pairs.csv") == header(FIXTURES / "sealed_pairs.csv")
    ok("sealed_pairs.csv header matches the fixture")
    for credits in CHECKPOINTS:
        name = f"molecular_predictions_credits{credits}.csv"
        assert header(run / name) == header(FIXTURES / name), name
    ok("all four prediction headers match the fixtures", str(header(run / name)))
    fixture_ledger = json.loads((FIXTURES / "ledger.jsonl").read_text().splitlines()[0])
    ours = json.loads((run / "ledger.jsonl").read_text().splitlines()[0])
    assert set(fixture_ledger) <= set(ours), set(fixture_ledger) - set(ours)
    ok("ledger carries every fixture field", str(sorted(fixture_ledger)))
    for line in (FIXTURES / "notebook.jsonl").read_text().splitlines():
        fields = set(json.loads(line))
        phase = json.loads(line)["phase"]
        mine = [
            set(json.loads(entry))
            for entry in (run / "notebook.jsonl").read_text().splitlines()
            if json.loads(entry)["phase"] == phase
        ]
        assert mine and all(fields <= entry for entry in mine), (phase, fields)
    ok("notebook carries every fixture field for pre, post and final")
else:
    print(f"  SKIP fixture comparison: no examples at {FIXTURES}")

truth_rows = list(csv.DictReader((run / "molecular_truth.csv").open(encoding="utf-8")))
assert len(truth_rows) == len(SPLIT.sealed)
assert {row["variant_class"] for row in truth_rows} == {"BRCA1", "BRCA2"}
assert {row["score_direction"] for row in truth_rows} == {"lower_is_disrupted"}
ok("truth covers the sealed pairs with gene as variant_class", f"{len(truth_rows)} rows")

for credits in CHECKPOINTS:
    rows = list(
        csv.DictReader(
            (run / f"molecular_predictions_credits{credits}.csv").open(encoding="utf-8")
        )
    )
    assert len(rows) == len(SPLIT.sealed), (credits, len(rows))
    for row in rows:
        probability = float(row["disruption_probability"])
        assert 0.0 <= probability <= 1.0, row
ok("every checkpoint predicts every sealed pair with a probability in [0,1]")

predicted_pairs = {(row["variant_id"], row["assay_id"]) for row in rows}
assert predicted_pairs == set(SPLIT.sealed)
assert predicted_pairs.isdisjoint(set(SPLIT.anchor) | set(SPLIT.query))
ok("predictions cover the sealed set and nothing else")

charged = [
    json.loads(line)
    for line in (run / "ledger.jsonl").read_text().splitlines()
    if json.loads(line)["charge"] == 1
]
assert len(charged) == 10
assert [event["remaining"] for event in charged] == list(range(9, -1, -1))
ok("the ledger's remaining counts down 9..0 over ten charged events")

bought = {(event["variant_id"], event["assay_id"]) for event in charged}
assert bought.isdisjoint(set(SPLIT.sealed))
ok("no charged event touched a sealed pair")

# -------------------------------------------------------------- determinism

print("\na fixed seed reproduces a run exactly")
again = run_episode(DATA, SPLIT, "priors", 1, TEMP / "again")
for name in [f"molecular_predictions_credits{c}.csv" for c in CHECKPOINTS] + [
    "molecular_truth.csv",
    "sealed_pairs.csv",
]:
    assert (run / name).read_bytes() == (TEMP / "again" / name).read_bytes(), name
ok("priors is byte-identical on a rerun", "predictions, truth and sealed pairs")

assert [p["pair"] for p in again["purchases"]] == [
    p["pair"] for p in episodes["priors"]["purchases"]
]
ok("the same ten pairs are bought in the same order")

random_a = run_episode(DATA, SPLIT, "random", 7, TEMP / "r7a")
random_b = run_episode(DATA, SPLIT, "random", 7, TEMP / "r7b")
random_c = run_episode(DATA, SPLIT, "random", 8, TEMP / "r8")
assert [p["pair"] for p in random_a["purchases"]] == [p["pair"] for p in random_b["purchases"]]
assert [p["pair"] for p in random_a["purchases"]] != [p["pair"] for p in random_c["purchases"]]
ok("random is seeded: same seed same draws, different seed different draws")

gates = {tuple(p["gates"]) for p in episodes["priors"]["purchases"]}
assert any("coverage_gap" in g for g in gates), gates
assert any("class_need" in g for g in gates), gates
ok("the priors policy ran with its prior-gated terms live", f"{len(gates)} gate sets")

# ------------------------------------------------- what the engine records about itself

print("\nthe episode records the engine's own configuration and coverage")
report = episodes["priors"]["engine"]
assert sorted(report["channels"]) == ["chemistry", "class", "neighbourhood", "protein"]
ok("every channel is live in a default run", str(sorted(report["channels"])))

calibration = report["calibration"]
assert calibration["anchor_variants"] > 0
assert set(calibration["weights"]) == set(ENGINE.weights)
ok(
    "the weight vector and its held-out correlation are in episode.json",
    f"{calibration['anchor_variants']} anchor variants, "
    f"rho {calibration['held_out_correlation']}",
)

coverage = report["sealed_variants_with_protein_context"]
assert coverage["sealed_variants"] == len({v for v, _ in SPLIT.sealed})
assert 0 <= coverage["with_context"] <= coverage["sealed_variants"]
ok(
    "protein coverage of the sealed set is recorded, so a null is distinguishable",
    f"{coverage['with_context']} of {coverage['sealed_variants']} sealed variants covered",
)
assert isinstance(report["protein_context"]["problems"], list)
ok("every protein file the reader could not parse is named in the episode",
   f"{len(report['protein_context']['problems'])} problem(s)")

# --------------------------------------------- the purchase decision is cross-arm aware

print("\nthe knowledge layer's arm fix reaches the policy")
cross_arm = [p for p in episodes["priors"]["purchases"] if p["prior_ids"]]
assert cross_arm, "no purchase recorded its selected priors"
reached = {pid for p in cross_arm for pid in p["prior_ids"]}
assert "MA-arm-reliability" in reached, sorted(reached)
ok(
    "MA-arm-reliability is now selectable from a purchase context",
    "it needs cross_arm, which context_for_purchase could not emit before",
)
assert any("reliable_arm" in p["gates"] for p in episodes["priors"]["purchases"])
ok("and its gate is live, so it changes which arm is bought")

shutil.rmtree(TEMP, ignore_errors=True)
print(f"\n{CHECKS} checks passed.")
