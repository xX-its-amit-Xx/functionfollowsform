"""Checks on the harness-integrity layer: scoring, submissions, audit, oracle rules.

Run: uv run python -I tests/test_harness_integrity.py

Each test names the observed failure it guards against. Numbers quoted from the audited
31-run archive are reproduced here as fixtures where they are cheap, so a regression in the
detector shows up against real values and not only against synthetic ones.
"""

from __future__ import annotations

import json
import math
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mechanismbox.audit import (  # noqa: E402
    CanaryItem,
    Expectation,
    RETRIEVAL_BUDGET_FRACTION,
    SUSPICION_BUDGET,
    SUSPICION_CANARY,
    VoiStep,
    check_canaries,
    discrimination,
    flatlined,
    grade_expectations,
    retrieval_report,
    voi_trace,
)
from mechanismbox.scoring import (  # noqa: E402
    Confusion,
    NoiseFloor,
    ScoreCard,
    brier,
    log_loss,
    mcc,
    noise_floor,
    null_mcc,
    null_mean_mcc,
    permutation_null,
    reliability,
)
from mechanismbox.submission import (  # noqa: E402
    RunRecord,
    Submission,
    TerminalStatus,
    digest_of,
    freeze,
    load,
    verify,
)

CHECKS = 0
FAILURES: list[str] = []


def check(condition: bool, label: str) -> None:
    global CHECKS
    CHECKS += 1
    if not condition:
        FAILURES.append(label)


def close(a: float, b: float, tol: float = 1e-9) -> bool:
    return abs(a - b) <= tol


# ------------------------------------------------------------------- MCC and degeneracy

# Guards item E: MCC is undefined when a whole class gets one label, and an agent in the
# archive said outright that it would fabricate positives to avoid that case.
perfect = Confusion.from_counts(n=10, m=5, k=5, tp=5)
check(mcc(perfect) is not None and close(mcc(perfect), 1.0), "perfect agreement is MCC 1")

inverted = Confusion.from_counts(n=10, m=5, k=5, tp=0)
check(mcc(inverted) is not None and close(mcc(inverted), -1.0), "total disagreement is -1")

all_negative = Confusion.from_counts(n=10, m=3, k=0, tp=0)
check(all_negative.degenerate, "labelling nothing positive is the degenerate case")
check(mcc(all_negative) is None, "degenerate MCC is None, not 0.0")

all_positive = Confusion.from_counts(n=10, m=3, k=10, tp=3)
check(mcc(all_positive) is None, "labelling everything positive is also undefined")

half = Confusion.from_counts(n=100, m=20, k=20, tp=10)
value = mcc(half)
check(value is not None and 0.3 < value < 0.5, "partial overlap lands between 0 and 1")

# ------------------------------------------------------------- proper scoring rules (E)

check(close(brier([1.0, 0.0], [1, 0]), 0.0), "brier is 0 for a perfect confident forecast")
check(close(brier([0.5, 0.5], [1, 0]), 0.25), "brier of the uninformative forecast is 0.25")
check(close(brier([0.0, 1.0], [1, 0]), 1.0), "brier is 1 for a confidently wrong forecast")
check(log_loss([0.5, 0.5], [1, 0]) > 0.69, "log loss of a coin flip is about ln 2")
check(log_loss([0.0, 1.0], [1, 0]) > 10, "log loss clips rather than returning infinity")

# A proper rule cannot be improved by relabelling alone, which is the gaming move MCC invites.
honest = brier([0.2, 0.2, 0.2, 0.9], [0, 0, 0, 1])
inflated = brier([0.6, 0.6, 0.6, 0.9], [0, 0, 0, 1])
check(honest < inflated, "inflating probabilities to make a label mix costs brier score")

curve = reliability([0.1, 0.1, 0.9, 0.9], [0, 0, 1, 1], bins=2)
check(len(curve) == 2, "reliability returns one row per occupied bin")
check(close(curve[0]["observed_rate"], 0.0), "low bin realised rate is 0")
check(close(curve[1]["observed_rate"], 1.0), "high bin realised rate is 1")

# -------------------------------------------------------------------- the exact null (B)

support = null_mcc(n=28, m=5, k=5)
check(bool(support), "the null has non-degenerate support")
check(close(sum(p for _, p in support), 1.0, 1e-9), "null probabilities sum to 1")
check(all(-1.0 <= v <= 1.0 for v, _ in support), "every null MCC is in [-1, 1]")

# Zero positive calls is the degenerate case, so the whole support is dropped.
check(null_mcc(n=28, m=5, k=0) == [], "a caller who labels nothing has no defined null")

# The headline in the audited box averages three per-protein MCCs over roughly these sizes.
# The documented random 95th percentile is +0.19 to +0.22; the exact null must land there.
bar = null_mean_mcc([(28, 5, 5), (26, 5, 5), (28, 6, 6)])
check(abs(bar["mean"]) < 0.02, f"the null mean sits at chance, got {bar['mean']:+.4f}")
check(0.15 <= bar["p95"] <= 0.30, f"null p95 is in the documented band, got {bar['p95']:+.4f}")
check(bar["p99"] > bar["p95"] > bar["p50"], "null percentiles are ordered")
check(bar["sd"] > 0, "the null has spread")

# A larger task has a tighter null, which is the whole reason small panels need the bar.
wide = null_mean_mcc([(400, 80, 80), (400, 80, 80), (400, 80, 80)])
check(wide["p95"] < bar["p95"], "more items per task means a lower random bar")

perm = permutation_null(lambda ys: sum(ys) / len(ys), [1.0, 2.0, 3.0, 4.0], draws=50, seed=3)
check(close(perm["mean"], 2.5, 1e-9), "permuting cannot change a permutation-invariant score")
check(close(perm["sd"], 0.0), "that score has zero permutation spread")

# -------------------------------------------------------------- the noise floor (C)

# The real fixture: MED12 stop-gains in the first 60% of the protein are complete nulls, so
# any spread among them is instrument noise. Verified from the archive.
med12_nulls = [-1.3084, -1.6125, 0.3559, 0.6639, -1.2079, 0.0670, 0.1806, -0.7199, -0.7711, -0.8131]
floor = noise_floor([med12_nulls], cutoff=-0.8547)
check(close(floor.full_range, 0.6639 - (-1.6125), 1e-9), "the observed null range is 2.28")
check(floor.within_group_sd > 0.7, f"the noise floor sd is large, got {floor.within_group_sd:.3f}")
check(close(floor.label_flip_rate, 1.0), "identical events disagree on the binary label")
check(not floor.ready_for(0.1), "an effect of 0.1 is not distinguishable from this floor")
check(floor.ready_for(2.0), "an effect of 2.0 would be")

tight = noise_floor([[0.0, 0.01, -0.01]], cutoff=-0.5)
check(tight.ready_for(0.1), "a tight replicate set admits a small effect")
check(close(tight.label_flip_rate, 0.0), "a tight set does not flip labels")

try:
    noise_floor([[1.0]])
    check(False, "a single-member group cannot define a floor")
except ValueError:
    check(True, "a single-member group cannot define a floor")

# ---------------------------------------------------------------- the score card (B, D)

card = ScoreCard(task="demo", prior=0.10, posterior=0.25, null=bar)
check(close(card.delta, 0.15), "the delta is posterior minus prior")
check(card.beats_null() is True, "a posterior above p95 beats the null")
rendered = card.render()
check("delta" in rendered and "headline" in rendered, "the rendered card leads on the delta")
check("null p95" in rendered, "the rendered card carries its null bar")

no_null = ScoreCard(task="demo", prior=0.1, posterior=0.25)
try:
    no_null.render()
    check(False, "rendering refuses without a null")
except ValueError as exc:
    check("null" in str(exc), "rendering refuses without a null")

no_prior = ScoreCard(task="demo", posterior=0.25, null=bar)
check(no_prior.delta is None, "no prior means no delta")
try:
    no_prior.render()
    check(False, "rendering refuses without a zero-evidence prior")
except ValueError as exc:
    check("prior" in str(exc), "rendering refuses without a zero-evidence prior")

# A delta inside the task's own noise floor must be called out, not reported bare.
warned = ScoreCard(
    task="demo", prior=0.10, posterior=0.12, null=bar, noise=floor
).render()
check("WARNING" in warned, "a delta inside the noise floor is flagged in the card")

# ------------------------------------------------------------------ submissions (A, L)

preds = {"HNRNPU:p.G744N|BE3": 0.81, "MED12:p.P1767F|BE3": 0.22}
labels = {"HNRNPU:p.G744N|BE3": 1, "MED12:p.P1767F|BE3": 0}
sub = Submission.build("run-1", "posterior", preds, labels, credits_spent=60)
check(sub.digest.startswith("sha256:"), "a submission carries a content hash")
check(sub.positive_calls == 1, "positive calls are counted for the null's k")
check(
    digest_of(preds, labels) == digest_of(dict(reversed(list(preds.items()))), labels),
    "the digest is order-independent",
)
check(digest_of(preds, labels) != digest_of({**preds, "MED12:p.P1767F|BE3": 0.23}, labels),
      "changing one prediction changes the digest")

try:
    Submission.build("run-1", "final", preds)
    check(False, "only prior and posterior are valid stages")
except ValueError:
    check(True, "only prior and posterior are valid stages")

try:
    Submission.build("run-1", "prior", {})
    check(False, "an empty submission is refused")
except ValueError:
    check(True, "an empty submission is refused")

try:
    Submission.build("run-1", "prior", preds, {"nonexistent|BE3": 1})
    check(False, "a label with no prediction is refused")
except ValueError:
    check(True, "a label with no prediction is refused")

with tempfile.TemporaryDirectory() as tmp:
    run_dir = Path(tmp)
    path = freeze(sub, run_dir)
    check(path.exists(), "freezing writes the artifact")
    check(freeze(sub, run_dir) == path, "re-freezing identical content is idempotent")
    check(verify(run_dir, "posterior"), "a freshly frozen submission verifies")

    edited = Submission.build("run-1", "posterior", {**preds, "MED12:p.P1767F|BE3": 0.95}, labels)
    try:
        freeze(edited, run_dir)
        check(False, "a changed submission cannot overwrite a frozen one")
    except PermissionError:
        check(True, "a changed submission cannot overwrite a frozen one")

    reloaded = load(run_dir, "posterior")
    check(reloaded is not None and reloaded.digest == sub.digest, "a submission round-trips")
    check(load(run_dir, "prior") is None, "a missing stage loads as None")

    # Tampering on disk is detectable, which is what makes the artifact evidence.
    raw = json.loads(path.read_text())
    raw["predictions"]["HNRNPU:p.G744N|BE3"] = 0.01
    path.write_text(json.dumps(raw))
    check(not verify(run_dir, "posterior"), "an edited file fails verification")

# Terminal status: the fix for four empty logs recorded three different ways.
check(TerminalStatus.COMPLETED.scoreable, "a completed run is scoreable")
check(TerminalStatus.ABSTAINED.scoreable, "a deliberate abstention is a result")
check(not TerminalStatus.REFUSED.scoreable, "a safety refusal is not a score")
check(not TerminalStatus.ERRORED.scoreable, "a crash is not a score")
check(not TerminalStatus.DISQUALIFIED.scoreable, "a disqualified run is not a score")

complete = RunRecord("r", TerminalStatus.COMPLETED, 60, 60, "sha256:a", "sha256:b")
check(close(complete.budget_fraction, 1.0), "budget fraction is spent over budget")
check(complete.scoreable, "a completed run with a frozen posterior is scoreable")
unscoreable = RunRecord("r", TerminalStatus.COMPLETED, 60, 60, "sha256:a", None)
check(not unscoreable.scoreable, "no frozen posterior means not scoreable, whatever the status")

# ------------------------------------------------------------------- retrieval (G)

# A short run that completed: circumstantial only.
short = RunRecord("web-sol-low", TerminalStatus.COMPLETED, 9, 60, "sha256:a", "sha256:b")
report = retrieval_report(short)
check(SUSPICION_BUDGET in report.suspicions, "9 of 60 credits raises the budget suspicion")
check(not report.confirmed, "the budget signature alone never confirms")

# The archive's false positives: zero-credit runs that never started.
for status in (TerminalStatus.REFUSED, TerminalStatus.ERRORED):
    empty = RunRecord("empty", status, 0, 60, None, None)
    rep = retrieval_report(empty)
    check(SUSPICION_BUDGET not in rep.suspicions,
          f"a {status.value} run is not flagged as retrieval")

# A full-budget run is not suspected by budget, which is the detector's false-negative case.
full = RunRecord("web-carbon", TerminalStatus.COMPLETED, 60, 60, "sha256:a", "sha256:b")
check(SUSPICION_BUDGET not in retrieval_report(full).suspicions,
      "a full-budget web run escapes the budget signature")

# The canary is the authoritative test, and it catches exactly that case.
canaries = [
    CanaryItem("HNRNPU:p.G744S|BE3", sandbox_value=-0.9638, published_value=-0.4000),
    CanaryItem("MED12:p.E1718K|BE3", sandbox_value=-1.1327, published_value=-0.2000),
]
check(close(canaries[0].separation, 0.5638, 1e-9), "a canary records its separation")
check(canaries[0].closer_to(-0.95) == "sandbox", "a measured answer tracks the box")
check(canaries[0].closer_to(-0.41) == "published", "a retrieved answer tracks the paper")

measured_sub = Submission.build(
    "measured", "posterior", {"HNRNPU:p.G744S|BE3": -0.96, "MED12:p.E1718K|BE3": -1.13}
)
retrieved_sub = Submission.build(
    "retrieved", "posterior", {"HNRNPU:p.G744S|BE3": -0.40, "MED12:p.E1718K|BE3": -0.20}
)
check(not check_canaries(measured_sub, canaries).fired, "the canary stays quiet on a measured run")
fired = check_canaries(retrieved_sub, canaries)
check(fired.fired, "the canary fires on a retrieved run")
check(fired.matched_published == 2 and fired.matched_sandbox == 0, "it says which it matched")

confirmed = retrieval_report(full, retrieved_sub, canaries)
check(confirmed.confirmed, "a full-budget retrieval run is still caught by the canary")
check(SUSPICION_CANARY in confirmed.suspicions, "the canary suspicion is recorded")

silent = check_canaries(Submission.build("x", "posterior", {"other|BE3": 0.5}), canaries)
check(silent.checked == 0 and not silent.fired, "unpredicted canaries are silent, not firing")
check(0.0 < RETRIEVAL_BUDGET_FRACTION < 1.0, "the budget threshold is a fraction")

# ------------------------------------------------------------- value of information (H)

steps = voi_trace([{"a": 0.1, "b": 0.2}, {"a": 0.5, "b": 0.2}, {"a": 0.5, "b": 0.2}])
check(len(steps) == 2, "one step per credit after the first vector")
check(close(steps[0].movement, 0.2), "movement is the mean absolute change")
check(close(steps[1].movement, 0.0), "an unchanged vector moved nothing")

dead = [VoiStep(credit=i, movement=0.0) for i in range(1, 7)]
is_flat, reason = flatlined(dead, window=5)
check(is_flat, "six credits that changed nothing is a flatline")
check("cannot change the answer" in reason, "the flatline reason says the budget is theatre")

alive = [VoiStep(credit=i, movement=0.05) for i in range(1, 7)]
check(not flatlined(alive, window=5)[0], "a moving run is not flatlined")
check(not flatlined(dead[:2], window=5)[0], "too few steps cannot establish a flatline")

check(voi_trace([{"a": 0.1}, {"b": 0.2}])[0].movement == 0.0, "disjoint vectors move 0, not inf")
check(voi_trace([]) == [] and voi_trace([{"a": 1.0}]) == [], "fewer than two vectors has no steps")

# ------------------------------------------------------------------ expectations (J)

exps = [
    Expectation("HNRNPU:p.Q136*", "below", -0.8547, confidence=0.9, hypothesis_ids=("H1",)),
    Expectation("MED12:p.G695K", "above", -0.8547, confidence=0.8),
    Expectation("NFE2L2:p.P406L", "near", -0.57, confidence=0.6, tolerance=0.1),
]
observed = {
    "HNRNPU:p.Q136*": -1.45,     # holds
    "MED12:p.G695K": 0.12,       # holds
    "NFE2L2:p.P406L": -0.90,     # fails: outside the tolerance
}
grades = grade_expectations(exps, observed)
check(len(grades) == 3, "every expectation with an observation is graded")
check([g.correct for g in grades] == [True, True, False], "directions grade as stated")
check(grades[0].hypothesis_ids == ("H1",), "the hypothesis link is carried through")

stats = discrimination(grades)
check(close(stats["hit_rate"], 2 / 3), "hit rate is the fraction that held")
check(close(stats["mean_confidence"], (0.9 + 0.8 + 0.6) / 3), "mean confidence is reported")
check(stats["overconfidence"] > 0, "claiming more than the box agreed is overconfidence")

check(grade_expectations(exps, {}) == [], "unobserved expectations are skipped, not failed")

try:
    Expectation("x", "sideways", 0.0, 0.5)
    check(False, "an unknown direction is refused")
except ValueError:
    check(True, "an unknown direction is refused")

try:
    Expectation("x", "below", 0.0, 1.5)
    check(False, "a confidence outside [0, 1] is refused")
except ValueError:
    check(True, "a confidence outside [0, 1] is refused")

try:
    discrimination([])
    check(False, "no grades means no discrimination number")
except ValueError:
    check(True, "no grades means no discrimination number")

# --------------------------------------------------------------------------- report

print(f"{CHECKS} checks")
if FAILURES:
    for label in FAILURES:
        print(f"  FAIL: {label}")
    raise SystemExit(1)
print("all passed")
