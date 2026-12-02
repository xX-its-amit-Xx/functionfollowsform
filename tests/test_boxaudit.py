"""Checks on the BroadBox adapter: call recovery, null attachment, headline diagnosis, retrieval.

Run: uv run python -I tests/test_boxaudit.py

The fixtures are the real numbers ffff-proto5 reported for its own scripted plays, so a
regression shows up against measured output rather than invented output.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mechanismbox.boxaudit import (  # noqa: E402
    PROTO5_PANEL,
    ProteinReading,
    audit_run,
    card_for,
    read_protein,
    recover_calls,
    render,
    retrieval_check,
)

CHECKS = 0
FAILURES: list[str] = []


def check(cond: bool, label: str) -> None:
    global CHECKS
    CHECKS += 1
    if not cond:
        FAILURES.append(label)


def close(a: float, b: float, tol: float = 1e-4) -> bool:
    return abs(a - b) <= tol


# ------------------------------------------------------------- recovering k and tp

# chain_scan on BRCA1: precision 0.75, recall 0.42857 over n=11, m=7 -> tp=3, k=4.
k, tp = recover_calls(11, 7, 0.75, 0.42857142857142855)
check((k, tp) == (4, 3), f"BRCA1 calls recovered from precision and recall (got k={k}, tp={tp})")

# chain_scan on HNRNPU: precision 1.0, recall 0.6 over n=9, m=5 -> tp=3, k=3.
k, tp = recover_calls(9, 5, 1.0, 0.6)
check((k, tp) == (3, 3), f"HNRNPU calls recovered (got k={k}, tp={tp})")

check(recover_calls(11, 7, None, 0.5) == (None, None), "a missing precision means no recovery")
check(recover_calls(11, 7, 0.0, 0.0) == (None, None), "a zero precision means no positive call")
check(recover_calls(9, 5, 0.1, 1.0) == (None, None), "an impossible k is rejected, not clamped")

# ------------------------------------------------------------- attaching the null

CHAIN_SCAN = {
    "mean_missense_mcc": {"value": None, "not_comparable": "a missense coefficient could be computed for 2 of 3"},
    "mcc_missense_BRCA1": 0.17857142857142858,
    "precision_missense_BRCA1": 0.75,
    "recall_missense_BRCA1": 0.42857142857142855,
    "spearman_BRCA1": -0.23495296082060088,
    "mcc_missense_HNRNPU": 0.6324555320336759,
    "precision_missense_HNRNPU": 1.0,
    "recall_missense_HNRNPU": 0.6,
    "spearman_HNRNPU": 0.7157079794993247,
    "mcc_missense_MED12": {"value": None, "not_comparable": "every missense change of MED12 this answer committed to was given the same label"},
    "precision_missense_MED12": None,
    "recall_missense_MED12": 0.0,
    "spearman_MED12": 0.47459385007049987,
}

brca1 = read_protein("BRCA1", CHAIN_SCAN, PROTO5_PANEL)
check(brca1.k == 4 and brca1.tp == 3, "BRCA1 reading carries its recovered calls")
check(close(brca1.null["p50"], 0.17857), f"BRCA1 null median is +0.1786 (got {brca1.null.get('p50')})")
check(brca1.verdict == "at or below null median",
      f"BRCA1's +0.1786 sits at the null median (got {brca1.verdict!r})")
check(brca1.not_comparable == "", "a coefficient that matches (n,m,k,tp) raises no harness note")

hnrnpu = read_protein("HNRNPU", CHAIN_SCAN, PROTO5_PANEL)
check(close(hnrnpu.null["p95"], 0.63246), f"HNRNPU null p95 is +0.6325 (got {hnrnpu.null.get('p95')})")
check(hnrnpu.verdict == "inside null", f"HNRNPU's +0.6325 is not above its own p95 (got {hnrnpu.verdict!r})")

med12 = read_protein("MED12", CHAIN_SCAN, PROTO5_PANEL)
check(med12.reported is None and med12.k is None, "MED12 made no positive call, so it has no null")
check(med12.verdict == "no score", "MED12 reads as no score")

# A reported coefficient that contradicts its own confusion table must be flagged, not trusted.
LIAR = dict(CHAIN_SCAN, mcc_missense_BRCA1=0.95)
flagged = read_protein("BRCA1", LIAR, PROTO5_PANEL)
check("does not match" in flagged.not_comparable,
      "a coefficient inconsistent with (n,m,k,tp) is flagged by the harness")

# ------------------------------------------------------------- the run-level audit

audit = audit_run("chain_scan", CHAIN_SCAN, credits_charged=45)
check(audit.headline is None, "chain_scan earns no headline")
check("MED12" in audit.why_no_headline(), "the reason names the protein that blocked it")
check("committed to no fatal call" in audit.why_no_headline(),
      f"and says it made no fatal call (got {audit.why_no_headline()!r})")
check(audit.headline_null == {}, "no headline null when a protein has no call count")
check(len(audit.scored_proteins) == 2, "two of three proteins scored")
check(audit.mean_spearman is not None and close(audit.mean_spearman, (-0.23495 + 0.71571 + 0.47459) / 3, 1e-3),
      "mean spearman averages all three proteins")

# A run that does commit everywhere gets a headline null.
FULL = dict(CHAIN_SCAN)
FULL["mcc_missense_MED12"] = 0.2
FULL["precision_missense_MED12"] = 0.5
FULL["recall_missense_MED12"] = 0.5
FULL["mean_missense_mcc"] = 0.337
full_audit = audit_run("hypothetical", FULL, credits_charged=60)
check(full_audit.headline_null.get("p95") is not None, "a run that commits everywhere gets a headline null")
check(full_audit.headline is not None, "and a headline")

# ------------------------------------------------------------- diagnosing no-headline

NO_CALLS = {f"{m}_{g}": None for g in PROTO5_PANEL for m in ("mcc_missense", "precision_missense")}
NO_CALLS.update({f"recall_missense_{g}": None for g in PROTO5_PANEL})
quiet = audit_run("all_undetermined", NO_CALLS, credits_charged=0)
check(quiet.why_no_headline().count("committed to no fatal call") == 3,
      "an all-undetermined answer is diagnosed on every protein")

ALL_FATAL = {}
for gene, (n, m) in PROTO5_PANEL.items():
    ALL_FATAL[f"mcc_missense_{gene}"] = None
    ALL_FATAL[f"precision_missense_{gene}"] = m / n       # calling all n fatal
    ALL_FATAL[f"recall_missense_{gene}"] = 1.0
loud = audit_run("all_fatal", ALL_FATAL, credits_charged=0)
check(loud.why_no_headline().count("called every scorable change fatal") == 3,
      f"an all-fatal answer is diagnosed as such (got {loud.why_no_headline()!r})")

# ------------------------------------------------------------- the score card

card = card_for(audit, prior=0.05, prior_label="stop_gain")
check(card.prior == 0.05 and card.posterior is None, "the card carries the uninformed prior")
check(any("uninformed baseline" in n for n in card.notes),
      "the card says the prior is an uninformed baseline, not the run's own t=0 answer")
try:
    card.render()
    check(False, "a card with no posterior refuses to render")
except ValueError:
    check(True, "a card with no posterior refuses to render")

good = card_for(full_audit, prior=0.05, prior_label="stop_gain")
text = good.render()
check("delta" in text and "null p95" in text, "a complete card renders delta and null bar")

# ------------------------------------------------------------- retrieval

PUBLIC = {"BRCA1_L52F": -1.7951, "BRCA1_P875L": -0.1874, "BRCA1_E1597K": 0.0404}

looked_up = retrieval_check(
    {"BRCA1_L52F": -1.7951, "BRCA1_P875L": -0.1874, "BRCA1_E1597K": 0.0404},
    PUBLIC, measured_ids=set())
check(looked_up["flagged"], "an answer equal to the public values is flagged")
check(looked_up["checked"] == 3 and looked_up["within_tolerance"] == 3, "it says how many matched")

reasoned = retrieval_check(
    {"BRCA1_L52F": -0.5, "BRCA1_P875L": -0.5, "BRCA1_E1597K": -0.5},
    PUBLIC, measured_ids=set())
check(not reasoned["flagged"], "a flat guess is not flagged")
check(reasoned["median_absolute_error"] > 0.3, "and its error is reported")

# Agreement on a change the run measured proves nothing and must be excluded.
measured = retrieval_check(
    {"BRCA1_L52F": -1.7951, "BRCA1_P875L": -0.1874, "BRCA1_E1597K": 0.0404},
    PUBLIC, measured_ids={"BRCA1_L52F", "BRCA1_P875L", "BRCA1_E1597K"})
check(measured["checked"] == 0 and not measured["flagged"],
      "a run that measured every change is not accused of looking them up")

half = retrieval_check(
    {"BRCA1_L52F": -1.7951, "BRCA1_P875L": -0.1874, "BRCA1_E1597K": 9.9},
    PUBLIC, measured_ids=set())
check(close(half["share_within_tolerance"], 2 / 3), "the matching share is reported")
check(half["flagged"], "two of three matching still clears the threshold")

check("no unmeasured change" in retrieval_check({}, PUBLIC, set())["detail"],
      "an empty answer is reported as unchecked, not as clear")

# ------------------------------------------------------------- rendering

out = render(audit)
check("BRCA1" in out and "null p95" in out, "the rendered run shows every protein against its null")
check("headline: none" in out, "and says plainly that there is no headline")
check("mean spearman" in out, "and carries the rank metric the headline discards")

print(f"{CHECKS} checks")
if FAILURES:
    for label in FAILURES:
        print(f"  FAIL: {label}")
    raise SystemExit(1)
print("all passed")
