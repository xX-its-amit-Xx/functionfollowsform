"""An agent that does no experiments must not receive a score.

WHY (D-478). Part 2 of Amit's stated end deliverable asks for leakage-proof ground truths, and the
reading under it names two proofs beyond a clean audit: "an agent with no experiments must score at the
floor, and a free shortcut must not beat the reference."

The first of those was IMPLEMENTED at tick 232 - `meets_floor` in `harness/score_skills_on_val.py`
enforces the box's own eligibility rule, and the scorer prints `withheld` instead of a coefficient - and
then asserted nowhere. Seven references to it in the scorer, zero in `tests/`. That is the same shape as
the leak audit of D-474: the mechanism exists and nothing proves it fires. A floor that is never tested
is a floor that can be removed by a refactor without anything going red.

THE RULE BEING TESTED, which is the box's and not ours: a protein's coefficient is withheld unless the
agent committed to at least FLOOR_N changes AND at least FLOOR_PER_LABEL of each true label among them.
Both halves matter and they fail for different reasons, so both are tested, and so is the boundary.

WHAT THIS DOES NOT TEST. The second proof - that a free shortcut must not beat the reference - cannot
live here. The shortcut in question ("fatal iff one guide") scores MCC +0.8662, which is why its rule
and score are withheld from every public page (D-475, awaiting Amit). Asserting it in a committed test
file would publish it to the same remote the collaborators being evaluated can read. So that proof stays
out of the repository until Amit rules on what may appear, and this file covers the floor only.

These import the scorer, which reads the validation box's private tables at import time. `private/` is
never committed, so this skips with a stated reason for anyone but me - following tests/test_episode.py
and D-283's lesson that an import-time read turns a missing file into a COLLECTION ERROR for the whole
suite rather than a skip.
"""
import importlib.util
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCORER = ROOT / "harness" / "score_skills_on_val.py"
PRIV = ROOT / "starter" / "sandboxes" / "ffff-val" / "private"

if not (SCORER.exists() and (PRIV / "case_meta.json").exists()):
    import pytest  # noqa: E402
    pytest.skip(
        "needs harness/score_skills_on_val.py and the validation box's private tables; `private/` is "
        "never committed because the remote is shared with collaborators being evaluated",
        allow_module_level=True)


def _scorer():
    """Load the scorer by path, never via sys.path - a planted module next to it must not win."""
    spec = importlib.util.spec_from_file_location("_scorer_floor", SCORER)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_scorer_floor"] = mod
    spec.loader.exec_module(mod)
    return mod


S = _scorer()
FATAL, TOLERATED = S.FATAL, S.TOLERATED


def test_an_agent_that_commits_to_nothing_is_withheld():
    """The headline case from the deliverable: no experiments, therefore no score."""
    ok, why = S.meets_floor([])
    assert not ok
    assert "0" in why, f"the reason should say how many were committed, got {why!r}"


def test_committing_to_fewer_than_the_floor_is_withheld():
    """Five committed changes, perfectly balanced, still below FLOOR_N."""
    pairs = [(FATAL, FATAL)] * 3 + [(TOLERATED, TOLERATED)] * 2
    assert len(pairs) < S.FLOOR_N
    ok, why = S.meets_floor(pairs)
    assert not ok
    assert str(S.FLOOR_N) in why, f"the reason should name the floor, got {why!r}"


def test_the_floor_is_not_only_a_count_it_is_per_label():
    """FLOOR_N changes but all one true label. This is the half a count-only floor would pass, and it
    is the one that matters: MCC over a single class is undefined, not merely noisy."""
    pairs = [(FATAL, FATAL)] * S.FLOOR_N
    ok, why = S.meets_floor(pairs)
    assert not ok, "a one-class commitment met the floor; MCC there is undefined"
    assert "tolerated" in why.lower() or str(S.FLOOR_PER_LABEL) in why


def test_exactly_at_the_boundary_passes():
    """The floor must admit a commitment that just clears it, or it is not a floor but a wall. Guards
    this project has shipped twice were mis-calibrated by exactly one (D-454, D-470), so the boundary
    is tested in both directions rather than assumed."""
    n_tol = S.FLOOR_PER_LABEL
    pairs = [(TOLERATED, TOLERATED)] * n_tol + [(FATAL, FATAL)] * (S.FLOOR_N - n_tol)
    assert len(pairs) == S.FLOOR_N
    ok, why = S.meets_floor(pairs)
    assert ok, f"a commitment exactly at the floor was refused: {why}"


def test_one_short_of_the_boundary_fails():
    """The other side of the same boundary."""
    n_tol = S.FLOOR_PER_LABEL
    pairs = [(TOLERATED, TOLERATED)] * n_tol + [(FATAL, FATAL)] * (S.FLOOR_N - n_tol - 1)
    assert len(pairs) == S.FLOOR_N - 1
    ok, _why = S.meets_floor(pairs)
    assert not ok


def test_the_floor_judges_TRUTH_not_the_prediction():
    """The counts must come from the true labels, not from what the agent guessed. An agent that calls
    everything fatal must not manufacture eligibility by predicting a label it never saw - which is
    exactly the kind of free shortcut part 2 exists to rule out."""
    # six committed, predictions all FATAL, truths balanced -> eligible, because truth is balanced
    ok, _ = S.meets_floor([(FATAL, FATAL)] * 4 + [(FATAL, TOLERATED)] * 2)
    assert ok, "balanced TRUTH with one-sided predictions should be eligible"
    # six committed, predictions balanced, truths all FATAL -> withheld, because truth is not
    ok2, why2 = S.meets_floor([(FATAL, FATAL)] * 4 + [(TOLERATED, FATAL)] * 2)
    assert not ok2, "one-sided TRUTH passed the floor by way of balanced predictions"
    assert "tolerated" in why2.lower() or str(S.FLOOR_PER_LABEL) in why2


def test_the_scorer_reports_withheld_rather_than_a_number():
    """End to end through the real scoring path: a case set too small for any protein must come back
    marked below the floor, not as a coefficient. This is what a reader of the results actually sees,
    and `nan` printed as a score is how a withheld coefficient could silently read as a bad one."""
    cases = S.truth()
    assert cases, "the validation box returned no labelled missense cases"
    name, rel = sorted(S.ADAPTERS.items())[0]
    one = dict(list(cases.items())[:1])          # a single case: below the floor for certain
    r = S.score_one(name, rel, one)
    assert isinstance(r, dict)
    m = r.get("mcc")
    scored_a_number = isinstance(m, float) and m == m          # NaN != NaN
    assert not scored_a_number, (
        f"{name} returned a coefficient {m!r} from one committed case; the floor is {S.FLOOR_N}")
