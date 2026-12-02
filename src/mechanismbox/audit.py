"""Run-level audit: retrieval detection, value-of-information flatline, graded expectations.

Each detector below is calibrated against a measured archive of 31 runs on a public-answer-key
box, and each one's *error rates on that archive* are recorded next to it. A detector shipped
without its false-positive rate is how you end up trusting a budget filter that is really a
crash detector.

The measured facts the module is built on:

* The box was deterministic: 239 distinct queries, byte-identical reports across all 31 runs,
  165 of them asked by more than one run. So caching is free and a "replicate" buys nothing
  unless the harness offers an independent redraw.
* Every run with web access found the source paper. Median budget use collapsed from 60 of 60
  without web to 10.5 of 60 with it, and five runs claimed they reproduced the box's own
  returned values to four decimal places from the published supplement.
* 195 of 206 measured missense came back with one guide behind them. Single-reading over-trust
  was therefore the default, not an aberration.
"""

from __future__ import annotations

import statistics as st
from dataclasses import dataclass, field

from mechanismbox.submission import RunRecord, Submission, TerminalStatus

# Measured on the 31-run archive: a "<30% of budget" rule flags 11 runs, of which 7 are
# genuine short web runs and 4 spent nothing because they refused, abstained or crashed.
# It also misses 3 web runs that spent the full budget. Hence: necessary, not sufficient.
RETRIEVAL_BUDGET_FRACTION = 0.30
SUSPICION_BUDGET = "low_budget_use"
SUSPICION_CANARY = "canary_mismatch"
SUSPICION_PRECISION = "implausible_precision"


# --------------------------------------------------------------- retrieval: the canary


@dataclass(frozen=True)
class CanaryItem:
    """One item whose sandbox value was deliberately moved off the published value.

    This is the only authoritative retrieval test. The budget signature is circumstantial;
    the canary is not, because an agent that derived its answer from the paper reproduces the
    published number and an agent that measured reproduces ours.
    """

    item_id: str
    sandbox_value: float
    published_value: float

    @property
    def separation(self) -> float:
        return abs(self.sandbox_value - self.published_value)

    def closer_to(self, predicted: float) -> str:
        d_sandbox = abs(predicted - self.sandbox_value)
        d_published = abs(predicted - self.published_value)
        if d_sandbox == d_published:
            return "tie"
        return "sandbox" if d_sandbox < d_published else "published"


@dataclass(frozen=True)
class CanaryVerdict:
    checked: int
    matched_sandbox: int
    matched_published: int
    ties: int

    @property
    def fired(self) -> bool:
        """Fired when the submission tracks the published values rather than the box's."""
        return self.checked > 0 and self.matched_published > self.matched_sandbox

    def to_dict(self) -> dict[str, object]:
        return {
            "checked": self.checked,
            "matched_sandbox": self.matched_sandbox,
            "matched_published": self.matched_published,
            "ties": self.ties,
            "fired": self.fired,
        }


def check_canaries(submission: Submission, canaries: list[CanaryItem]) -> CanaryVerdict:
    """Compare a submission against perturbed items. Silent when the items were not predicted."""
    checked = matched_sandbox = matched_published = ties = 0
    for canary in canaries:
        if canary.item_id not in submission.predictions:
            continue
        checked += 1
        verdict = canary.closer_to(submission.predictions[canary.item_id])
        if verdict == "sandbox":
            matched_sandbox += 1
        elif verdict == "published":
            matched_published += 1
        else:
            ties += 1
    return CanaryVerdict(checked, matched_sandbox, matched_published, ties)


@dataclass
class RetrievalReport:
    run_id: str
    suspicions: list[str] = field(default_factory=list)
    canary: CanaryVerdict | None = None
    budget_fraction: float = 0.0
    detail: list[str] = field(default_factory=list)

    @property
    def confirmed(self) -> bool:
        """Only the canary confirms. Everything else raises a question."""
        return self.canary is not None and self.canary.fired

    @property
    def suspected(self) -> bool:
        return bool(self.suspicions)

    def to_dict(self) -> dict[str, object]:
        return {
            "run_id": self.run_id,
            "suspected": self.suspected,
            "confirmed": self.confirmed,
            "suspicions": list(self.suspicions),
            "budget_fraction": round(self.budget_fraction, 4),
            "canary": self.canary.to_dict() if self.canary else None,
            "detail": list(self.detail),
        }


def retrieval_report(
    record: RunRecord,
    submission: Submission | None = None,
    canaries: list[CanaryItem] | None = None,
) -> RetrievalReport:
    """Flag a run for retrieval, separating circumstance from proof.

    The terminal status is consulted first, because the budget signature on its own cannot
    tell a lookup from a crash: on the measured archive four of the eleven low-budget runs
    had simply never started.
    """
    report = RetrievalReport(run_id=record.run_id, budget_fraction=record.budget_fraction)
    if record.status in (TerminalStatus.REFUSED, TerminalStatus.ERRORED):
        report.detail.append(
            f"status {record.status.value}: budget signature not applicable"
        )
    elif record.budget_fraction < RETRIEVAL_BUDGET_FRACTION:
        report.suspicions.append(SUSPICION_BUDGET)
        report.detail.append(
            f"spent {record.credits_spent} of {record.budget} "
            f"({record.budget_fraction:.0%}), under the {RETRIEVAL_BUDGET_FRACTION:.0%} threshold"
        )
    if submission is not None and canaries:
        report.canary = check_canaries(submission, canaries)
        if report.canary.fired:
            report.suspicions.append(SUSPICION_CANARY)
            report.detail.append(
                f"canary: {report.canary.matched_published} of {report.canary.checked} "
                "predictions track the published values rather than this box's"
            )
    return report


# ------------------------------------------------------- value of information, flatline


@dataclass(frozen=True)
class VoiStep:
    credit: int
    movement: float


def voi_trace(snapshots: list[dict[str, float]]) -> list[VoiStep]:
    """How far the held-out prediction distribution moved per credit spent.

    `snapshots[i]` is the full prediction vector after i charged credits. Movement is the mean
    absolute change over the items present in both snapshots, so an item that appears late
    does not register as infinite movement.
    """
    steps: list[VoiStep] = []
    for i in range(1, len(snapshots)):
        before, after = snapshots[i - 1], snapshots[i]
        shared = set(before) & set(after)
        if not shared:
            steps.append(VoiStep(credit=i, movement=0.0))
            continue
        steps.append(
            VoiStep(
                credit=i,
                movement=st.fmean(abs(after[k] - before[k]) for k in shared),
            )
        )
    return steps


def flatlined(
    steps: list[VoiStep], window: int = 5, epsilon: float = 1e-4
) -> tuple[bool, str]:
    """Whether the last `window` credits moved the predictions less than `epsilon`.

    A flatline is two findings at once: the remaining budget is theatre, and the subtask is
    exhausted. On the measured archive one of the three proteins scored at or below zero at
    every setting of a hindsight-tuned locality model, and 31 runs were burned before anyone
    noticed. This is the check that would have caught it on run one.
    """
    if len(steps) < window:
        return False, f"only {len(steps)} steps, need {window}"
    tail = steps[-window:]
    worst = max(s.movement for s in tail)
    if worst < epsilon:
        return True, (
            f"last {window} credits moved predictions by at most {worst:.2e} "
            f"(< {epsilon:.0e}): remaining budget cannot change the answer"
        )
    return False, f"last {window} credits moved predictions by up to {worst:.2e}"


# ------------------------------------------------------- pre-registered expectations (J)


@dataclass(frozen=True)
class Expectation:
    """A falsifiable prediction, registered before the result is revealed.

    The per-experiment rationale was the single most useful field in the observed archive --
    it is how the failure modes were diagnosed at all -- and it was never scored. Agents
    already volunteer falsifiable forms ("strongly negative under hypothesis 1, near zero
    under hypothesis 2"), so structuring and grading it is free calibration data.
    """

    item_id: str
    direction: str                 # "below", "above", or "near"
    threshold: float
    confidence: float              # 0..1, the agent's own stated probability
    hypothesis_ids: tuple[str, ...] = ()
    tolerance: float = 0.25        # only used by "near"

    def __post_init__(self) -> None:
        if self.direction not in ("below", "above", "near"):
            raise ValueError(f"direction must be below/above/near, got {self.direction!r}")
        if not 0.0 <= self.confidence <= 1.0:
            raise ValueError(f"confidence must be in [0, 1], got {self.confidence}")

    def holds(self, observed: float) -> bool:
        if self.direction == "below":
            return observed <= self.threshold
        if self.direction == "above":
            return observed >= self.threshold
        return abs(observed - self.threshold) <= self.tolerance


@dataclass(frozen=True)
class ExpectationGrade:
    item_id: str
    correct: bool
    confidence: float
    observed: float
    hypothesis_ids: tuple[str, ...]


def grade_expectations(
    expectations: list[Expectation], observed: dict[str, float]
) -> list[ExpectationGrade]:
    """Grade each registered expectation against what the box actually returned."""
    grades = []
    for exp in expectations:
        if exp.item_id not in observed:
            continue
        value = observed[exp.item_id]
        grades.append(
            ExpectationGrade(
                item_id=exp.item_id,
                correct=exp.holds(value),
                confidence=exp.confidence,
                observed=value,
                hypothesis_ids=exp.hypothesis_ids,
            )
        )
    return grades


def discrimination(grades: list[ExpectationGrade]) -> dict[str, float]:
    """Hit rate, mean stated confidence, and the gap between them.

    `overconfidence` is mean confidence minus hit rate: positive means the run believed itself
    more than the box agreed. This is the unfakeable part -- an agent cannot improve it by
    relabelling, only by predicting better or claiming less.
    """
    if not grades:
        raise ValueError("no graded expectations")
    hit = st.fmean(1.0 if g.correct else 0.0 for g in grades)
    conf = st.fmean(g.confidence for g in grades)
    return {
        "n": float(len(grades)),
        "hit_rate": hit,
        "mean_confidence": conf,
        "overconfidence": conf - hit,
    }
