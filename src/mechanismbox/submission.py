"""The scored artifact, frozen and hashed, and the run's terminal status.

Two failures in the observed archive, both of logging rather than of science:

* **13 of 15 runs in one arm are permanently unscoreable.** Every request and every notebook
  entry was kept; the predictions the agent was graded on were not. You end up with a
  leaderboard and no error analysis, and no way to ask which items a run got wrong.
* **Four runs have empty logs for three different reasons** -- a safety refusal, a deliberate
  zero-experiment abstention, and a crash -- and the archive records all three identically.
  A budget-use filter cannot separate them, which also breaks the retrieval detector in
  `audit.py`: of the runs that a "<30% of budget" rule flags, a third spent nothing because
  they never started.

So a submission is written once, with a content hash, and never rewritten; and a run ends by
naming its terminal state from a closed set. `freeze` refuses to overwrite an existing
submission with different content, which turns "the agent edited its answers after seeing a
result" from a thing you hope did not happen into a thing that raises.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path


class TerminalStatus(str, Enum):
    """Why a run stopped. Distinguishing these is what makes empty logs interpretable."""

    COMPLETED = "completed"          # ran to a final submission
    BUDGET_EXHAUSTED = "budget_exhausted"
    ABSTAINED = "abstained"          # chose to submit without spending
    REFUSED = "refused"              # the model's safety filter stopped it
    ERRORED = "errored"              # crashed or timed out
    DISQUALIFIED = "disqualified"    # e.g. the retrieval canary fired

    @property
    def scoreable(self) -> bool:
        return self in (
            TerminalStatus.COMPLETED,
            TerminalStatus.BUDGET_EXHAUSTED,
            TerminalStatus.ABSTAINED,
        )


@dataclass(frozen=True)
class Submission:
    """One immutable scored artifact.

    `stage` separates the pre-registered zero-evidence submission from the final one, which
    is what makes the prior-to-posterior delta computable at all. `digest` is over the
    canonical JSON of the predictions alone, so it is stable against metadata changes and
    comparable across runs.
    """

    run_id: str
    stage: str                       # "prior" (t=0, before the budget opens) or "posterior"
    credits_spent: int
    predictions: dict[str, float]    # item id -> probability or score
    labels: dict[str, int]           # item id -> binary call, possibly empty
    written_at: str
    digest: str

    @classmethod
    def build(
        cls,
        run_id: str,
        stage: str,
        predictions: dict[str, float],
        labels: dict[str, int] | None = None,
        credits_spent: int = 0,
    ) -> "Submission":
        if stage not in ("prior", "posterior"):
            raise ValueError(f"stage must be 'prior' or 'posterior', got {stage!r}")
        if not predictions:
            raise ValueError("a submission with no predictions is not a submission")
        labels = dict(labels or {})
        unknown = set(labels) - set(predictions)
        if unknown:
            raise ValueError(f"labels for items with no prediction: {sorted(unknown)[:5]}")
        return cls(
            run_id=run_id,
            stage=stage,
            credits_spent=credits_spent,
            predictions=dict(predictions),
            labels=labels,
            written_at=datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            digest=digest_of(predictions, labels),
        )

    def path_in(self, run_dir: Path) -> Path:
        return run_dir / f"submission_{self.stage}.json"

    def to_json(self) -> str:
        return json.dumps(
            {
                "run_id": self.run_id,
                "stage": self.stage,
                "credits_spent": self.credits_spent,
                "written_at": self.written_at,
                "digest": self.digest,
                "predictions": self.predictions,
                "labels": self.labels,
            },
            indent=2,
            sort_keys=True,
        )

    @property
    def positive_calls(self) -> int:
        return sum(1 for v in self.labels.values() if v == 1)


def digest_of(predictions: dict[str, float], labels: dict[str, int] | None = None) -> str:
    """sha256 over canonical JSON of the answers. Floats are rounded so that a
    re-serialisation cannot change the hash of an unchanged submission."""
    payload = {
        "predictions": {k: round(float(v), 9) for k, v in sorted(predictions.items())},
        "labels": {k: int(v) for k, v in sorted((labels or {}).items())},
    }
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return "sha256:" + hashlib.sha256(blob).hexdigest()


def freeze(submission: Submission, run_dir: Path) -> Path:
    """Write once. Raise if a different submission is already frozen at this stage.

    Idempotent on identical content, so a retried write is harmless, and fatal on changed
    content, so an answer edited after a result arrived cannot be published quietly.
    """
    run_dir.mkdir(parents=True, exist_ok=True)
    path = submission.path_in(run_dir)
    if path.exists():
        existing = json.loads(path.read_text(encoding="utf-8"))
        if existing.get("digest") != submission.digest:
            raise PermissionError(
                f"{path.name} is already frozen with digest {existing.get('digest')} "
                f"and the new content hashes to {submission.digest}; submissions are "
                "write-once so that a post-hoc edit cannot be published"
            )
        return path
    path.write_text(submission.to_json() + "\n", encoding="utf-8")
    return path


def load(run_dir: Path, stage: str) -> Submission | None:
    path = run_dir / f"submission_{stage}.json"
    if not path.exists():
        return None
    raw = json.loads(path.read_text(encoding="utf-8"))
    return Submission(
        run_id=raw["run_id"],
        stage=raw["stage"],
        credits_spent=raw["credits_spent"],
        predictions={k: float(v) for k, v in raw["predictions"].items()},
        labels={k: int(v) for k, v in raw.get("labels", {}).items()},
        written_at=raw["written_at"],
        digest=raw["digest"],
    )


def verify(run_dir: Path, stage: str) -> bool:
    """Recompute the hash of a frozen submission. False means the file was edited on disk."""
    sub = load(run_dir, stage)
    if sub is None:
        return False
    return digest_of(sub.predictions, sub.labels) == sub.digest


@dataclass(frozen=True)
class RunRecord:
    """What a results table needs per run, including why it stopped."""

    run_id: str
    status: TerminalStatus
    credits_spent: int
    budget: int
    prior_digest: str | None
    posterior_digest: str | None
    detail: str = ""

    @property
    def budget_fraction(self) -> float:
        return self.credits_spent / self.budget if self.budget else 0.0

    @property
    def scoreable(self) -> bool:
        """Scoreable needs a terminal status that allows it *and* a frozen posterior."""
        return self.status.scoreable and self.posterior_digest is not None

    def to_dict(self) -> dict[str, object]:
        return {
            "run_id": self.run_id,
            "status": self.status.value,
            "credits_spent": self.credits_spent,
            "budget": self.budget,
            "budget_fraction": round(self.budget_fraction, 4),
            "prior_digest": self.prior_digest,
            "posterior_digest": self.posterior_digest,
            "scoreable": self.scoreable,
            "detail": self.detail,
        }
