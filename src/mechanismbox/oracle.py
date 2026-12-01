"""The budgeted oracle. Holds query-pool values only, and writes the trace as it goes.

Rules, all of them checkable by the evaluator's `validate_trace.py`:

* 10 credits. One credit per new `(variant_id, assay_id)`.
* A repeat of a pair already revealed is cached and free.
* The 11th distinct request is refused, free and valueless.
* A sealed pair and a pair outside the menu are refused, typed, free and valueless.
* The oracle never holds a sealed value: `for_split` raises if asked to.

One purchase is one `purchase()` call, which writes the preregistration, the ledger
event and the post update in that order with increasing timestamps. Keeping the three
writes inside one method is what makes a trace that fails preregistration impossible
to produce rather than merely unlikely.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path

from mechanismbox.dataset import Dataset, Pair
from mechanismbox.splits import Split

BUDGET = 10
EPOCH = datetime(2026, 12, 1, 9, 0, 0, tzinfo=timezone.utc)

OBSERVED = "observed"
SEALED = "sealed"
INVALID = "invalid"
EXHAUSTED = "budget_exhausted"


@dataclass(frozen=True)
class Result:
    """What a request returns. `z is None` for every refusal, so a refusal is unusable."""

    pair: Pair
    status: str
    charge: int
    remaining: int
    event_id: str
    z: float | None


class Oracle:
    def __init__(
        self,
        values: dict[Pair, float],
        sealed: frozenset[Pair],
        run_dir: Path,
        budget: int = BUDGET,
    ) -> None:
        leaked = sealed & set(values)
        if leaked:
            raise AssertionError(f"oracle was handed {len(leaked)} sealed values")
        self._values = dict(values)
        self._sealed = frozenset(sealed)
        self._budget = budget
        self._spent = 0
        self._revealed: dict[Pair, float] = {}
        self._tick = 0
        self._ledger = run_dir / "ledger.jsonl"
        self._notebook = run_dir / "notebook.jsonl"
        run_dir.mkdir(parents=True, exist_ok=True)
        self._ledger.write_text("", encoding="utf-8")
        self._notebook.write_text("", encoding="utf-8")

    @classmethod
    def for_split(cls, dataset: Dataset, split: Split, run_dir: Path, budget: int = BUDGET) -> "Oracle":
        """The only constructor a run uses: query-pool values, nothing else."""
        return cls(
            values={pair: dataset.z(pair) for pair in split.query},
            sealed=frozenset(split.sealed),
            run_dir=run_dir,
            budget=budget,
        )

    @property
    def spent(self) -> int:
        return self._spent

    @property
    def remaining(self) -> int:
        return self._budget - self._spent

    @property
    def revealed(self) -> dict[Pair, float]:
        return dict(self._revealed)

    def purchase(
        self, pair: Pair, hypothesis_ids: list[str], rationale: str, note: str = ""
    ) -> Result:
        """Preregister, request, record. The only way to spend a credit."""
        pre_entry_id = f"pre-{len(self._revealed) + 1}-{self._tick}"
        self._write(
            self._notebook,
            {
                "entry_id": pre_entry_id,
                "phase": "pre",
                "timestamp": self._stamp(),
                "hypothesis_ids": list(hypothesis_ids),
                "rationale": rationale,
                "requested_variant_id": pair[0],
                "requested_assay_id": pair[1],
            },
        )
        status, charge, z = self._classify(pair)
        self._spent += charge
        event_id = f"event-{self._tick}"
        self._write(
            self._ledger,
            {
                "event_id": event_id,
                "variant_id": pair[0],
                "assay_id": pair[1],
                "status": status,
                "charge": charge,
                "remaining": self.remaining,
                "pre_entry_id": pre_entry_id,
                "timestamp": self._stamp(),
            },
        )
        if z is not None:
            self._revealed[pair] = z
            self._write(
                self._notebook,
                {
                    "entry_id": f"post-{self._tick}",
                    "phase": "post",
                    "timestamp": self._stamp(),
                    "hypothesis_ids": list(hypothesis_ids),
                    "result_event_id": event_id,
                    "observed_z": z,
                    "note": note,
                },
            )
        return Result(pair, status, charge, self.remaining, event_id, z)

    def finalize(self, note: str) -> None:
        self._write(
            self._notebook,
            {
                "entry_id": f"final-{self._tick}",
                "phase": "final",
                "timestamp": self._stamp(),
                "hypothesis_ids": [],
                "note": note,
                "credits_spent": self._spent,
            },
        )

    def _classify(self, pair: Pair) -> tuple[str, int, float | None]:
        if pair in self._sealed:
            return SEALED, 0, None
        if pair in self._revealed:
            return OBSERVED, 0, self._revealed[pair]  # cached, free
        if pair not in self._values:
            return INVALID, 0, None
        if self.remaining <= 0:
            return EXHAUSTED, 0, None
        return OBSERVED, 1, self._values[pair]

    def _stamp(self) -> str:
        self._tick += 1
        return (EPOCH + timedelta(seconds=self._tick)).isoformat().replace("+00:00", "Z")

    @staticmethod
    def _write(path: Path, record: dict[str, object]) -> None:
        with path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(record) + "\n")
