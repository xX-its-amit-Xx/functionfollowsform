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

Two rules were added after an archive of 31 runs on a comparable box was audited:

* **A replicate can be priced below a new query** (`replicate_price`). A replicate here is
  the same variant read in a *different* arm, which is the only independent redraw this
  dataset offers; a repeat of the identical pair was already free, but that is a cache, not
  a reading. Flat pricing makes n=1 the rational choice, and in that archive 195 of 206
  measured missense came back on a single guide, so one run had to spend budget discovering
  the assay's variance instead of the biology. The default stays at 1, equal to a new query,
  because every result currently in the README was measured under flat pricing and changing
  the default would silently invalidate them. Pass `replicate_price=0` to adopt the
  recommendation, and re-run the comparisons when you do.
* **The first notebook entry is forced before any data arrives** (`open_notebook`). An
  entry-1-before-any-result rule makes retroactive narrative cleanup impossible, and it is
  what lets you audit when a theory actually changed rather than when it was described.
  `purchase` raises until it has been called.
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

# Equal to a new query, which preserves every measured result in the README. Set to 0 to
# adopt the recommendation that replicates be cheaper than new readings.
REPLICATE_PRICE = 1

OBSERVED = "observed"
REPLICATE = "replicate"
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

    @property
    def is_replicate(self) -> bool:
        return self.status == REPLICATE


class Oracle:
    def __init__(
        self,
        values: dict[Pair, float],
        sealed: frozenset[Pair],
        run_dir: Path,
        budget: int = BUDGET,
        replicate_price: int = REPLICATE_PRICE,
    ) -> None:
        leaked = sealed & set(values)
        if leaked:
            raise AssertionError(f"oracle was handed {len(leaked)} sealed values")
        if replicate_price < 0:
            raise ValueError("replicate_price cannot be negative")
        self._values = dict(values)
        self._sealed = frozenset(sealed)
        self._budget = budget
        self._replicate_price = replicate_price
        self._spent = 0
        self._revealed: dict[Pair, float] = {}
        self._opened = False
        self._tick = 0
        self._ledger = run_dir / "ledger.jsonl"
        self._notebook = run_dir / "notebook.jsonl"
        run_dir.mkdir(parents=True, exist_ok=True)
        self._ledger.write_text("", encoding="utf-8")
        self._notebook.write_text("", encoding="utf-8")

    @classmethod
    def for_split(
        cls,
        dataset: Dataset,
        split: Split,
        run_dir: Path,
        budget: int = BUDGET,
        replicate_price: int = REPLICATE_PRICE,
    ) -> "Oracle":
        """The only constructor a run uses: query-pool values, nothing else."""
        return cls(
            values={pair: dataset.z(pair) for pair in split.query},
            sealed=frozenset(split.sealed),
            run_dir=run_dir,
            budget=budget,
            replicate_price=replicate_price,
        )

    def open_notebook(self, theory: str) -> None:
        """Entry 1, forced before any data arrives. `purchase` raises until this is called.

        The entry is append-only like every other, so the theory a run started with cannot be
        rewritten once results contradict it.
        """
        if self._opened:
            raise PermissionError("the opening entry is written once and cannot be revised")
        if not theory.strip():
            raise ValueError("the opening entry needs a stated theory")
        self._opened = True
        self._write(
            self._notebook,
            {
                "entry_id": "entry-1",
                "phase": "opening",
                "timestamp": self._stamp(),
                "hypothesis_ids": [],
                "note": theory,
                "credits_spent": 0,
            },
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
        self,
        pair: Pair,
        hypothesis_ids: list[str],
        rationale: str,
        note: str = "",
        expectation: dict[str, object] | None = None,
    ) -> Result:
        """Preregister, request, record. The only way to spend a credit.

        `expectation` is the falsifiable form of the rationale -- direction, threshold and the
        agent's own confidence -- recorded before the value is revealed so that
        `audit.grade_expectations` can score it afterwards. It is optional here and required
        by the policy contract, because a harness that demands it of every caller cannot read
        an existing trace.
        """
        if not self._opened:
            raise PermissionError(
                "open_notebook() must record a theory before the first purchase: "
                "an opening entry written after a result is not a preregistration"
            )
        pre_entry_id = f"pre-{len(self._revealed) + 1}-{self._tick}"
        self._write(
            self._notebook,
            {
                "entry_id": pre_entry_id,
                "phase": "pre",
                "timestamp": self._stamp(),
                "hypothesis_ids": list(hypothesis_ids),
                "rationale": rationale,
                "expectation": dict(expectation) if expectation else None,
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
        price = self._replicate_price if self._is_replicate(pair) else 1
        if price and self.remaining < price:
            return EXHAUSTED, 0, None
        return (REPLICATE if self._is_replicate(pair) else OBSERVED), price, self._values[pair]

    def _is_replicate(self, pair: Pair) -> bool:
        """Same variant, already read in another arm: an independent redraw, not a cache hit."""
        variant_id = pair[0]
        return any(v == variant_id for v, _ in self._revealed)

    def _stamp(self) -> str:
        self._tick += 1
        return (EPOCH + timedelta(seconds=self._tick)).isoformat().replace("+00:00", "Z")

    @staticmethod
    def _write(path: Path, record: dict[str, object]) -> None:
        with path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(record) + "\n")
