"""Four acquisition policies over the shared engine in `engine.py`.

The decision point is the seam. A policy implements `choose`, which returns the next
pair to buy, and `read`, which returns the weight to give what came back. `run.py` owns
the loop, the budget, the trace and the snapshots, so an LLM acquisition policy is a new
`choose` and nothing else, just as an LLM judge is `engine.judge_variant` and nothing
else.

Credits are in the saturated regime on this split, measured rather than asserted: every
sealed variant has all six of its arms sealed, the free anchors already supply 52-62
observation-units behind the median sealed variant, and ten credits move the metric by
about 1.6%. These policies are therefore kept as they were. The round's work went into
the engine, which is what sets the level.
"""

from __future__ import annotations

import random
import statistics as st
from dataclasses import dataclass

from mechanismbox import knowledge
from mechanismbox.dataset import ARMS, Pair
from mechanismbox.engine import (
    CLASS_PSEUDOCOUNT,
    NEIGHBOUR_WINDOW,
    Engine,
    PublicView,
    SealedLeak,
)

NULL_CEILING = -1.0
STRONG_FLOOR = -4.0
NULL_OBSERVATION_WEIGHT = 0.3
MIN_BANDED_CANDIDATES = 30


@dataclass(frozen=True)
class Choice:
    """One purchase decision, with the evidence trail the notebook records."""

    pair: Pair
    hypothesis_ids: tuple[str, ...]
    rationale: str
    prior_ids: tuple[str, ...] = ()
    gates: tuple[str, ...] = ()


class Policy:
    """`choose` picks the next purchase; `read` says what weight the result earns."""

    name = "base"

    def choose(
        self, view: PublicView, engine: Engine, remaining: int, rng: random.Random
    ) -> Choice | None:
        raise NotImplementedError

    def read(self, view: PublicView, engine: Engine, pair: Pair, z: float) -> float:
        return 1.0

    def summary(self) -> dict[str, object]:
        return {}


class NoOracle(Policy):
    """Zero credits. The floor every other policy has to clear."""

    name = "no_oracle"

    def choose(self, view, engine, remaining, rng) -> Choice | None:
        return None


class RandomPolicy(Policy):
    """The baseline: a seeded uniform draw from the unbought menu."""

    name = "random"

    def choose(self, view, engine, remaining, rng) -> Choice | None:
        available = sorted(view.menu - set(view.revealed))
        if not available:
            return None
        return Choice(
            pair=rng.choice(available),
            hypothesis_ids=("h-random",),
            rationale="uniform draw from the query menu",
        )


class Diversity(Policy):
    """Deterministic spread: farthest-point traversal of the residue axis."""

    name = "diversity"

    def __init__(self) -> None:
        self.picked: list[str] = []

    def choose(self, view, engine, remaining, rng) -> Choice | None:
        available = sorted(view.menu - set(view.revealed))
        candidates = sorted({variant_id for variant_id, _ in available})
        candidates = [v for v in candidates if v not in self.picked] or candidates
        if not candidates:
            return None
        chosen = max(candidates, key=lambda v: (_min_distance(view, v, self.picked), v))
        self.picked.append(chosen)
        return Choice(
            pair=min(pair for pair in available if pair[0] == chosen),
            hypothesis_ids=("h-diversity",),
            rationale="farthest-point spread over the residue axis",
        )


# Each prior id gates one mechanical term. A term applies only while `knowledge.select`
# returns its prior, so a prior that drops out of the brief disables its term and the
# `gates` field of every purchase records which were live.
GATES = {
    "ES-saturation-check": "coverage_gap",
    "BP-consequence-class-first": "class_need",
    "MA-null-is-weak": "skip_predicted_null",
    "ES-buy-the-intermediate-band": "skip_predicted_strong",
    "MA-arm-reliability": "reliable_arm",
    "ES-second-guide-is-redundant": "one_per_variant",
    "ES-vary-the-editor-not-the-condition": "one_per_variant",
}


class Priors(Policy):
    """Buy where the free data leaves the sealed set thinnest, as the priors direct."""

    name = "priors"

    def __init__(self) -> None:
        self.bought: set[str] = set()
        self.gate_log: list[tuple[str, ...]] = []
        self.null_reads = 0

    def choose(self, view, engine, remaining, rng) -> Choice | None:
        sealed_variants = sorted({variant_id for variant_id, _ in view.sealed_targets})
        context = knowledge.context_for_purchase(
            assay_id=ARMS[0],
            consequence="missense_variant",
            cell_support=int(
                st.median([engine.region_support(v) for v in sealed_variants] or [0])
            ),
            credits_remaining=remaining,
            arms_available=len(ARMS),
        )
        active = tuple(sorted(prior.id for prior in knowledge.select(context)))
        gates = tuple(sorted({GATES[pid] for pid in active if pid in GATES}))
        self.gate_log.append(gates)
        pair = self._best(view, engine, gates, sealed_variants)
        if pair is None:
            return None
        if "one_per_variant" in gates:
            self.bought.add(pair[0])
        return Choice(
            pair=pair,
            hypothesis_ids=("h-thin-evidence", "h-substitution-class"),
            rationale=f"gates={','.join(gates) or 'none'}\n{knowledge.brief(context)}",
            prior_ids=active,
            gates=gates,
        )

    def read(self, view, engine, pair, z) -> float:
        """A null is a failed edit more often than a tolerant variant: discount it."""
        context = knowledge.context_for_observation(
            assay_id=pair[1],
            fate="unchanged" if z > NULL_CEILING else "died",
            z=z,
            consequence="missense_variant",
        )
        seen = {prior.id for prior in knowledge.select(context)}
        if "MA-null-is-weak" in seen and z > NULL_CEILING:
            self.null_reads += 1
            return NULL_OBSERVATION_WEIGHT
        return 1.0

    def summary(self) -> dict[str, object]:
        return {
            "gate_sets": sorted({gates for gates in self.gate_log}),
            "nulls_discounted": self.null_reads,
        }

    def _best(
        self, view: PublicView, engine: Engine, gates: tuple[str, ...], sealed_variants: list[str]
    ) -> Pair | None:
        available = {
            pair
            for pair in view.menu
            if pair not in view.revealed and pair[0] not in self.bought
        }
        if not available:
            return None
        available = _banded(available, engine, gates)
        thin = {v: 1.0 / (1.0 + engine.neighbourhood(v)[1]) for v in sealed_variants}
        need: dict[str, float] = {}
        for variant_id in sealed_variants:
            ref = view.variants[variant_id].ref
            need[ref] = need.get(ref, 0.0) + 1.0
        class_need = {
            ref: count / (CLASS_PSEUDOCOUNT + engine.class_weight.get(ref, 0.0))
            for ref, count in need.items()
        }
        variants = sorted({variant_id for variant_id, _ in available})
        gap = {v: _coverage_gain(view, v, sealed_variants, thin) for v in variants}
        top_gap = max(gap.values()) or 1.0
        top_need = max(class_need.values(), default=1.0) or 1.0

        def value(variant_id: str) -> float:
            score = 1.0
            if "coverage_gap" in gates:
                score *= 0.25 + gap[variant_id] / top_gap
            if "class_need" in gates:
                score *= 0.25 + class_need.get(view.variants[variant_id].ref, 0.0) / top_need
            return score

        chosen = max(variants, key=lambda v: (value(v), v))
        arms = sorted(pair[1] for pair in available if pair[0] == chosen)
        if "reliable_arm" in gates:
            reliability = engine.arm_reliability()
            return (chosen, max(arms, key=lambda arm: (reliability[arm], arm)))
        return (chosen, arms[0])


def _banded(
    available: set[Pair], engine: Engine, gates: tuple[str, ...]
) -> set[Pair]:
    """Drop predicted nulls and predicted certainties, unless that starves the menu."""
    if not ({"skip_predicted_null", "skip_predicted_strong"} & set(gates)):
        return available
    kept = {
        pair
        for pair in available
        if ("skip_predicted_null" not in gates or engine.predict(*pair) <= NULL_CEILING)
        and ("skip_predicted_strong" not in gates or engine.predict(*pair) >= STRONG_FLOOR)
    }
    return kept if len(kept) >= MIN_BANDED_CANDIDATES else available


def _coverage_gain(
    view: PublicView, variant_id: str, sealed_variants: list[str], thin: dict[str, float]
) -> float:
    """How much sealed evidence a reveal here would add, weighted by how thin it is."""
    here = view.variants[variant_id]
    total = 0.0
    for sealed_id in sealed_variants:
        target = view.variants[sealed_id]
        if target.gene != here.gene:
            continue
        distance = abs(target.position - here.position)
        if distance > NEIGHBOUR_WINDOW:
            continue
        total += (1.0 / (1.0 + distance / NEIGHBOUR_WINDOW)) * thin[sealed_id]
    return total


POLICIES = {
    policy.name: policy for policy in (NoOracle, RandomPolicy, Diversity, Priors)
}


def _min_distance(view: PublicView, variant_id: str, picked: list[str]) -> int:
    if not picked:
        return 10**9
    here = view.variants[variant_id]
    return min(
        abs(view.variants[other].position - here.position)
        + (0 if view.variants[other].gene == here.gene else 10_000)
        for other in picked
    )
