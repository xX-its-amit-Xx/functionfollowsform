"""Seeded partition of the measured pairs into public anchors / query pool / sealed test.

The unit of assignment is a **contiguous residue block**, not a variant: residues
`position // BLOCK_SIZE` within one gene move together, so an immediate neighbour of a
sealed residue is sealed with it. Measured, on the BRCA1/BRCA2 slice: a neighbourhood
estimator reaches Spearman +0.24 against held-out z when neighbours at any distance are
visible, and -0.02 when neighbours closer than 25 residues are hidden. Almost all of the
free positional signal is the immediate neighbour, which is exactly what the block
assignment takes away.

BLOCK_SIZE = 25 gives 154 non-empty blocks over the 332 variants (63 of them singletons,
largest 8 variants). 154 groups is the number that matters: it is enough that filling a
30/40/30 quota over pairs lands within about one point of target, which two genes or a
handful of domains could not do.

Because a block carries all six of its arms, a sealed variant is never observable in any
arm. That is a property of the partition, not a bug, and it is why a credit can only
sharpen the regional and substitution-class structure the engine infers. `audit` states
the disjointness that makes the claim checkable.
"""

from __future__ import annotations

import json
import random
from pathlib import Path

from pydantic import BaseModel, ConfigDict

from mechanismbox.dataset import ARMS, Dataset, Pair

BLOCK_SIZE = 25
PARTS = ("anchor", "query", "sealed")
TARGET = {"anchor": 0.30, "query": 0.40, "sealed": 0.30}

Block = tuple[str, int]


class Split(BaseModel):
    model_config = ConfigDict(frozen=True)

    seed: int
    block_size: int
    anchor: tuple[Pair, ...]
    query: tuple[Pair, ...]
    sealed: tuple[Pair, ...]
    blocks: dict[str, str]  # "GENE:index" -> part

    def part_pairs(self, part: str) -> tuple[Pair, ...]:
        return {"anchor": self.anchor, "query": self.query, "sealed": self.sealed}[part]


def block_of(gene: str, position: int, block_size: int = BLOCK_SIZE) -> Block:
    return (gene, position // block_size)


def partition(dataset: Dataset, seed: int, block_size: int = BLOCK_SIZE) -> Split:
    """Shuffle the blocks, then fill the three pair quotas in shuffled order.

    Greedy on the most-starved quota, which keeps each part within about a point of
    its target without ever splitting a block.
    """
    members: dict[Block, list[str]] = {}
    for variant in dataset.variants.values():
        members.setdefault(block_of(variant.gene, variant.position, block_size), []).append(
            variant.variant_id
        )
    order = sorted(members)
    random.Random(seed).shuffle(order)

    total = len(dataset.measurements)
    quota = {part: TARGET[part] * total for part in PARTS}
    filled = dict.fromkeys(PARTS, 0)
    assigned: dict[Block, str] = {}
    for block in order:
        pairs = _pairs_of(dataset, members[block])
        part = max(PARTS, key=lambda p: (quota[p] - filled[p]) / quota[p])
        assigned[block] = part
        filled[part] += len(pairs)

    buckets: dict[str, list[Pair]] = {part: [] for part in PARTS}
    for block, part in assigned.items():
        buckets[part].extend(_pairs_of(dataset, members[block]))
    return Split(
        seed=seed,
        block_size=block_size,
        anchor=tuple(sorted(buckets["anchor"])),
        query=tuple(sorted(buckets["query"])),
        sealed=tuple(sorted(buckets["sealed"])),
        blocks={f"{gene}:{index}": part for (gene, index), part in sorted(assigned.items())},
    )


def _pairs_of(dataset: Dataset, variant_ids: list[str]) -> list[Pair]:
    return [
        (variant_id, arm)
        for variant_id in sorted(variant_ids)
        for arm in ARMS
        if f"{variant_id}|{arm}" in dataset.measurements
    ]


def audit(split: Split, dataset: Dataset) -> dict[str, object]:
    """Assert the three sets are pairwise disjoint in pairs and in residue blocks."""
    sets = {part: set(split.part_pairs(part)) for part in PARTS}
    blocks = {
        part: {
            block_of(
                dataset.variants[variant_id].gene,
                dataset.variants[variant_id].position,
                split.block_size,
            )
            for variant_id, _ in sets[part]
        }
        for part in PARTS
    }
    for left in PARTS:
        for right in PARTS:
            if left >= right:
                continue
            overlap = sets[left] & sets[right]
            if overlap:
                raise AssertionError(f"{left}/{right} share {len(overlap)} pairs")
            shared = blocks[left] & blocks[right]
            if shared:
                raise AssertionError(f"{left}/{right} share residue blocks {sorted(shared)[:5]}")
    covered = set().union(*sets.values())
    if covered != set(dataset.pairs()):
        raise AssertionError(
            f"partition covers {len(covered)} pairs of {len(dataset.pairs())}"
        )
    return {
        "seed": split.seed,
        "block_size": split.block_size,
        "blocks_total": len(split.blocks),
        "pairs_total": len(covered),
        "pairs": {part: len(sets[part]) for part in PARTS},
        "pair_fraction": {
            part: round(len(sets[part]) / len(covered), 4) for part in PARTS
        },
        "blocks": {part: len(blocks[part]) for part in PARTS},
        "variants": {part: len({v for v, _ in sets[part]}) for part in PARTS},
        "pairwise_disjoint_pairs": True,
        "pairwise_disjoint_blocks": True,
    }


def write_manifest(split: Split, dataset: Dataset, path: Path) -> dict[str, object]:
    report = audit(split, dataset)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps({"audit": report, "split": split.model_dump(mode="json")}, indent=2) + "\n",
        encoding="utf-8",
    )
    return report


def write_sealed_pairs(split: Split, path: Path) -> int:
    """`sealed_pairs.csv`: the pairs the oracle must refuse, in the evaluator's columns."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["variant_id,assay_id"]
    lines += [f"{variant_id},{assay_id}" for variant_id, assay_id in split.sealed]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return len(split.sealed)
