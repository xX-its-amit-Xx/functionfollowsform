"""The one reader. Parses the screen TSV at the boundary, emits canonical records.

Scope: BRCA1 and BRCA2 missense variants from the Hanna et al. base-editor screens.

The mapping to the evaluator's contract, fixed here and nowhere else:

    variant_id      <GENE>:p.<mutation>        e.g. BRCA1:p.T322I
    assay_id        the six screen arms        e.g. A375_BE3
    score           z_<arm>
    disrupted       hit_<arm>
    score_direction lower_is_disrupted
    variant_class   the gene

`variant_class` is the gene because it is public (a column of the source table),
because it is not a function of the value being predicted, and because both classes
are large enough for a per-class Spearman to be defined. The evaluator's own fixture
uses `depleted`/`tolerated`, which is a threshold on the truth score and so stratifies
the metric by the answer; the gene does not.

A cell with no z or no hit is missing, never zero: the pair is simply absent from
`measurements`, so 332 variants x 6 arms = 1992 cells yield 1986 measured pairs.
"""

from __future__ import annotations

import csv
from pathlib import Path

from pydantic import BaseModel, ConfigDict

GENES = ("BRCA1", "BRCA2")
ARMS = (
    "A375_BE3",
    "HA1E_BE3",
    "HAP1_BE3",
    "MELJUSO_BE3",
    "OVCAR8_BE3",
    "A375_BE4",
)
SCORE_DIRECTION = "lower_is_disrupted"
TRUTH_COLUMNS = (
    "variant_id",
    "assay_id",
    "score",
    "disrupted",
    "variant_class",
    "score_direction",
)

Pair = tuple[str, str]


class Variant(BaseModel):
    """One missense variant. Everything here is public: no measured value."""

    model_config = ConfigDict(frozen=True)

    variant_id: str
    gene: str
    position: int
    ref: str
    alt: str
    mutation_type: str
    n_screens: int


class Measurement(BaseModel):
    """One (variant, arm) readout. `z` is the truth score, `hit` the truth label."""

    model_config = ConfigDict(frozen=True)

    variant_id: str
    assay_id: str
    z: float
    hit: int


class Dataset(BaseModel):
    model_config = ConfigDict(frozen=True)

    variants: dict[str, Variant]
    measurements: dict[str, Measurement]  # "variant_id|assay_id" -> Measurement

    def pairs(self) -> tuple[Pair, ...]:
        return tuple(sorted(key(m) for m in self.measurements.values()))

    def z(self, pair: Pair) -> float:
        return self.measurements[f"{pair[0]}|{pair[1]}"].z

    def hit(self, pair: Pair) -> int:
        return self.measurements[f"{pair[0]}|{pair[1]}"].hit


def key(measurement: Measurement) -> Pair:
    return (measurement.variant_id, measurement.assay_id)


def load(tsv_path: Path | str) -> Dataset:
    """Read the TSV, keep BRCA1/BRCA2, drop cells with no value. Raises on a bad row."""
    variants: dict[str, Variant] = {}
    measurements: dict[str, Measurement] = {}
    with Path(tsv_path).open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["Gene"] not in GENES:
                continue
            variant_id = f'{row["Gene"]}:p.{row["mutation"]}'
            if variant_id in variants:
                raise ValueError(f"duplicate variant_id in source table: {variant_id}")
            variants[variant_id] = Variant(
                variant_id=variant_id,
                gene=row["Gene"],
                position=int(row["position"]),
                ref=row["ref"],
                alt=row["alt"],
                mutation_type=row["mutation_type"],
                n_screens=int(row["n_screens"]),
            )
            for arm in ARMS:
                z_text = (row[f"z_{arm}"] or "").strip()
                hit_text = (row[f"hit_{arm}"] or "").strip()
                if not z_text or not hit_text:
                    continue  # missing stays missing
                measurements[f"{variant_id}|{arm}"] = Measurement(
                    variant_id=variant_id, assay_id=arm, z=float(z_text), hit=int(hit_text)
                )
    if not variants:
        raise ValueError(f"no {'/'.join(GENES)} rows in {tsv_path}")
    return Dataset(variants=variants, measurements=measurements)


def write_truth(dataset: Dataset, path: Path, pairs: tuple[Pair, ...] | None = None) -> int:
    """Write `molecular_truth.csv` for `pairs` (default: every measured pair)."""
    chosen = dataset.pairs() if pairs is None else tuple(sorted(pairs))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(TRUTH_COLUMNS)
        for variant_id, assay_id in chosen:
            writer.writerow(
                [
                    variant_id,
                    assay_id,
                    f"{dataset.z((variant_id, assay_id)):.4f}",
                    dataset.hit((variant_id, assay_id)),
                    dataset.variants[variant_id].gene,
                    SCORE_DIRECTION,
                ]
            )
    return len(chosen)


def summary(dataset: Dataset) -> dict[str, object]:
    """The numbers to check a load against, so a silent half-read cannot pass."""
    per_arm = {
        arm: [m for m in dataset.measurements.values() if m.assay_id == arm] for arm in ARMS
    }
    hits_per_variant: dict[str, int] = {}
    for measurement in dataset.measurements.values():
        hits_per_variant[measurement.variant_id] = (
            hits_per_variant.get(measurement.variant_id, 0) + measurement.hit
        )
    band = sum(1 for count in hits_per_variant.values() if 1 <= count <= 5)
    return {
        "variants": len(dataset.variants),
        "cells": len(dataset.variants) * len(ARMS),
        "measured_pairs": len(dataset.measurements),
        "per_gene": {
            gene: sum(1 for v in dataset.variants.values() if v.gene == gene) for gene in GENES
        },
        "per_arm_n": {arm: len(rows) for arm, rows in per_arm.items()},
        "per_arm_hit_rate": {
            arm: round(sum(m.hit for m in rows) / len(rows), 4) for arm, rows in per_arm.items()
        },
        "n_hits_histogram": {
            str(k): sum(1 for c in hits_per_variant.values() if c == k) for k in range(7)
        },
        "grey_band_variants": band,
    }
