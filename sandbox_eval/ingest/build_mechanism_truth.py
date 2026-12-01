"""Build three-class mechanism truth from paired abundance and activity assays.

The mechanism question a single assay cannot answer:

    abundance   activity    mechanism
    low         low         destabilisation - the protein is not there
    normal      low         functional_loss - it is there and broken
    normal      normal      tolerated

The fourth cell, low abundance with normal activity, is not a mechanism. It is
usually assay noise or a reporter artefact, so it is counted and reported as
`anomalous` rather than silently folded into a class.

Why this makes the budget matter: measuring activity alone cannot separate
destabilisation from functional loss. Both read as low activity. The agent must
buy the second assay on the same variant, or infer it from a characterised
neighbour and accept the risk.

Thresholds. Each assay is thresholded independently, from its own controls,
before any variant is scored. Two modes:

    --synonymous-percentile  take the Nth percentile of synonymous variants in
                             that assay. The default of 5 means a variant is
                             called abnormal if it scores below 95% of
                             synonymous variants.
    --threshold              supply the number directly, from the source
                             publication's own cut.

Neither mode may look at the test split. The percentile is computed over the
synonymous controls supplied with the assay, which are not scored targets.

Memorisation. Proteins differ enormously in how much a model has already read
about them. `--arm` records whether this build is a contamination control (a
well-studied protein where a high zero-credit score is expected and is the
point) or a discovery arm. It changes nothing in the data; it labels the
manifest so the two are never compared as if equivalent.
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

DESTABILISATION = "destabilisation"
FUNCTIONAL_LOSS = "functional_loss"
TOLERATED = "tolerated"
ANOMALOUS = "anomalous"
CLASSES = (DESTABILISATION, FUNCTIONAL_LOSS, TOLERATED)

ARMS = ("contamination_control", "discovery")

TRUTH_FIELDS = [
    "variant_id", "protein", "position", "wt_aa", "alt_aa",
    "abundance_score", "activity_score", "abundance_abnormal",
    "activity_abnormal", "mechanism", "arm",
]

READOUT_FIELDS = [
    "variant_id", "assay_id", "score", "disrupted", "variant_class", "score_direction",
]


class BuildError(ValueError):
    """Raised when the assay tables cannot be paired."""


def read_assay(path: Path, variant_column: str, score_column: str,
               consequence_column: str | None) -> tuple[dict[str, float], list[float]]:
    """Return variant -> score, plus the synonymous control scores."""
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        sample = handle.read(4096)
        handle.seek(0)
        delimiter = "\t" if "\t" in sample.split("\n")[0] else ","
        rows = list(csv.DictReader(handle, delimiter=delimiter))
    if not rows:
        raise BuildError(f"{path} has no rows")
    for column in (variant_column, score_column):
        if column not in rows[0]:
            raise BuildError(f"{path} has no column {column!r}; found {sorted(rows[0])}")

    scores: dict[str, float] = {}
    synonymous: list[float] = []
    for line_number, row in enumerate(rows, start=2):
        raw = str(row.get(score_column, "")).strip()
        if not raw or raw.upper() in {"NA", "NAN", "NULL"}:
            continue
        try:
            value = float(raw)
        except ValueError as error:
            raise BuildError(f"{path}:{line_number} has a non-numeric score") from error
        variant = str(row[variant_column]).strip()
        if not variant:
            continue
        consequence = (
            str(row.get(consequence_column, "")).strip().lower()
            if consequence_column else ""
        )
        if consequence in {"synonymous", "silent", "syn"}:
            synonymous.append(value)
            continue
        if variant in scores:
            raise BuildError(f"{path} repeats variant {variant}")
        scores[variant] = value
    return scores, synonymous


def percentile(values: list[float], fraction: float) -> float:
    if not values:
        raise BuildError("No synonymous controls available to set a threshold")
    ordered = sorted(values)
    index = max(0, min(len(ordered) - 1, int(round(fraction / 100.0 * (len(ordered) - 1)))))
    return ordered[index]


def classify(abundance_abnormal: bool, activity_abnormal: bool) -> str:
    if activity_abnormal and abundance_abnormal:
        return DESTABILISATION
    if activity_abnormal and not abundance_abnormal:
        return FUNCTIONAL_LOSS
    if not activity_abnormal and not abundance_abnormal:
        return TOLERATED
    return ANOMALOUS


def build(
    protein: str,
    abundance_path: Path,
    activity_path: Path,
    output_directory: Path,
    variant_column: str,
    score_column: str,
    consequence_column: str | None,
    abundance_threshold: float | None,
    activity_threshold: float | None,
    synonymous_percentile: float,
    arm: str,
) -> dict[str, Any]:
    if arm not in ARMS:
        raise BuildError(f"arm must be one of {ARMS}")

    abundance, abundance_controls = read_assay(
        abundance_path, variant_column, score_column, consequence_column
    )
    activity, activity_controls = read_assay(
        activity_path, variant_column, score_column, consequence_column
    )

    threshold_source = "explicit"
    if abundance_threshold is None:
        abundance_threshold = percentile(abundance_controls, synonymous_percentile)
        threshold_source = f"synonymous_percentile_{synonymous_percentile}"
    if activity_threshold is None:
        activity_threshold = percentile(activity_controls, synonymous_percentile)
        threshold_source = f"synonymous_percentile_{synonymous_percentile}"

    paired = sorted(set(abundance) & set(activity))
    if not paired:
        raise BuildError(
            "No variants measured in both assays. Check that the identifier "
            "column uses the same notation in each file."
        )

    truth: list[dict[str, Any]] = []
    readouts: list[dict[str, Any]] = []
    counts: dict[str, int] = defaultdict(int)

    for variant in paired:
        abundance_score = abundance[variant]
        activity_score = activity[variant]
        abundance_abnormal = abundance_score < abundance_threshold
        activity_abnormal = activity_score < activity_threshold
        mechanism = classify(abundance_abnormal, activity_abnormal)
        counts[mechanism] += 1

        variant_id = variant if ":" in variant else f"{protein}:{variant}"
        truth.append({
            "variant_id": variant_id, "protein": protein,
            "position": "", "wt_aa": "", "alt_aa": "",
            "abundance_score": abundance_score, "activity_score": activity_score,
            "abundance_abnormal": int(abundance_abnormal),
            "activity_abnormal": int(activity_abnormal),
            "mechanism": mechanism, "arm": arm,
        })
        for assay_id, score, abnormal in (
            ("abundance", abundance_score, abundance_abnormal),
            ("activity", activity_score, activity_abnormal),
        ):
            readouts.append({
                "variant_id": variant_id, "assay_id": assay_id, "score": score,
                "disrupted": int(abnormal),
                "variant_class": "depleted" if mechanism != TOLERATED else "tolerated",
                "score_direction": "lower_is_disrupted",
            })

    output_directory.mkdir(parents=True, exist_ok=True)
    for rows, name, fields in (
        (truth, f"{protein}_mechanism_truth.csv", TRUTH_FIELDS),
        (readouts, f"{protein}_molecular_truth.csv", READOUT_FIELDS),
    ):
        with (output_directory / name).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    scored = sum(counts[name] for name in CLASSES)
    abnormal_activity = counts[DESTABILISATION] + counts[FUNCTIONAL_LOSS]
    warnings: list[str] = []
    if counts[ANOMALOUS] > 0.1 * len(paired):
        warnings.append(
            f"{counts[ANOMALOUS]} variants are low-abundance with normal activity "
            "(>10%). Check assay orientation and thresholds before scoring."
        )
    if abnormal_activity and counts[FUNCTIONAL_LOSS] / abnormal_activity < 0.1:
        warnings.append(
            "Under 10% of loss-of-activity variants decouple from abundance. The "
            "two-assay choice is nearly free here, so the budget will not bite."
        )
    for name in CLASSES:
        if counts[name] < 20:
            warnings.append(f"Only {counts[name]} variants in class {name}.")

    manifest = {
        "protein": protein,
        "arm": arm,
        "arm_note": (
            "Expect a high zero-credit score here; that is the measurement, not a "
            "result. Compare discovery arms against it."
            if arm == "contamination_control"
            else "Discovery arm. Report separately from any contamination control."
        ),
        "sources": {
            "abundance": abundance_path.name,
            "activity": activity_path.name,
        },
        "variants": {
            "abundance_only": len(set(abundance) - set(activity)),
            "activity_only": len(set(activity) - set(abundance)),
            "paired": len(paired),
        },
        "thresholds": {
            "abundance": abundance_threshold,
            "activity": activity_threshold,
            "source": threshold_source,
            "synonymous_controls": {
                "abundance": len(abundance_controls),
                "activity": len(activity_controls),
            },
        },
        "mechanism_counts": dict(counts),
        "decoupled_fraction_of_loss_of_activity": (
            counts[FUNCTIONAL_LOSS] / abnormal_activity if abnormal_activity else None
        ),
        "median_abundance": statistics.median(abundance.values()),
        "median_activity": statistics.median(activity.values()),
        "warnings": warnings,
        "limitations": [
            "A low-abundance variant may also be catalytically dead; this scheme "
            "assigns the simpler explanation and cannot separate the two.",
            "Abundance and activity assays are often run in different systems. "
            "Check that both reflect the same construct and condition.",
            "These are molecular readouts. They do not establish that the "
            "molecular defect causes any organismal or cellular phenotype.",
        ],
    }
    (output_directory / f"{protein}_mechanism_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--protein", required=True)
    parser.add_argument("--abundance", type=Path, required=True)
    parser.add_argument("--activity", type=Path, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument("--variant-column", default="hgvs_pro")
    parser.add_argument("--score-column", default="score")
    parser.add_argument("--consequence-column")
    parser.add_argument("--abundance-threshold", type=float)
    parser.add_argument("--activity-threshold", type=float)
    parser.add_argument("--synonymous-percentile", type=float, default=5.0)
    parser.add_argument("--arm", choices=ARMS, default="discovery")
    args = parser.parse_args()

    manifest = build(
        args.protein, args.abundance, args.activity, args.output_directory,
        args.variant_column, args.score_column, args.consequence_column,
        args.abundance_threshold, args.activity_threshold,
        args.synonymous_percentile, args.arm,
    )
    print(json.dumps(manifest, indent=2))
    for warning in manifest["warnings"]:
        print(f"WARNING: {warning}")


if __name__ == "__main__":
    main()
