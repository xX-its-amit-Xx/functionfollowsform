"""Primary WHY metric: reconstruction of sealed molecular readouts.

Spec v3 section 3 defines the primary WHY evaluation as the macro-average
per-assay Spearman of fixed sealed molecular readouts at the final budget,
with AUPRC for independently defined disrupted endpoints, MAE, per-assay n
and coverage as diagnostics, and with depleted and tolerated subsets
reported separately.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path
from typing import Any

try:
    from .common import (
        average_precision,
        mean_defined,
        parse_float,
        read_csv,
        roc_auc,
        row_map,
        safe_pearson,
        safe_spearman,
        write_report,
    )
except ImportError:
    from common import (
        average_precision,
        mean_defined,
        parse_float,
        read_csv,
        roc_auc,
        row_map,
        safe_pearson,
        safe_spearman,
        write_report,
    )

KEYS = ["variant_id", "assay_id"]
DIRECTIONS = {"lower_is_disrupted", "higher_is_disrupted"}


def _direction(row: dict[str, str], default: str) -> str:
    value = str(row.get("score_direction", "") or "").strip()
    if not value:
        return default
    if value not in DIRECTIONS:
        raise ValueError(
            f"score_direction must be one of {sorted(DIRECTIONS)}, got: {value}"
        )
    return value


def _risk(score: float, direction: str) -> float:
    return -score if direction == "lower_is_disrupted" else score


def _block(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Score one group of matched (truth, prediction) rows."""
    if not rows:
        return {
            "n": 0,
            "spearman": None,
            "pearson": None,
            "mae": None,
            "rmse": None,
            "auprc": None,
            "auroc": None,
            "disrupted_positives": 0,
        }
    actual = [row["actual"] for row in rows]
    predicted = [row["predicted"] for row in rows]
    residuals = [right - left for left, right in zip(actual, predicted)]

    labelled = [row for row in rows if row["disrupted"] is not None]
    labels = [int(row["disrupted"]) for row in labelled]
    risk = [
        row["disruption_probability"]
        if row["disruption_probability"] is not None
        else _risk(row["predicted"], row["direction"])
        for row in labelled
    ]

    return {
        "n": len(rows),
        "spearman": safe_spearman(actual, predicted),
        "pearson": safe_pearson(actual, predicted),
        "mae": sum(abs(value) for value in residuals) / len(residuals),
        "rmse": math.sqrt(sum(value * value for value in residuals) / len(residuals)),
        "auprc": average_precision(labels, risk) if labelled else None,
        "auroc": roc_auc(labels, risk) if labelled else None,
        "disrupted_positives": sum(labels),
    }


def score(
    truth_path: Path,
    predictions_path: Path,
    default_direction: str,
) -> dict[str, Any]:
    truth = read_csv(truth_path, [*KEYS, "score"], KEYS)
    predictions = read_csv(predictions_path, KEYS, KEYS)
    prediction_map = row_map(predictions, KEYS)

    matched: list[dict[str, Any]] = []
    for truth_row in truth:
        actual = parse_float(truth_row["score"], "score")
        prediction = prediction_map.get(tuple(truth_row[key] for key in KEYS))
        predicted = parse_float(
            prediction.get("predicted_score") if prediction else None,
            "predicted_score",
            allow_missing=True,
        )
        if predicted is None:
            continue
        probability = parse_float(
            prediction.get("disruption_probability") if prediction else None,
            "disruption_probability",
            allow_missing=True,
        )
        if probability is not None and not 0 <= probability <= 1:
            raise ValueError("disruption_probability must be between 0 and 1")

        disrupted_raw = str(truth_row.get("disrupted", "") or "").strip()
        if disrupted_raw:
            disrupted = int(float(disrupted_raw))
            if disrupted not in (0, 1):
                raise ValueError("disrupted labels must be 0 or 1")
        else:
            disrupted = None

        matched.append(
            {
                "variant_id": truth_row["variant_id"],
                "assay_id": truth_row["assay_id"],
                "actual": actual,
                "predicted": predicted,
                "disrupted": disrupted,
                "disruption_probability": probability,
                "direction": _direction(truth_row, default_direction),
                "variant_class": str(truth_row.get("variant_class", "") or "").strip()
                or "unspecified",
            }
        )

    by_assay: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in matched:
        by_assay[row["assay_id"]].append(row)

    per_assay: dict[str, Any] = {}
    for assay_id in sorted(by_assay):
        rows = by_assay[assay_id]
        subsets: dict[str, Any] = {}
        by_class: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for row in rows:
            by_class[row["variant_class"]].append(row)
        for variant_class in sorted(by_class):
            subsets[variant_class] = _block(by_class[variant_class])
        entry = _block(rows)
        entry["by_variant_class"] = subsets
        per_assay[assay_id] = entry

    truth_assays = sorted({row["assay_id"] for row in truth})
    scored_assays = sorted(per_assay)
    undefined = [
        assay_id for assay_id in scored_assays if per_assay[assay_id]["spearman"] is None
    ]

    return {
        "stage": "why_primary",
        "task": "reconstruct_sealed_molecular_readouts",
        "primary_metric": "macro_assay_spearman",
        "fixed_denominator": len(truth),
        "predicted_count": len(matched),
        "coverage": len(matched) / len(truth) if truth else 0.0,
        "assays_in_truth": truth_assays,
        "assays_scored": scored_assays,
        "assays_with_undefined_spearman": undefined,
        "macro_assay_spearman": mean_defined(
            item["spearman"] for item in per_assay.values()
        ),
        "macro_assay_mae": mean_defined(item["mae"] for item in per_assay.values()),
        "macro_assay_rmse": mean_defined(item["rmse"] for item in per_assay.values()),
        "macro_assay_auprc": mean_defined(item["auprc"] for item in per_assay.values()),
        "macro_assay_auroc": mean_defined(item["auroc"] for item in per_assay.values()),
        "per_assay": per_assay,
        "notes": [
            "A measured molecular defect is not by itself a causal proof of fitness loss.",
            "Macro averages ignore assays whose metric is undefined; see "
            "assays_with_undefined_spearman and per-assay n before comparing runs.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Score sealed molecular readout reconstruction (primary WHY metric)."
    )
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--default-score-direction",
        choices=sorted(DIRECTIONS),
        default="lower_is_disrupted",
        help="Used for truth rows without a score_direction column.",
    )
    args = parser.parse_args()
    write_report(
        score(args.truth, args.predictions, args.default_score_direction), args.output
    )


if __name__ == "__main__":
    main()
