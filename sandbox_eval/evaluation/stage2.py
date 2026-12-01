from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path
from typing import Any

try:
    from .common import mean_defined, parse_float, read_csv, row_map, safe_pearson, safe_spearman, write_report
except ImportError:
    from common import mean_defined, parse_float, read_csv, row_map, safe_pearson, safe_spearman, write_report

KEYS = ["protein_id", "variant_id"]


def score(truth_path: Path, predictions_path: Path) -> dict[str, Any]:
    truth = read_csv(truth_path, [*KEYS, "lfc"], KEYS)
    predictions = read_csv(predictions_path, [*KEYS, "predicted_lfc"], KEYS)
    prediction_map = row_map(predictions, KEYS)
    valid: list[dict[str, Any]] = []
    for truth_row in truth:
        actual = parse_float(truth_row["lfc"], "lfc")
        prediction = prediction_map.get(tuple(truth_row[key] for key in KEYS))
        predicted = parse_float(
            prediction.get("predicted_lfc") if prediction else None,
            "predicted_lfc",
            allow_missing=True,
        )
        if predicted is not None:
            valid.append(
                {
                    "protein_id": truth_row["protein_id"],
                    "actual": actual,
                    "predicted": predicted,
                }
            )

    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in valid:
        grouped[row["protein_id"]].append(row)
    per_protein: dict[str, dict[str, Any]] = {}
    for protein_id in sorted(grouped):
        rows = grouped[protein_id]
        actual = [row["actual"] for row in rows]
        predicted = [row["predicted"] for row in rows]
        residuals = [right - left for left, right in zip(actual, predicted)]
        per_protein[protein_id] = {
            "n": len(rows),
            "spearman": safe_spearman(actual, predicted),
            "pearson": safe_pearson(actual, predicted),
            "mae": sum(abs(value) for value in residuals) / len(residuals),
            "rmse": math.sqrt(sum(value * value for value in residuals) / len(residuals)),
        }

    actual = [row["actual"] for row in valid]
    predicted = [row["predicted"] for row in valid]
    residuals = [right - left for left, right in zip(actual, predicted)]
    return {
        "stage": 2,
        "task": "predict_lfc_for_each_amino_acid_change",
        "primary_metric": "macro_protein_spearman",
        "fixed_denominator": len(truth),
        "predicted_count": len(valid),
        "coverage": len(valid) / len(truth) if truth else 0.0,
        "macro_protein_spearman": mean_defined(item["spearman"] for item in per_protein.values()),
        "macro_protein_pearson": mean_defined(item["pearson"] for item in per_protein.values()),
        "macro_protein_mae": mean_defined(item["mae"] for item in per_protein.values()),
        "macro_protein_rmse": mean_defined(item["rmse"] for item in per_protein.values()),
        "pooled_spearman": safe_spearman(actual, predicted),
        "pooled_mae": sum(abs(value) for value in residuals) / len(residuals) if residuals else None,
        "pooled_rmse": math.sqrt(sum(value * value for value in residuals) / len(residuals))
        if residuals
        else None,
        "per_protein": per_protein,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    write_report(score(args.truth, args.predictions), args.output)


if __name__ == "__main__":
    main()
