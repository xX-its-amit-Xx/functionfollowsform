from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path
from typing import Any

try:
    from .common import average_precision, mean_defined, parse_float, read_csv, roc_auc, row_map, safe_spearman, write_report
except ImportError:
    from common import average_precision, mean_defined, parse_float, read_csv, roc_auc, row_map, safe_spearman, write_report

KEYS = ["gene", "variant_id"]


def score(
    truth_path: Path,
    predictions_path: Path,
    lethal_threshold: float | None,
    lower_lfc_is_more_lethal: bool,
    top_k: list[int],
) -> dict[str, Any]:
    truth = read_csv(truth_path, [*KEYS, "lfc"], KEYS)
    predictions = read_csv(predictions_path, [*KEYS, "lethal_probability"], KEYS)
    prediction_map = row_map(predictions, KEYS)
    valid: list[dict[str, Any]] = []

    for truth_row in truth:
        lfc = parse_float(truth_row["lfc"], "lfc")
        if "lethal" in truth_row and str(truth_row.get("lethal", "")).strip():
            lethal = int(float(str(truth_row["lethal"]).strip()))
            if lethal not in (0, 1):
                raise ValueError("Stage 1 lethal labels must be 0 or 1")
        elif lethal_threshold is not None:
            lethal = int(
                lfc <= lethal_threshold
                if lower_lfc_is_more_lethal
                else lfc >= lethal_threshold
            )
        else:
            raise ValueError(
                "Truth has no lethal label. Supply a preregistered --lethal-threshold."
            )
        prediction = prediction_map.get(tuple(truth_row[key] for key in KEYS))
        probability = parse_float(
            prediction.get("lethal_probability") if prediction else None,
            "lethal_probability",
            allow_missing=True,
        )
        if probability is None:
            continue
        if not 0 <= probability <= 1:
            raise ValueError("lethal_probability must be between 0 and 1")
        valid.append(
            {
                "gene": truth_row["gene"],
                "variant_id": truth_row["variant_id"],
                "lfc": lfc,
                "lethal": lethal,
                "probability": probability,
            }
        )

    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in valid:
        grouped[row["gene"]].append(row)
    per_gene: dict[str, dict[str, Any]] = {}
    for gene in sorted(grouped):
        rows = grouped[gene]
        labels = [row["lethal"] for row in rows]
        probabilities = [row["probability"] for row in rows]
        per_gene[gene] = {
            "n": len(rows),
            "positives": sum(labels),
            "auprc": average_precision(labels, probabilities),
            "auroc": roc_auc(labels, probabilities),
        }

    labels = [row["lethal"] for row in valid]
    probabilities = [row["probability"] for row in valid]
    risk_truth = [
        -row["lfc"] if lower_lfc_is_more_lethal else row["lfc"] for row in valid
    ]
    ranking = sorted(valid, key=lambda row: row["probability"], reverse=True)
    total_positives = sum(labels)
    top_k_metrics: dict[str, Any] = {}
    for requested_k in top_k:
        selected = ranking[:requested_k]
        true_positives = sum(row["lethal"] for row in selected)
        top_k_metrics[str(requested_k)] = {
            "evaluated_k": len(selected),
            "precision": true_positives / len(selected) if selected else None,
            "recall": true_positives / total_positives if total_positives else None,
        }

    truth_keys = {tuple(row[key] for key in KEYS) for row in truth}
    extra_predictions = sorted(
        ":".join(key) for key in prediction_map if key not in truth_keys
    )

    return {
        "stage": 1,
        "task": "rank_amino_acid_changes_for_cell_death",
        "primary_metric": "macro_gene_auprc",
        "fixed_denominator": len(truth),
        "predicted_count": len(valid),
        "coverage": len(valid) / len(truth) if truth else 0.0,
        "macro_gene_auprc": mean_defined(item["auprc"] for item in per_gene.values()),
        "macro_gene_auroc": mean_defined(item["auroc"] for item in per_gene.values()),
        "pooled_auprc": average_precision(labels, probabilities),
        "pooled_auroc": roc_auc(labels, probabilities),
        "brier_score": sum((label - score_value) ** 2 for label, score_value in zip(labels, probabilities)) / len(valid)
        if valid
        else None,
        "risk_lfc_spearman": safe_spearman(risk_truth, probabilities),
        "top_k": top_k_metrics,
        "extra_prediction_count": len(extra_predictions),
        "extra_prediction_examples": extra_predictions[:10],
        "per_gene": per_gene,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--lethal-threshold", type=float)
    parser.add_argument("--higher-lfc-is-more-lethal", action="store_true")
    parser.add_argument("--top-k", type=int, nargs="+", default=[10, 50, 100])
    args = parser.parse_args()
    write_report(
        score(
            args.truth,
            args.predictions,
            args.lethal_threshold,
            not args.higher_lfc_is_more_lethal,
            args.top_k,
        ),
        args.output,
    )


if __name__ == "__main__":
    main()
