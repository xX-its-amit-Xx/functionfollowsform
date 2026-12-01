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
    min_positives: int = 5,
) -> dict[str, Any]:
    """Score lethal ranking, separating genes that can be assessed from those that cannot.

    A gene with no positives yields an undefined AUPRC, and a gene with one or
    two positives yields an unstable one. Averaging over whatever happens to be
    defined silently drops the first group and gives the second equal weight
    with a gene carrying hundreds of variants. Both are read as evidence when
    they are absences of measurement.

    Genes are therefore reported as `capable` or `undetermined`, the macro
    average is taken over capable genes only and names its denominator, and the
    undetermined genes are listed rather than discarded.

    Positive count correlates strongly with protein length in base editor
    screens, so a macro per-gene average is partly an average over length.
    `pooled_auprc` is reported beside it and does not share that weighting.
    """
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
        positives = sum(labels)
        capable = positives >= min_positives and positives < len(rows)
        if positives == 0:
            status, reason = "undetermined", "no positive variants in this gene"
        elif positives == len(rows):
            status, reason = "undetermined", "no negative variants in this gene"
        elif positives < min_positives:
            status, reason = (
                "undetermined",
                f"{positives} positives, below the required {min_positives}",
            )
        else:
            status, reason = "capable", ""
        per_gene[gene] = {
            "n": len(rows),
            "positives": positives,
            "status": status,
            "reason": reason,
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

    capable_genes = sorted(g for g, item in per_gene.items() if item["status"] == "capable")
    undetermined = {
        gene: {"n": item["n"], "positives": item["positives"], "reason": item["reason"]}
        for gene, item in sorted(per_gene.items())
        if item["status"] == "undetermined"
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
        "min_positives_for_capable": min_positives,
        "genes_total": len(per_gene),
        "genes_capable": len(capable_genes),
        "genes_undetermined": len(undetermined),
        "undetermined_genes": undetermined,
        "macro_gene_auprc": mean_defined(
            per_gene[gene]["auprc"] for gene in capable_genes
        ),
        "macro_gene_auroc": mean_defined(
            per_gene[gene]["auroc"] for gene in capable_genes
        ),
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
        "caveats": [
            "macro_gene_auprc is averaged over capable genes only; "
            "genes_undetermined names what it could not cover.",
            "An undetermined gene is an absence of measurement, not evidence of "
            "no signal. Do not report it as a negative result.",
            "Positive count correlates with protein length, so a per-gene macro "
            "average partly averages over length. Compare with pooled_auprc.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--lethal-threshold", type=float)
    parser.add_argument("--higher-lfc-is-more-lethal", action="store_true")
    parser.add_argument("--top-k", type=int, nargs="+", default=[10, 50, 100])
    parser.add_argument(
        "--min-positives", type=int, default=5,
        help="Genes with fewer positives are reported as undetermined, not dropped.",
    )
    args = parser.parse_args()
    write_report(
        score(
            args.truth,
            args.predictions,
            args.lethal_threshold,
            not args.higher_lfc_is_more_lethal,
            args.top_k,
            args.min_positives,
        ),
        args.output,
    )


if __name__ == "__main__":
    main()
