from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

try:
    from .common import average_precision, binary_f1, mean_defined, parse_float, read_csv, row_map, write_report
except ImportError:
    from common import average_precision, binary_f1, mean_defined, parse_float, read_csv, row_map, write_report

DEFAULT_LABELS = [
    "reduced_abundance",
    "catalytic_loss",
    "partner_binding_loss",
    "altered_ptm",
    "altered_localization",
    "altered_regulation",
    "rna_splicing",
    "other",
    "unknown",
]


def parse_labels(value: object) -> set[str]:
    if value is None or not str(value).strip():
        return set()
    return {item.strip() for item in str(value).split(";") if item.strip()}


def score(
    truth_path: Path,
    predictions_path: Path,
    labels: list[str],
    probability_threshold: float,
) -> dict[str, Any]:
    truth = read_csv(truth_path, ["variant_id", "mechanism_labels"], ["variant_id"])
    predictions = read_csv(predictions_path, ["variant_id"], ["variant_id"])
    prediction_map = row_map(predictions, ["variant_id"])
    true_sets: list[set[str]] = []
    predicted_sets: list[set[str]] = []
    probability_rows: list[dict[str, float | None]] = []

    for truth_row in truth:
        actual = parse_labels(truth_row["mechanism_labels"])
        prediction = prediction_map.get((truth_row["variant_id"],), {})
        probabilities = {
            label: parse_float(
                prediction.get(f"prob__{label}"),
                f"prob__{label}",
                allow_missing=True,
            )
            for label in labels
        }
        for label, value in probabilities.items():
            if value is not None and not 0 <= value <= 1:
                raise ValueError(f"prob__{label} must be between 0 and 1")
        if str(prediction.get("mechanism_labels", "")).strip():
            predicted = parse_labels(prediction["mechanism_labels"])
        else:
            predicted = {
                label
                for label, value in probabilities.items()
                if value is not None and value >= probability_threshold
            }
        true_sets.append(actual)
        predicted_sets.append(predicted)
        probability_rows.append(probabilities)

    label_set = set(labels)
    unknown_truth = sorted(set().union(*true_sets).difference(label_set)) if true_sets else []
    unknown_predictions = (
        sorted(set().union(*predicted_sets).difference(label_set)) if predicted_sets else []
    )
    if unknown_truth:
        raise ValueError(f"Truth contains labels outside the fixed ontology: {unknown_truth}")
    if unknown_predictions:
        raise ValueError(
            f"Predictions contain labels outside the fixed ontology: {unknown_predictions}"
        )

    per_class: dict[str, dict[str, Any]] = {}
    supported_f1: list[float] = []
    average_precisions: list[float | None] = []
    total_tp = total_fp = total_fn = 0
    for label in labels:
        actual = [int(label in row) for row in true_sets]
        predicted = [int(label in row) for row in predicted_sets]
        support = sum(actual)
        class_f1 = binary_f1(actual, predicted)
        if support:
            supported_f1.append(class_f1)
        probability_pairs = [
            (actual[index], probability_rows[index][label])
            for index in range(len(actual))
            if probability_rows[index][label] is not None
        ]
        class_ap = average_precision(
            [pair[0] for pair in probability_pairs],
            [float(pair[1]) for pair in probability_pairs],
        ) if probability_pairs else None
        average_precisions.append(class_ap)
        per_class[label] = {
            "support": support,
            "f1": class_f1 if support else None,
            "average_precision": class_ap,
        }
        total_tp += sum(a == 1 and p == 1 for a, p in zip(actual, predicted))
        total_fp += sum(a == 0 and p == 1 for a, p in zip(actual, predicted))
        total_fn += sum(a == 1 and p == 0 for a, p in zip(actual, predicted))

    micro_denominator = 2 * total_tp + total_fp + total_fn
    row_has_prediction = [bool(row) for row in predicted_sets]
    exact = [actual == predicted for actual, predicted in zip(true_sets, predicted_sets)]
    return {
        "stage": 3,
        "task": "predict_mechanism_for_lethal_mutations",
        "primary_metric": "supported_class_macro_f1",
        "fixed_denominator": len(truth),
        "predicted_count": sum(row_has_prediction),
        "coverage": sum(row_has_prediction) / len(truth) if truth else 0.0,
        "supported_class_macro_f1": sum(supported_f1) / len(supported_f1)
        if supported_f1
        else None,
        "micro_f1": 2 * total_tp / micro_denominator if micro_denominator else 0.0,
        "exact_match_accuracy": sum(exact) / len(exact) if exact else None,
        "macro_average_precision": mean_defined(average_precisions),
        "per_class": per_class,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--labels", nargs="+", default=DEFAULT_LABELS)
    parser.add_argument("--probability-threshold", type=float, default=0.5)
    args = parser.parse_args()
    if not 0 <= args.probability_threshold <= 1:
        raise ValueError("Probability threshold must be between 0 and 1")
    write_report(
        score(args.truth, args.predictions, args.labels, args.probability_threshold),
        args.output,
    )


if __name__ == "__main__":
    main()
