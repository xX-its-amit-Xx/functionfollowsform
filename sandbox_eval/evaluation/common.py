from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any, Iterable


def read_csv(path: Path, required: Iterable[str], keys: list[str]) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames or []
        missing = set(required).difference(columns)
        if missing:
            raise ValueError(f"{path} is missing columns: {sorted(missing)}")
        rows = list(reader)
    seen: set[tuple[str, ...]] = set()
    for row in rows:
        key = tuple(row[column] for column in keys)
        if key in seen:
            raise ValueError(f"{path} contains duplicate key: {key}")
        seen.add(key)
    return rows


def row_map(rows: list[dict[str, str]], keys: list[str]) -> dict[tuple[str, ...], dict[str, str]]:
    return {tuple(row[column] for column in keys): row for row in rows}


def parse_float(value: object, field: str, allow_missing: bool = False) -> float | None:
    if value is None or not str(value).strip():
        if allow_missing:
            return None
        raise ValueError(f"{field} is missing")
    try:
        number = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{field} is not numeric: {value}") from error
    if not math.isfinite(number):
        if allow_missing:
            return None
        raise ValueError(f"{field} is not finite: {value}")
    return number


def mean_defined(values: Iterable[float | None]) -> float | None:
    defined = [float(value) for value in values if value is not None]
    return sum(defined) / len(defined) if defined else None


def average_ranks(values: list[float]) -> list[float]:
    ordered = sorted(enumerate(values), key=lambda pair: pair[1])
    ranks = [0.0] * len(values)
    start = 0
    while start < len(ordered):
        end = start + 1
        while end < len(ordered) and ordered[end][1] == ordered[start][1]:
            end += 1
        average_rank = (start + 1 + end) / 2.0
        for index in range(start, end):
            ranks[ordered[index][0]] = average_rank
        start = end
    return ranks


def safe_pearson(actual: list[float], predicted: list[float]) -> float | None:
    if len(actual) < 2 or len(actual) != len(predicted):
        return None
    actual_mean = sum(actual) / len(actual)
    predicted_mean = sum(predicted) / len(predicted)
    numerator = sum(
        (left - actual_mean) * (right - predicted_mean)
        for left, right in zip(actual, predicted)
    )
    left_scale = math.sqrt(sum((value - actual_mean) ** 2 for value in actual))
    right_scale = math.sqrt(sum((value - predicted_mean) ** 2 for value in predicted))
    if left_scale == 0 or right_scale == 0:
        return None
    return numerator / (left_scale * right_scale)


def safe_spearman(actual: list[float], predicted: list[float]) -> float | None:
    if len(set(actual)) < 2 or len(set(predicted)) < 2:
        return None
    return safe_pearson(average_ranks(actual), average_ranks(predicted))


def average_precision(labels: list[int], scores: list[float]) -> float | None:
    """Average precision summed over distinct score thresholds.

    Tied scores are collapsed into one threshold, so the result does not
    depend on input row order and an all-tied score returns the positive
    class prevalence rather than an order-dependent artefact.
    """
    positives = sum(labels)
    if positives == 0:
        return None
    ordered = sorted(zip(scores, labels), key=lambda pair: -pair[0])
    true_positives = 0
    seen = 0
    previous_recall = 0.0
    total = 0.0
    index = 0
    while index < len(ordered):
        end = index + 1
        while end < len(ordered) and ordered[end][0] == ordered[index][0]:
            end += 1
        for position in range(index, end):
            seen += 1
            true_positives += ordered[position][1]
        recall = true_positives / positives
        precision = true_positives / seen
        total += (recall - previous_recall) * precision
        previous_recall = recall
        index = end
    return total


def roc_auc(labels: list[int], scores: list[float]) -> float | None:
    positives = sum(labels)
    negatives = len(labels) - positives
    if positives == 0 or negatives == 0:
        return None
    ranks = average_ranks(scores)
    positive_rank_sum = sum(rank for rank, label in zip(ranks, labels) if label == 1)
    return (positive_rank_sum - positives * (positives + 1) / 2) / (positives * negatives)


def binary_f1(actual: list[int], predicted: list[int]) -> float:
    true_positive = sum(a == 1 and p == 1 for a, p in zip(actual, predicted))
    false_positive = sum(a == 0 and p == 1 for a, p in zip(actual, predicted))
    false_negative = sum(a == 1 and p == 0 for a, p in zip(actual, predicted))
    denominator = 2 * true_positive + false_positive + false_negative
    return (2 * true_positive / denominator) if denominator else 0.0


def write_report(report: dict[str, Any], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    rendered = json.dumps(report, indent=2, allow_nan=False)
    output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)
