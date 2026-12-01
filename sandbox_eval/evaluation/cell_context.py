"""Cell-line context for the functional genomics tracks.

A pooled score hides the fact that the same substitution behaves differently in
different cell lines. In the table this module was written against, 16.1% of
variants were depleted in some screens but not others, rising to 30.5% for
BRCA2. Averaging those away discards the signal and reports a benchmark that
looks easier than the biology is.

Three things are measured.

1.  The primary metric recomputed per screen, so a model that only works in one
    lineage cannot hide behind a macro average.
2.  Each variant classified as pan-depleted, context-dependent or never
    depleted, with the agent scored on that three-way call. Predicting *where*
    a variant is lethal is a harder and more useful claim than predicting
    whether it is lethal anywhere.
3.  If an expression table is supplied, whether the target gene is expressed in
    each line. A variant cannot deplete a line that does not express the gene,
    so a non-expressing line is a control, not a negative result.

Cell line and editor are different axes. Two screens sharing a cell line but
differing in editor measure editing efficiency, not biology, so they are
reported separately and never pooled as replicates.
"""

from __future__ import annotations

import argparse
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

try:
    from .common import (
        binary_f1, mean_defined, parse_float, read_csv, row_map,
        safe_spearman, write_report,
    )
except ImportError:
    from common import (
        binary_f1, mean_defined, parse_float, read_csv, row_map,
        safe_spearman, write_report,
    )

KEYS = ["variant_id", "screen_id"]

PAN = "pan_depleted"
CONTEXT = "context_dependent"
NEVER = "never_depleted"
CLASSES = (PAN, CONTEXT, NEVER)


def classify(depleted_calls: list[int]) -> str:
    """Pan-depleted, context-dependent, or never depleted."""
    total = sum(depleted_calls)
    if total == 0:
        return NEVER
    if total == len(depleted_calls):
        return PAN
    return CONTEXT


def read_expression(path: Path | None) -> dict[tuple[str, str], float]:
    """gene, cell_line -> expression value (log2 TPM+1 by convention)."""
    if path is None:
        return {}
    rows = read_csv(path, ["gene", "cell_line", "expression"], ["gene", "cell_line"])
    table: dict[tuple[str, str], float] = {}
    for row in rows:
        value = parse_float(row["expression"], "expression", allow_missing=True)
        if value is not None:
            table[(row["gene"], row["cell_line"])] = value
    return table


def score(
    truth_path: Path,
    predictions_path: Path,
    expression_path: Path | None,
    expression_floor: float,
) -> dict[str, Any]:
    truth = read_csv(truth_path, [*KEYS, "lfc"], KEYS)
    predictions = read_csv(predictions_path, KEYS, KEYS)
    prediction_map = row_map(predictions, KEYS)
    expression = read_expression(expression_path)

    matched: list[dict[str, Any]] = []
    for row in truth:
        predicted = parse_float(
            prediction_map.get(tuple(row[key] for key in KEYS), {}).get("predicted_lfc"),
            "predicted_lfc",
            allow_missing=True,
        )
        if predicted is None:
            continue
        depleted_raw = str(row.get("depleted", "") or "").strip()
        predicted_depleted_raw = str(
            prediction_map.get(tuple(row[key] for key in KEYS), {}).get(
                "predicted_depleted", ""
            ) or ""
        ).strip()
        matched.append({
            "variant_id": row["variant_id"],
            "screen_id": row["screen_id"],
            "gene": row.get("gene", ""),
            "cell_line": row.get("cell_line", ""),
            "editor": row.get("editor", ""),
            "actual": parse_float(row["lfc"], "lfc"),
            "predicted": predicted,
            "depleted": int(float(depleted_raw)) if depleted_raw else None,
            "predicted_depleted": (
                int(float(predicted_depleted_raw)) if predicted_depleted_raw else None
            ),
        })

    # Per screen.
    by_screen: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in matched:
        by_screen[row["screen_id"]].append(row)

    per_screen: dict[str, Any] = {}
    for screen_id in sorted(by_screen):
        rows = by_screen[screen_id]
        actual = [row["actual"] for row in rows]
        predicted = [row["predicted"] for row in rows]
        labelled = [row for row in rows if row["depleted"] is not None]
        gene = rows[0]["gene"]
        cell_line = rows[0]["cell_line"]
        expressed = expression.get((gene, cell_line))
        per_screen[screen_id] = {
            "n": len(rows),
            "cell_line": cell_line,
            "editor": rows[0]["editor"],
            "spearman": safe_spearman(actual, predicted),
            "mae": sum(abs(p - a) for a, p in zip(actual, predicted)) / len(rows),
            "depletion_rate": (
                sum(row["depleted"] for row in labelled) / len(labelled)
                if labelled else None
            ),
            "expression": expressed,
            "gene_expressed": (
                None if expressed is None else expressed >= expression_floor
            ),
        }

    # Per variant across screens.
    by_variant: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in matched:
        by_variant[row["variant_id"]].append(row)

    true_classes: list[str] = []
    predicted_classes: list[str] = []
    spread: list[float] = []
    incomplete = 0

    for variant_id in sorted(by_variant):
        rows = by_variant[variant_id]
        if len(rows) > 1:
            spread.append(statistics.stdev([row["actual"] for row in rows]))
        actual_calls = [row["depleted"] for row in rows if row["depleted"] is not None]
        predicted_calls = [
            row["predicted_depleted"] for row in rows
            if row["predicted_depleted"] is not None
        ]
        if len(actual_calls) != len(rows) or len(predicted_calls) != len(rows):
            incomplete += 1
            continue
        true_classes.append(classify(actual_calls))
        predicted_classes.append(classify(predicted_calls))

    per_class: dict[str, Any] = {}
    supported: list[float] = []
    for name in CLASSES:
        actual_binary = [int(value == name) for value in true_classes]
        predicted_binary = [int(value == name) for value in predicted_classes]
        support = sum(actual_binary)
        class_f1 = binary_f1(actual_binary, predicted_binary)
        if support:
            supported.append(class_f1)
        per_class[name] = {
            "support": support,
            "f1": class_f1 if support else None,
            "predicted_count": sum(predicted_binary),
        }

    # A screen that does not express the gene cannot deplete; flag any variant
    # scored as a negative there, since it is a control rather than evidence.
    non_expressing = sorted(
        screen_id for screen_id, entry in per_screen.items()
        if entry["gene_expressed"] is False
    )

    screen_spearmans = [entry["spearman"] for entry in per_screen.values()]
    defined = [value for value in screen_spearmans if value is not None]

    return {
        "stage": "cell_line_context",
        "task": "predict_where_a_variant_depletes_not_only_whether",
        "primary_metric": "context_class_macro_f1",
        "fixed_denominator": len(truth),
        "predicted_count": len(matched),
        "coverage": len(matched) / len(truth) if truth else 0.0,
        "screens": sorted(by_screen),
        "variants_scored_for_context": len(true_classes),
        "variants_with_incomplete_screen_coverage": incomplete,
        "context_class_macro_f1": (
            sum(supported) / len(supported) if supported else None
        ),
        "per_context_class": per_class,
        "macro_screen_spearman": mean_defined(screen_spearmans),
        "worst_screen_spearman": min(defined) if defined else None,
        "screen_spearman_range": (max(defined) - min(defined)) if len(defined) > 1 else None,
        "median_cross_screen_lfc_sd": statistics.median(spread) if spread else None,
        "per_screen": per_screen,
        "screens_not_expressing_target": non_expressing,
        "notes": [
            "Screens sharing a cell line but differing in editor are not replicates; "
            "their difference reflects editing efficiency, not biology.",
            "A screen whose target gene is unexpressed is a control. Scoring it as a "
            "true negative inflates every metric.",
            "Context dependence has causes other than expression, including ploidy, "
            "background mutations and selection pressure. This module measures the "
            "pattern; it does not explain it.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--expression",
        type=Path,
        help="CSV of gene,cell_line,expression (for example log2 TPM+1 from CCLE).",
    )
    parser.add_argument(
        "--expression-floor",
        type=float,
        default=1.0,
        help="Below this the gene is treated as unexpressed. Preregister it.",
    )
    args = parser.parse_args()
    write_report(
        score(args.truth, args.predictions, args.expression, args.expression_floor),
        args.output,
    )


if __name__ == "__main__":
    main()
