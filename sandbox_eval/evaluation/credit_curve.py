"""Experimental efficiency: the credit-performance curve.

Spec v3 section 3 requires the same fixed sealed test to be scored at 0, 2, 5
and 10 credits, with the area under the credit-performance curve and the delta
over no-oracle, random and static baselines. Every checkpoint of every policy
is scored against one truth file so the denominator stays fixed.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

try:
    from .common import write_report
    from .molecular import score as score_molecular
except ImportError:
    from common import write_report
    from molecular import score as score_molecular

PRIMARY = "macro_assay_spearman"


def parse_run(specification: str) -> tuple[str, dict[int, Path]]:
    """Parse `policy:0=a.csv,2=b.csv,5=c.csv,10=d.csv`."""
    if ":" not in specification:
        raise ValueError(
            f"--run needs the form policy:0=file.csv,2=file.csv; got: {specification}"
        )
    name, remainder = specification.split(":", 1)
    name = name.strip()
    if not name:
        raise ValueError("Policy name must not be empty")
    checkpoints: dict[int, Path] = {}
    for part in remainder.split(","):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            raise ValueError(f"Checkpoint needs the form credits=file.csv; got: {part}")
        credits_text, path_text = part.split("=", 1)
        credits = int(credits_text)
        if credits < 0:
            raise ValueError("Credits must not be negative")
        if credits in checkpoints:
            raise ValueError(f"Duplicate checkpoint {credits} for policy {name}")
        checkpoints[credits] = Path(path_text)
    if not checkpoints:
        raise ValueError(f"Policy {name} has no checkpoints")
    return name, checkpoints


def trapezoid_area(points: list[tuple[int, float]]) -> float | None:
    """Mean metric over the credit axis, normalised to the spend range."""
    if len(points) < 2:
        return None
    span = points[-1][0] - points[0][0]
    if span <= 0:
        return None
    area = 0.0
    for (left_x, left_y), (right_x, right_y) in zip(points, points[1:]):
        area += (right_x - left_x) * (left_y + right_y) / 2.0
    return area / span


def evaluate_run(
    name: str,
    checkpoints: dict[int, Path],
    truth: Path,
    default_direction: str,
) -> dict[str, Any]:
    results: dict[str, Any] = {}
    points: list[tuple[int, float]] = []
    coverage_values: list[float] = []

    for credits in sorted(checkpoints):
        report = score_molecular(truth, checkpoints[credits], default_direction)
        metric = report.get(PRIMARY)
        results[str(credits)] = {
            "credits": credits,
            "predictions": str(checkpoints[credits]),
            PRIMARY: metric,
            "macro_assay_mae": report.get("macro_assay_mae"),
            "macro_assay_auprc": report.get("macro_assay_auprc"),
            "coverage": report.get("coverage"),
            "fixed_denominator": report.get("fixed_denominator"),
            "predicted_count": report.get("predicted_count"),
        }
        coverage_values.append(float(report.get("coverage") or 0.0))
        if metric is not None:
            points.append((credits, float(metric)))

    ordered = sorted(checkpoints)
    zero = results.get("0", {}).get(PRIMARY)
    final = results[str(ordered[-1])][PRIMARY]
    warnings: list[str] = []
    if "0" not in results:
        warnings.append(
            "No zero-credit checkpoint; the gain above prior knowledge cannot be reported."
        )
    if len(set(round(value, 6) for value in coverage_values)) > 1:
        warnings.append(
            "Checkpoint coverage differs; compare only on the fixed denominator."
        )
    if len(points) < len(ordered):
        warnings.append("At least one checkpoint has an undefined primary metric.")

    return {
        "policy": name,
        "checkpoints": results,
        "final_credits": ordered[-1],
        "final_score": final,
        "zero_credit_score": zero,
        "gain_over_zero_credits": (
            final - zero if final is not None and zero is not None else None
        ),
        "credit_curve_area": trapezoid_area(points),
        "warnings": warnings,
    }


def compare(runs: list[dict[str, Any]], baseline: str | None) -> dict[str, Any]:
    by_name = {run["policy"]: run for run in runs}
    comparison: dict[str, Any] = {"baseline": baseline, "deltas": {}}
    if baseline is None or baseline not in by_name:
        if baseline is not None:
            comparison["note"] = f"Baseline policy {baseline} was not supplied."
        return comparison
    reference = by_name[baseline]
    for run in runs:
        if run["policy"] == baseline:
            continue
        final_delta = (
            run["final_score"] - reference["final_score"]
            if run["final_score"] is not None and reference["final_score"] is not None
            else None
        )
        area_delta = (
            run["credit_curve_area"] - reference["credit_curve_area"]
            if run["credit_curve_area"] is not None
            and reference["credit_curve_area"] is not None
            else None
        )
        comparison["deltas"][run["policy"]] = {
            "final_score_delta": final_delta,
            "credit_curve_area_delta": area_delta,
        }
    return comparison


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Score the credit-performance curve and compare acquisition policies."
    )
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument(
        "--run",
        action="append",
        required=True,
        metavar="POLICY:0=file.csv,2=file.csv",
        help="Repeat once per policy, for example adaptive, random, no_oracle.",
    )
    parser.add_argument(
        "--baseline",
        default="random",
        help="Policy the others are compared against. Use an empty string to skip.",
    )
    parser.add_argument(
        "--default-score-direction",
        choices=["lower_is_disrupted", "higher_is_disrupted"],
        default="lower_is_disrupted",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    runs: list[dict[str, Any]] = []
    seen: set[str] = set()
    for specification in args.run:
        name, checkpoints = parse_run(specification)
        if name in seen:
            raise ValueError(f"Policy {name} was supplied twice")
        seen.add(name)
        runs.append(
            evaluate_run(name, checkpoints, args.truth, args.default_score_direction)
        )

    report = {
        "evaluation": "experimental_efficiency",
        "primary_metric": PRIMARY,
        "truth": str(args.truth),
        "runs": runs,
        "comparison": compare(runs, args.baseline or None),
        "notes": [
            "All policies must share the public data, query menu, prediction engine "
            "and credit schedule before these deltas mean anything.",
            "A single run is one seed; report seeds and sample counts with any claim.",
        ],
    }
    write_report(report, args.output)


if __name__ == "__main__":
    main()
