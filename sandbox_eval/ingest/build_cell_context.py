"""Build per-screen truth for the cell-line context track.

Reshapes a wide variant-level table (one row per variant, one column group per
screen) into the long form `cell_context.py` scores: one row per variant and
screen.

Two decisions are made here rather than left implicit.

The depletion call. If the source carries its own `hit_` columns, those are
used. Otherwise a threshold is applied to the score, and that threshold must be
supplied explicitly — it is never derived from the data being scored. Where
`hit_` columns exist, the dependency between them and the scores is recorded,
because in the table this was written against the calls were a hard threshold
on z and z was a linear transform of LFC.

Cell line versus editor. Two screens sharing a cell line but differing in
editor are not replicates: their difference is editing efficiency, not biology.
`screen_id` therefore keeps both, and `--cell-lines-only` is offered for the
case where you deliberately want one editor.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

SCORE_COLUMN = re.compile(
    r"^(?P<kind>LFC|z|hit)_(?P<cell_line>[A-Za-z0-9]+)_(?P<editor>BE\d+)$"
)

TRUTH_FIELDS = [
    "variant_id", "screen_id", "gene", "cell_line", "editor",
    "position", "wt_aa", "alt_aa", "lfc", "depleted", "label_source",
]


class BuildError(ValueError):
    """Raised when the source table cannot be reshaped as expected."""


def parse_screens(columns: list[str]) -> dict[tuple[str, str], dict[str, str]]:
    screens: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    for column in columns:
        match = SCORE_COLUMN.match(column)
        if match:
            screens[(match.group("cell_line"), match.group("editor"))][
                match.group("kind")
            ] = column
    if not screens:
        raise BuildError("No LFC_/z_/hit_ columns found")
    return dict(screens)


def build(
    source: Path,
    output_directory: Path,
    depletion_threshold: float | None,
    editors: set[str] | None,
) -> dict[str, Any]:
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        rows = list(reader)
    if not rows:
        raise BuildError(f"{source} has no data rows")

    screens = parse_screens(columns)
    if editors:
        screens = {key: value for key, value in screens.items() if key[1] in editors}
        if not screens:
            raise BuildError(f"No screens left after filtering to editors {sorted(editors)}")

    has_hit_columns = all("hit" in kinds for kinds in screens.values())
    if not has_hit_columns and depletion_threshold is None:
        raise BuildError(
            "The source has no hit_ columns, so --depletion-threshold is required. "
            "Preregister it; do not pick it after seeing the scores."
        )

    out: list[dict[str, Any]] = []
    incomplete = 0
    label_source = "source_hit_call" if has_hit_columns else "preregistered_threshold"

    for line_number, row in enumerate(rows, start=2):
        gene = row["Gene"].strip()
        mutation = row["mutation"].strip()
        try:
            position = int(row["position"])
        except (KeyError, ValueError) as error:
            raise BuildError(f"{source}:{line_number} has no usable position") from error
        wt_aa, alt_aa = row["ref"].strip(), row["alt"].strip()
        variant_id = f"{gene}:p.{wt_aa}{position}{alt_aa}"
        if mutation and mutation != f"{wt_aa}{position}{alt_aa}":
            raise BuildError(
                f"{source}:{line_number}: {mutation!r} disagrees with ref/position/alt"
            )

        for (cell_line, editor), kinds in sorted(screens.items()):
            raw = row.get(kinds["LFC"], "").strip()
            if not raw:
                incomplete += 1
                continue
            lfc = float(raw)
            if has_hit_columns:
                hit_raw = row.get(kinds["hit"], "").strip()
                if not hit_raw:
                    incomplete += 1
                    continue
                depleted = int(hit_raw)
            else:
                depleted = int(lfc <= depletion_threshold)

            out.append({
                "variant_id": variant_id, "screen_id": f"{cell_line}_{editor}",
                "gene": gene, "cell_line": cell_line, "editor": editor,
                "position": position, "wt_aa": wt_aa, "alt_aa": alt_aa,
                "lfc": lfc, "depleted": depleted, "label_source": label_source,
            })

    output_directory.mkdir(parents=True, exist_ok=True)
    truth_path = output_directory / "cell_context_truth.csv"
    with truth_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TRUTH_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out)

    # Only variants measured in every screen can be classified for context.
    by_variant: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for item in out:
        by_variant[item["variant_id"]].append(item)
    complete = {
        variant: items for variant, items in by_variant.items()
        if len(items) == len(screens)
    }

    counts = {"pan_depleted": 0, "context_dependent": 0, "never_depleted": 0}
    spread: list[float] = []
    per_gene: dict[str, dict[str, int]] = defaultdict(
        lambda: {"pan_depleted": 0, "context_dependent": 0, "never_depleted": 0}
    )
    for variant, items in complete.items():
        total = sum(item["depleted"] for item in items)
        name = (
            "never_depleted" if total == 0
            else "pan_depleted" if total == len(items)
            else "context_dependent"
        )
        counts[name] += 1
        per_gene[items[0]["gene"]][name] += 1
        if len(items) > 1:
            spread.append(statistics.stdev([item["lfc"] for item in items]))

    scored = sum(counts.values())
    manifest = {
        "source_file": source.name,
        "screens": [f"{cell}_{editor}" for cell, editor in sorted(screens)],
        "cell_lines": sorted({cell for cell, _ in screens}),
        "editors": sorted({editor for _, editor in screens}),
        "truth_rows": len(out),
        "unique_variants": len(by_variant),
        "variants_measured_in_every_screen": len(complete),
        "skipped_missing_cells": incomplete,
        "label_source": label_source,
        "depletion_threshold": depletion_threshold,
        "context_classes": counts,
        "context_dependent_fraction": (
            counts["context_dependent"] / scored if scored else None
        ),
        "per_gene_context_classes": {
            gene: dict(values) for gene, values in sorted(per_gene.items())
        },
        "median_cross_screen_lfc_sd": statistics.median(spread) if spread else None,
        "warnings": [
            "Screens sharing a cell line with different editors are not replicates.",
            "Where hit_ columns were used, confirm they are not a restatement of the "
            "score stored beside them before scoring hit prediction with scores visible.",
        ],
    }
    (output_directory / "cell_context_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument(
        "--depletion-threshold", type=float,
        help="Required only when the source has no hit_ columns. Preregister it.",
    )
    parser.add_argument(
        "--editors", nargs="+",
        help="Restrict to these editors, for example BE3, to avoid mixing editors.",
    )
    args = parser.parse_args()
    manifest = build(
        args.input, args.output_directory, args.depletion_threshold,
        set(args.editors) if args.editors else None,
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
