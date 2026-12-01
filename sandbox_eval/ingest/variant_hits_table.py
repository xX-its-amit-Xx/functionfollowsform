"""Ingest a wide variant-level base editor summary table.

Expected columns:

    Gene  mutation  ref  position  alt  mutation_type
    LFC_<CELLLINE>_<EDITOR> ...   z_<CELLLINE>_<EDITOR> ...
    hit_<CELLLINE>_<EDITOR> ...   n_hits  n_screens

Unlike the per-screen guide tables, each row here is already one amino acid
substitution, so no attribution step is needed.

One property of this format governs how it may be used. The hit calls are a
deterministic threshold on the z scores, and the z scores are a linear
transform of the LFC values in the same row. In the table this module was
written against, every hit had z <= -2.005 and every non-hit z >= -1.999, and
LFC correlated with z at r = 1.0000.

So a model that can read LFC or z can reproduce the hit label exactly, with no
biology. Any evaluation that scores hit prediction while exposing LFC or z is
circular and will report a perfect score that means nothing. This module
therefore writes the label and the scores into separate files and records the
dependency in the manifest, and `assert_label_independence` fails loudly if
they are ever recombined into one agent-visible table.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

SCORE_COLUMN = re.compile(r"^(?P<kind>LFC|z|hit)_(?P<cell_line>[A-Za-z0-9]+)_(?P<editor>BE\d+)$")

REQUIRED = {"Gene", "mutation", "ref", "position", "alt", "mutation_type"}

#: Columns that let a model reconstruct the hit label without any biology.
LABEL_DETERMINING = ("lfc", "z", "score", "sgrna_score")


class IngestError(ValueError):
    """Raised when the table does not match the expected format."""


def checksum(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_screen_columns(columns: list[str]) -> dict[tuple[str, str], dict[str, str]]:
    """Map (cell_line, editor) -> {kind: column name}."""
    screens: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    for column in columns:
        match = SCORE_COLUMN.match(column)
        if match:
            key = (match.group("cell_line"), match.group("editor"))
            screens[key][match.group("kind")] = column
    if not screens:
        raise IngestError("No LFC_/z_/hit_ columns found; is this the right table?")
    incomplete = [key for key, kinds in screens.items() if "LFC" not in kinds]
    if incomplete:
        raise IngestError(f"Screens without an LFC column: {sorted(incomplete)}")
    return dict(screens)


def ingest(path: Path, output_directory: Path, assay_id: str) -> dict[str, Any]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        missing = REQUIRED.difference(columns)
        if missing:
            raise IngestError(f"{path} is missing columns: {sorted(missing)}")
        rows = list(reader)

    if not rows:
        raise IngestError(f"{path} has no data rows")

    screens = parse_screen_columns(columns)

    observations: list[dict[str, Any]] = []
    labels: list[dict[str, Any]] = []
    seen: set[tuple[str, str]] = set()
    skipped_incomplete = 0
    consequences: dict[str, int] = defaultdict(int)
    hit_threshold_check: list[tuple[float, int]] = []

    for line_number, row in enumerate(rows, start=2):
        gene = row["Gene"].strip()
        mutation = row["mutation"].strip()
        key = (gene, mutation)
        if key in seen:
            raise IngestError(f"{path}:{line_number} repeats {gene} {mutation}")
        seen.add(key)

        consequence = row["mutation_type"].strip()
        consequences[consequence] += 1

        try:
            position = int(row["position"])
        except ValueError as error:
            raise IngestError(f"{path}:{line_number} has a non-integer position") from error

        wt_aa, alt_aa = row["ref"].strip(), row["alt"].strip()
        expected = f"{wt_aa}{position}{alt_aa}"
        if mutation != expected:
            raise IngestError(
                f"{path}:{line_number}: mutation {mutation!r} disagrees with "
                f"ref/position/alt ({expected})"
            )

        variant_id = f"{gene}:p.{wt_aa}{position}{alt_aa}"

        for (cell_line, editor), kinds in sorted(screens.items()):
            raw = row.get(kinds["LFC"], "").strip()
            if not raw:
                skipped_incomplete += 1
                continue
            try:
                lfc = float(raw)
            except ValueError as error:
                raise IngestError(
                    f"{path}:{line_number} has a non-numeric {kinds['LFC']}"
                ) from error

            z_value = row.get(kinds.get("z", ""), "").strip()
            hit_value = row.get(kinds.get("hit", ""), "").strip()

            observations.append({
                "variant_id": variant_id, "gene": gene, "protein_id": gene,
                "hgvs_p": f"p.{wt_aa}{position}{alt_aa}", "wt_aa": wt_aa,
                "position": position, "alt_aa": alt_aa,
                "editor": editor, "cell_line": cell_line, "arm": "pooled",
                "lfc": lfc, "z_score": z_value,
                "guide_count": 1, "guide_score_range": 0.0,
                "evidence_level": "variant_level_summary",
                "source_row_ids": str(line_number), "source_id": f"hits_table:{path.name}",
            })

            if hit_value:
                try:
                    hit = int(hit_value)
                except ValueError as error:
                    raise IngestError(
                        f"{path}:{line_number} has a non-integer {kinds['hit']}"
                    ) from error
                if hit not in (0, 1):
                    raise IngestError(f"{path}:{line_number}: hit must be 0 or 1")
                labels.append({
                    "variant_id": variant_id, "gene": gene, "assay_id": assay_id,
                    "editor": editor, "cell_line": cell_line,
                    "depleted": hit, "label_source": "source_hit_call",
                })
                if z_value:
                    hit_threshold_check.append((float(z_value), hit))

    # Establish, from the data rather than from assumption, whether the hit
    # call is separable by a single z threshold.
    threshold_note = "no z column; dependency not testable"
    if hit_threshold_check:
        hit_z = [z for z, h in hit_threshold_check if h == 1]
        non_z = [z for z, h in hit_threshold_check if h == 0]
        if hit_z and non_z:
            separable = max(hit_z) < min(non_z)
            threshold_note = (
                f"hit is separable by a single z threshold between "
                f"{max(hit_z):.3f} and {min(non_z):.3f}"
                if separable
                else "hit is not a clean threshold on z"
            )

    output_directory.mkdir(parents=True, exist_ok=True)

    observation_fields = [
        "variant_id", "gene", "protein_id", "hgvs_p", "wt_aa", "position", "alt_aa",
        "editor", "cell_line", "arm", "lfc", "z_score", "guide_count",
        "guide_score_range", "evidence_level", "source_row_ids", "source_id",
    ]
    label_fields = [
        "variant_id", "gene", "assay_id", "editor", "cell_line", "depleted", "label_source",
    ]

    for rows_out, name, fields in (
        (observations, "variants.csv", observation_fields),
        (labels, "labels.csv", label_fields),
    ):
        with (output_directory / name).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows_out)

    manifest = {
        "dataset": "variant_level_hits_table",
        "source_file": path.name,
        "sha256": checksum(path),
        "assay_id": assay_id,
        "input_rows": len(rows),
        "screens": [f"{cell}_{editor}" for cell, editor in sorted(screens)],
        "observation_rows": len(observations),
        "label_rows": len(labels),
        "unique_variants": len({row["variant_id"] for row in observations}),
        "genes": len({row["gene"] for row in observations}),
        "variants_per_gene": dict(sorted(
            ((gene, len({row["variant_id"] for row in observations if row["gene"] == gene}))
             for gene in {row["gene"] for row in observations}),
            key=lambda item: -item[1],
        )),
        "consequences": dict(sorted(consequences.items())),
        "skipped_missing_lfc_cells": skipped_incomplete,
        "label_dependency": {
            "finding": threshold_note,
            "consequence": (
                "The hit label is derived from the same scores stored in "
                "variants.csv. Scoring hit prediction while exposing lfc or "
                "z_score is circular. Keep labels.csv and variants.csv apart in "
                "anything the agent can read."
            ),
        },
        "limitations": [
            "This table carries cell fitness only. It has no molecular readout, "
            "so it cannot support the primary WHY reconstruction metric.",
            "All rows are missense, so there are no nonsense or silent controls "
            "here to calibrate a threshold against.",
        ],
    }
    (output_directory / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def assert_label_independence(table_path: Path) -> list[str]:
    """Fail if one agent-visible table carries both the label and its determinants."""
    with table_path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        return []
    columns = {column.lower() for column in rows[0]}
    label_columns = columns & {"depleted", "hit", "lethal", "lof_label"}
    determinant_columns = columns & set(LABEL_DETERMINING)
    if label_columns and determinant_columns:
        return [
            f"{table_path.name} exposes label {sorted(label_columns)} alongside "
            f"{sorted(determinant_columns)}, which determines it. Any model reading "
            "this table can score perfectly without biology."
        ]
    return []


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument("--assay-id", default="cell_fitness_lfc")
    args = parser.parse_args()
    manifest = ingest(args.input, args.output_directory, args.assay_id)
    print(json.dumps(manifest, indent=2))

    problems = assert_label_independence(args.output_directory / "variants.csv")
    problems += assert_label_independence(args.output_directory / "labels.csv")
    if problems:
        raise SystemExit("\n".join(problems))


if __name__ == "__main__":
    main()
