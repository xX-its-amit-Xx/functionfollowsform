"""Ingest Hanna et al. 2021 base editor screen tables into canonical records.

Source format, one file per gene / editor / cell line:

    ID  Gene  Mutation_list  Mutation_type  sgRNA_score

Three properties of this source drive everything below.

1.  A row is one sgRNA, not one variant. A single guide can introduce several
    amino acid changes in its editing window, so its score cannot be attributed
    to one substitution unless exactly one non-synonymous change is predicted.
    Spec v3 section 6 forbids silently treating guide-level depletion as
    variant fitness, so attributable and non-attributable guides are kept apart
    and labelled.

2.  ID is a row index within one file, not a stable guide identity. The same ID
    carries different Mutation_list values across editors, so rows may only be
    joined across cell lines that share an editor, and never across editors.

3.  The 671 no-edit control rows are repeated verbatim in the BRCA1 and BRCA2
    files of the same editor and cell line. Pooling genes without
    de-duplication double counts every control.

The predicted consequence comes from the source annotation. It is a prediction
of the edit, not a sequenced genotype, and the paper it comes from validated
only a small, non-random subset of guides.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

SUBSTITUTION = re.compile(r"^([A-Z*])(\d+)([A-Z*])$")

#: Source annotation classes treated as established loss of function. Hanna
#: et al. use exactly this split to benchmark base editor performance.
LOF_CLASSES = {"Nonsense", "Splice Site"}
#: Source annotation classes treated as expected-neutral controls.
NEUTRAL_CLASSES = {"Silent", "No Mutation"}
#: Classes whose effect the screen does not resolve, so they carry no label.
UNLABELLED_CLASSES = {"Missense", "Intron"}

FILENAME = re.compile(
    r"^(?P<gene>[A-Za-z0-9]+)_(?P<editor>be\d+)_(?P<library>[a-z0-9]+)_"
    r"(?P<cell_line>[A-Za-z0-9]+)_(?P<arm>.+)\.tsv$"
)


class IngestError(ValueError):
    """Raised when a source file cannot be read as the expected format."""


def checksum(path: Path) -> str:
    digest = hashlib.sha256()
    digest.update(path.read_bytes())
    return digest.hexdigest()


def parse_filename(path: Path) -> dict[str, str]:
    match = FILENAME.match(path.name)
    if not match:
        raise IngestError(
            f"{path.name} does not match "
            "GENE_editor_library_CELLLINE_arm.tsv; pass the metadata explicitly."
        )
    parsed = match.groupdict()
    parsed["editor"] = parsed["editor"].upper()
    return parsed


def parse_mutation_list(value: str) -> list[tuple[str, int, str]] | None:
    """Return [(wt, position, alt), ...], or None if the field is unparsable."""
    changes: list[tuple[str, int, str]] = []
    for token in value.split(";"):
        token = token.strip()
        if not token:
            continue
        match = SUBSTITUTION.match(token)
        if not match:
            return None
        changes.append((match.group(1), int(match.group(2)), match.group(3)))
    return changes


def attributable_substitution(
    changes: list[tuple[str, int, str]],
) -> tuple[str, int, str] | None:
    """The single non-synonymous missense change, if the guide makes exactly one.

    A guide that also introduces a stop codon is not attributable to a missense
    substitution, because the nonsense change dominates the phenotype. A guide
    touching the native stop codon (for example *1885*) is excluded too: a
    readthrough is not a missense substitution and the source annotates it in
    the same field.
    """
    if any(alt == "*" or wt == "*" for wt, _, alt in changes):
        return None
    non_synonymous = [change for change in changes if change[0] != change[2]]
    if len(non_synonymous) != 1:
        return None
    return non_synonymous[0]


def read_source(path: Path, metadata: dict[str, str] | None = None) -> list[dict[str, Any]]:
    meta = metadata or parse_filename(path)
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        required = {"ID", "Gene", "Mutation_list", "Mutation_type", "sgRNA_score"}
        missing = required.difference(columns)
        if missing:
            raise IngestError(f"{path} is missing columns: {sorted(missing)}")
        rows = list(reader)

    if not rows:
        raise IngestError(f"{path} has no data rows")

    source_id = f"hanna2021:{path.name}"
    records: list[dict[str, Any]] = []
    seen_ids: set[str] = set()

    for line_number, row in enumerate(rows, start=2):
        row_id = str(row["ID"]).strip()
        if row_id in seen_ids:
            raise IngestError(f"{path}:{line_number} repeats ID {row_id}")
        seen_ids.add(row_id)

        gene = str(row["Gene"]).strip()
        if gene != meta["gene"]:
            raise IngestError(
                f"{path}:{line_number} has Gene={gene}, expected {meta['gene']}"
            )

        raw_score = str(row["sgRNA_score"]).strip()
        try:
            score = float(raw_score)
        except ValueError as error:
            raise IngestError(
                f"{path}:{line_number} has a non-numeric sgRNA_score: {raw_score!r}"
            ) from error
        if score != score or score in (float("inf"), float("-inf")):
            raise IngestError(f"{path}:{line_number} has a non-finite sgRNA_score")

        consequence = str(row["Mutation_type"]).strip()
        mutation_list = str(row["Mutation_list"]).strip()
        changes = parse_mutation_list(mutation_list)
        if changes is None:
            raise IngestError(
                f"{path}:{line_number} has an unparsable Mutation_list: {mutation_list!r}"
            )

        substitution = (
            attributable_substitution(changes) if consequence == "Missense" else None
        )

        # The guide key is deliberately the predicted edit, not the row index,
        # because the index is not stable across files.
        guide_key = f"{gene}|{meta['editor']}|{mutation_list or 'no_edit'}|{row_id}"

        records.append(
            {
                "guide_key": guide_key,
                "source_row_id": row_id,
                "gene": gene,
                "editor": meta["editor"],
                "cell_line": meta["cell_line"],
                "arm": meta["arm"],
                "library": meta.get("library", ""),
                "mutation_list": mutation_list,
                "predicted_consequence": consequence,
                "edit_count": len(changes),
                "sgrna_score": score,
                "attributable": substitution is not None,
                "wt_aa": substitution[0] if substitution else "",
                "position": substitution[1] if substitution else "",
                "alt_aa": substitution[2] if substitution else "",
                "hgvs_p": (
                    f"p.{substitution[0]}{substitution[1]}{substitution[2]}"
                    if substitution
                    else ""
                ),
                "variant_id": (
                    f"{gene}:p.{substitution[0]}{substitution[1]}{substitution[2]}"
                    if substitution
                    else ""
                ),
                "source_id": source_id,
            }
        )
    return records


def label_rows(records: Iterable[dict[str, Any]]) -> None:
    """Attach a source-defined depletion label where the source supports one.

    Positives are the source's own nonsense and splice-site classes; negatives
    are its silent and no-edit classes. Missense and intronic guides are the
    prediction targets and are deliberately left unlabelled. No label is ever
    derived from the score itself.
    """
    for record in records:
        consequence = record["predicted_consequence"]
        if consequence in LOF_CLASSES:
            record["lof_label"] = 1
        elif consequence in NEUTRAL_CLASSES:
            record["lof_label"] = 0
        else:
            record["lof_label"] = ""
        record["label_source"] = (
            "source_predicted_consequence" if record["lof_label"] != "" else ""
        )


def drop_duplicate_controls(records: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], int]:
    """Remove no-edit control rows repeated across gene files of one screen.

    Controls are shared library-wide, so the same control appears in the BRCA1
    and BRCA2 file of a given editor and cell line with an identical score.
    """
    kept: list[dict[str, Any]] = []
    seen: set[tuple[str, str, str, str]] = set()
    dropped = 0
    for record in records:
        if record["predicted_consequence"] != "No Mutation":
            kept.append(record)
            continue
        key = (
            record["editor"],
            record["cell_line"],
            record["arm"],
            record["source_row_id"],
        )
        if key in seen:
            dropped += 1
            continue
        seen.add(key)
        kept.append(record)
    return kept, dropped


def aggregate_variants(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Collapse attributable guides to one row per variant and cell line.

    Several guides may encode the same substitution. Their scores are averaged
    and the contributing guide count is kept, so a variant backed by one guide
    is never mistaken for a replicated measurement.
    """
    grouped: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for record in records:
        if not record["attributable"]:
            continue
        key = (
            record["variant_id"],
            record["editor"],
            record["cell_line"],
            record["arm"],
        )
        grouped[key].append(record)

    variants: list[dict[str, Any]] = []
    for (variant_id, editor, cell_line, arm), rows in sorted(grouped.items()):
        scores = [row["sgrna_score"] for row in rows]
        first = rows[0]
        variants.append(
            {
                "variant_id": variant_id,
                "gene": first["gene"],
                "protein_id": first["gene"],
                "hgvs_p": first["hgvs_p"],
                "wt_aa": first["wt_aa"],
                "position": first["position"],
                "alt_aa": first["alt_aa"],
                "editor": editor,
                "cell_line": cell_line,
                "arm": arm,
                "lfc": statistics.mean(scores),
                "guide_count": len(rows),
                "guide_score_range": (max(scores) - min(scores)) if len(scores) > 1 else 0.0,
                "source_row_ids": ";".join(sorted(row["source_row_id"] for row in rows)),
                "source_id": first["source_id"],
                "evidence_level": "single_guide_attributed"
                if len(rows) == 1
                else "multi_guide_mean",
            }
        )
    return variants


def write_csv(rows: list[dict[str, Any]], path: Path, fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


GUIDE_FIELDS = [
    "guide_key", "source_row_id", "gene", "editor", "cell_line", "arm", "library",
    "mutation_list", "predicted_consequence", "edit_count", "sgrna_score",
    "attributable", "variant_id", "hgvs_p", "wt_aa", "position", "alt_aa",
    "lof_label", "label_source", "source_id",
]

VARIANT_FIELDS = [
    "variant_id", "gene", "protein_id", "hgvs_p", "wt_aa", "position", "alt_aa",
    "editor", "cell_line", "arm", "lfc", "guide_count", "guide_score_range",
    "evidence_level", "source_row_ids", "source_id",
]


def ingest(paths: list[Path], output_directory: Path) -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    sources: list[dict[str, Any]] = []

    for path in sorted(paths):
        metadata = parse_filename(path)
        file_records = read_source(path, metadata)
        records.extend(file_records)
        sources.append(
            {
                "file": path.name,
                "sha256": checksum(path),
                "rows": len(file_records),
                **metadata,
            }
        )

    label_rows(records)
    records, dropped_controls = drop_duplicate_controls(records)
    variants = aggregate_variants(records)

    write_csv(records, output_directory / "guides.csv", GUIDE_FIELDS)
    write_csv(variants, output_directory / "variants.csv", VARIANT_FIELDS)

    consequence_counts: dict[str, int] = defaultdict(int)
    for record in records:
        consequence_counts[record["predicted_consequence"]] += 1

    missense = [r for r in records if r["predicted_consequence"] == "Missense"]
    attributable = [r for r in missense if r["attributable"]]

    manifest = {
        "dataset": "hanna2021_base_editor_screens",
        "citation": "Hanna et al., Cell 184:1064-1080, 2021. doi:10.1016/j.cell.2021.01.012",
        "sources": sources,
        "guide_rows": len(records),
        "duplicate_control_rows_dropped": dropped_controls,
        "guides_by_predicted_consequence": dict(sorted(consequence_counts.items())),
        "missense_guides": len(missense),
        "attributable_missense_guides": len(attributable),
        "non_attributable_missense_guides": len(missense) - len(attributable),
        "variant_rows": len(variants),
        "unique_variants": len({row["variant_id"] for row in variants}),
        "unique_residues": len({row["position"] for row in variants}),
        "cell_lines": sorted({row["cell_line"] for row in records}),
        "editors": sorted({row["editor"] for row in records}),
        "labelling": {
            "positive_classes": sorted(LOF_CLASSES),
            "negative_classes": sorted(NEUTRAL_CLASSES),
            "unlabelled_classes": sorted(UNLABELLED_CLASSES),
            "note": "Labels come from the source predicted consequence, never from the score.",
        },
        "limitations": [
            "Rows are sgRNAs. Only guides with exactly one predicted non-synonymous "
            "change are attributed to a variant.",
            "Predicted consequences are edit predictions, not sequenced genotypes.",
            "ID is a per-file row index and is not stable across editors.",
            "These files carry no molecular readout, so they cannot support the "
            "primary WHY reconstruction metric.",
        ],
    }
    (output_directory / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--input", type=Path, nargs="+", required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    args = parser.parse_args()

    paths: list[Path] = []
    for item in args.input:
        paths.extend(sorted(item.glob("*.tsv")) if item.is_dir() else [item])
    if not paths:
        raise SystemExit("No .tsv files found")

    manifest = ingest(paths, args.output_directory)
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
