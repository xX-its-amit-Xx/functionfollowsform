from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Map a public LFC table into canonical Stage 1/2 truth columns."
    )
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--gene-col", required=True)
    parser.add_argument("--variant-col", required=True)
    parser.add_argument("--lfc-col", required=True)
    parser.add_argument("--protein-col")
    parser.add_argument("--lethal-col")
    parser.add_argument("--lethal-threshold", type=float)
    parser.add_argument("--higher-lfc-is-more-lethal", action="store_true")
    args = parser.parse_args()

    with args.input.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames or []
        source = list(reader)

    requested = [args.gene_col, args.variant_col, args.lfc_col]
    if args.protein_col:
        requested.append(args.protein_col)
    if args.lethal_col:
        requested.append(args.lethal_col)
    missing = set(requested).difference(columns)
    if missing:
        raise ValueError(f"Input is missing mapped columns: {sorted(missing)}")

    include_lethal = bool(args.lethal_col or args.lethal_threshold is not None)
    fieldnames = ["gene", "protein_id", "variant_id", "lfc"]
    if include_lethal:
        fieldnames.append("lethal")
    output_rows: list[dict[str, object]] = []
    seen: set[tuple[str, str]] = set()

    for source_row in source:
        try:
            lfc = float(source_row[args.lfc_col])
        except (TypeError, ValueError) as error:
            raise ValueError(f"Invalid LFC: {source_row.get(args.lfc_col)}") from error
        if not math.isfinite(lfc):
            raise ValueError(f"Non-finite LFC: {lfc}")
        gene = str(source_row[args.gene_col])
        variant = str(source_row[args.variant_col])
        key = (gene, variant)
        if key in seen:
            raise ValueError(
                f"Duplicate gene/variant {key}; resolve replicate pooling explicitly."
            )
        seen.add(key)
        row: dict[str, object] = {
            "gene": gene,
            "protein_id": str(source_row[args.protein_col]) if args.protein_col else gene,
            "variant_id": variant,
            "lfc": lfc,
        }
        if args.lethal_col:
            lethal = int(source_row[args.lethal_col])
            if lethal not in (0, 1):
                raise ValueError("Mapped lethal labels must be 0 or 1")
            row["lethal"] = lethal
        elif args.lethal_threshold is not None:
            row["lethal"] = int(
                lfc >= args.lethal_threshold
                if args.higher_lfc_is_more_lethal
                else lfc <= args.lethal_threshold
            )
        output_rows.append(row)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Wrote {len(output_rows)} canonical rows to {args.output}")


if __name__ == "__main__":
    main()
