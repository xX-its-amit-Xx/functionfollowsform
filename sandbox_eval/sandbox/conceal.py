"""Concealment: strip the biological identity from a benchmark.

The preprint distinguishes a sandbox with a known physical meaning, where the
agent is told it is doing biology and may use published knowledge, from one
with a concealed physical meaning, where the same underlying system is made
abstract so the agent cannot fall back on familiar priors. The authors did this
by presenting the same hidden rules three ways: as regulatory DNA, as an
unexplained black box over A/C/G/T, and finally over the alphabet {0,1,2,3},
removing even the suggestion that the specimens were DNA. The framing changed
what the agents hypothesised.

That is a better answer to memorisation than hunting for obscure proteins. An
agent cannot recall that BRCA1 C64Y abolishes BARD1 binding if it is looking at
specimen `S-0416` with properties `P1` and `P2`.

Three levels:

    named       nothing changed. The agent knows the protein and may use the
                literature. Use this to measure how much it already knows.
    pseudonym   gene and variant identifiers replaced with opaque tokens;
                position and substitution retained, so structural reasoning
                still works but literature lookup does not.
    abstract    identity, position and amino acid identity all replaced.
                Assays become P1, P2. Nothing connects the specimen to biology.

Run the same agent at two levels and the gap is the value of its prior
knowledge, measured rather than assumed.

The mapping is written to the sealed side, never beside the public files. It is
needed to score a submission and to read a notebook afterwards, and anyone
holding it can undo the concealment.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import re
from pathlib import Path
from typing import Any

LEVELS = ("named", "pseudonym", "abstract")

VARIANT = re.compile(r"^(?P<gene>[^:]+):p\.(?P<wt>[A-Z*])(?P<pos>\d+)(?P<alt>[A-Z*])$")

#: Columns whose contents can give the biology away.
IDENTIFYING = {
    "gene", "protein", "protein_id", "hgvs_p", "variant", "disease",
    "disease_id", "mechanism_raw", "biological_process", "references",
    "source_id", "source_record", "source_row_ids", "cell_line",
}


class ConcealError(ValueError):
    """Raised when a table cannot be concealed safely."""


def token(prefix: str, value: str, salt: str, width: int = 4) -> str:
    digest = hashlib.sha256(f"{salt}:{value}".encode("utf-8")).hexdigest()
    return f"{prefix}-{int(digest[:8], 16) % (10 ** width):0{width}d}"


def build_mapping(
    variant_ids: list[str], assay_ids: list[str], level: str, salt: str
) -> dict[str, Any]:
    """Map real identifiers onto opaque ones. Deterministic for a given salt."""
    if level not in LEVELS:
        raise ConcealError(f"level must be one of {LEVELS}")

    variants: dict[str, dict[str, str]] = {}
    collisions: dict[str, str] = {}
    for variant_id in sorted(set(variant_ids)):
        match = VARIANT.match(variant_id)
        if level == "named":
            variants[variant_id] = {"variant_id": variant_id}
            continue
        if not match:
            raise ConcealError(
                f"Cannot parse {variant_id!r} as GENE:p.X123Y; conceal it manually "
                "rather than leaving it readable."
            )
        parts = match.groupdict()
        if level == "pseudonym":
            gene_token = token("G", parts["gene"], salt, 3)
            # Position and substitution survive, so structure still reasons.
            new_id = f"{gene_token}:p.{parts['wt']}{parts['pos']}{parts['alt']}"
        else:
            new_id = token("S", variant_id, salt, 5)
        if new_id in collisions and collisions[new_id] != variant_id:
            raise ConcealError(f"Token collision on {new_id}; change the salt.")
        collisions[new_id] = variant_id
        variants[variant_id] = {"variant_id": new_id}

    assays: dict[str, str] = {}
    for index, assay_id in enumerate(sorted(set(assay_ids)), start=1):
        assays[assay_id] = assay_id if level == "named" else f"P{index}"

    return {
        "level": level,
        "salt_sha256_16": hashlib.sha256(salt.encode("utf-8")).hexdigest()[:16],
        "variants": variants,
        "assays": assays,
        "warning": (
            "This mapping reverses the concealment. Keep it on the sealed side."
        ),
    }


def conceal_table(
    rows: list[dict[str, str]], mapping: dict[str, Any], level: str
) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for row in rows:
        new: dict[str, Any] = {}
        for key, value in row.items():
            if level != "named" and key in IDENTIFYING:
                continue
            if key == "variant_id" and value in mapping["variants"]:
                new[key] = mapping["variants"][value]["variant_id"]
            elif key == "assay_id" and value in mapping["assays"]:
                new[key] = mapping["assays"][value]
            elif level == "abstract" and key in ("position", "wt_aa", "alt_aa"):
                continue
            else:
                new[key] = value
        out.append(new)
    return out


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(rows: list[dict[str, Any]], path: Path) -> None:
    if not rows:
        raise ConcealError(f"Nothing to write to {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def verify_concealed(rows: list[dict[str, Any]], mapping: dict[str, Any]) -> list[str]:
    """Check that no real identifier survived into the concealed table."""
    real_variants = set(mapping["variants"])
    real_genes = {
        variant.split(":")[0] for variant in real_variants if ":" in variant
    }
    real_assays = set(mapping["assays"])
    problems: list[str] = []
    for index, row in enumerate(rows, start=2):
        blob = " ".join(str(value) for value in row.values())
        for variant in real_variants:
            if variant in blob:
                problems.append(f"Row {index} still contains {variant}")
                break
        for gene in real_genes:
            if re.search(rf"\b{re.escape(gene)}\b", blob):
                problems.append(f"Row {index} still names gene {gene}")
                break
        for assay in real_assays:
            if mapping["assays"][assay] != assay and assay in blob:
                problems.append(f"Row {index} still names assay {assay}")
                break
    return problems[:20]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--input", type=Path, nargs="+", required=True)
    parser.add_argument("--public-out", type=Path, required=True)
    parser.add_argument("--mapping-out", type=Path, required=True)
    parser.add_argument("--level", choices=LEVELS, required=True)
    parser.add_argument("--salt", required=True)
    args = parser.parse_args()

    if any(token in args.mapping_out.parts for token in ("public",)):
        raise SystemExit(
            "Refusing to write the mapping under a public path. It reverses "
            "the concealment; keep it on the sealed side."
        )

    all_rows = {path: read_csv(path) for path in args.input}
    variant_ids = [
        row["variant_id"] for rows in all_rows.values() for row in rows
        if row.get("variant_id")
    ]
    assay_ids = [
        row["assay_id"] for rows in all_rows.values() for row in rows
        if row.get("assay_id")
    ]
    mapping = build_mapping(variant_ids, assay_ids, args.level, args.salt)

    problems: list[str] = []
    for path, rows in all_rows.items():
        concealed = conceal_table(rows, mapping, args.level)
        write_csv(concealed, args.public_out / path.name)
        if args.level != "named":
            problems.extend(verify_concealed(concealed, mapping))

    args.mapping_out.parent.mkdir(parents=True, exist_ok=True)
    args.mapping_out.write_text(json.dumps(mapping, indent=2) + "\n", encoding="utf-8")

    summary = {
        "level": args.level,
        "files": [path.name for path in args.input],
        "variants_mapped": len(mapping["variants"]),
        "assays_mapped": len(mapping["assays"]),
        "assay_mapping_example": dict(list(mapping["assays"].items())[:3]),
        "leak_check": "clean" if not problems else problems,
        "mapping_written_to": str(args.mapping_out),
    }
    print(json.dumps(summary, indent=2))
    if problems:
        raise SystemExit("Concealment incomplete; do not publish these files.")


if __name__ == "__main__":
    main()
