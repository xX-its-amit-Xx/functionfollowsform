"""Partition an ingested dataset into agent-visible and sealed halves.

The split is by residue group, never by individual substitution, so a test
residue is never adjacent to an anchor residue the agent has already seen.
Spec v3 section 2 requires three disjoint sets and requires that the sealed
values never enter the agent runtime.

The hiding is structural, not advisory. Three directories are written:

    public/   anchor values, and query-pool identifiers with NO scores
    private/  query-pool scores (oracle) and sealed test scores (evaluator)
    audit/    manifest, checksums and the leakage report

Only `public/` may be mounted into the agent process. `private/` is covered by
.gitignore and is read by the oracle and the evaluator, which run as separate
processes. An agent that can read `private/` has already defeated the
benchmark, so the audit step asserts the separation rather than assuming it.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

PUBLIC_VARIANT_FIELDS = [
    "variant_id", "gene", "protein_id", "hgvs_p", "wt_aa", "position", "alt_aa",
    "editor", "cell_line", "arm", "lfc", "guide_count", "evidence_level",
    "residue_group", "partition",
]

#: Query-pool rows the agent may see: identity and eligibility only.
MENU_FIELDS = [
    "variant_id", "gene", "hgvs_p", "wt_aa", "position", "alt_aa",
    "editor", "cell_line", "arm", "assay_id", "residue_group", "cost",
]

PRIVATE_FIELDS = [
    "variant_id", "assay_id", "editor", "cell_line", "arm", "score",
    "residue_group", "partition", "evidence_level", "source_id",
]


def checksum_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(rows: list[dict[str, Any]], path: Path, fieldnames: list[str]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return checksum_text(path.read_text(encoding="utf-8"))


def residue_group(gene: str, position: int, window: int) -> str:
    """Group adjacent residues so a split cannot separate neighbours."""
    return f"{gene}:{(position // window) * window}-{(position // window) * window + window - 1}"


def length_stratum(length: int, edges: list[int]) -> str:
    """Name the length band a protein falls in."""
    for index, edge in enumerate(edges):
        if length <= edge:
            lower = 0 if index == 0 else edges[index - 1] + 1
            return f"{lower}-{edge}"
    return f"{edges[-1] + 1}+"


def assign_partitions_stratified(
    group_strata: dict[str, str],
    fractions: tuple[float, float, float],
    seed: int,
) -> dict[str, str]:
    """Assign residue groups within each length stratum.

    Residue-group count is almost a deterministic function of protein length,
    so an unstratified draw hands most of every partition to the longest
    proteins and the sealed test ends up selected by length rather than by
    biology. Drawing the same proportions inside each stratum keeps the length
    distribution comparable across anchor, query and test.
    """
    by_stratum: dict[str, list[str]] = defaultdict(list)
    for group, stratum in group_strata.items():
        by_stratum[stratum].append(group)
    assignment: dict[str, str] = {}
    for stratum in sorted(by_stratum):
        assignment.update(
            assign_partitions(sorted(by_stratum[stratum]), fractions, seed)
        )
    return assignment


def assign_partitions(
    groups: list[str],
    fractions: tuple[float, float, float],
    seed: int,
) -> dict[str, str]:
    """Assign whole residue groups to anchor / query / test."""
    anchor_fraction, query_fraction, _ = fractions
    shuffled = sorted(groups)
    random.Random(seed).shuffle(shuffled)
    total = len(shuffled)
    anchor_end = round(total * anchor_fraction)
    query_end = anchor_end + round(total * query_fraction)
    # Guarantee every partition is non-empty when there are enough groups.
    if total >= 3:
        anchor_end = max(1, min(anchor_end, total - 2))
        query_end = max(anchor_end + 1, min(query_end, total - 1))
    assignment: dict[str, str] = {}
    for index, group in enumerate(shuffled):
        if index < anchor_end:
            assignment[group] = "anchor"
        elif index < query_end:
            assignment[group] = "query"
        else:
            assignment[group] = "test"
    return assignment


def build(
    variants_path: Path,
    output_directory: Path,
    assay_id: str,
    window: int,
    seed: int,
    fractions: tuple[float, float, float],
    min_guide_count: int,
    length_strata_edges: list[int] | None = None,
) -> dict[str, Any]:
    rows = read_csv(variants_path)
    if not rows:
        raise ValueError(f"{variants_path} has no rows")

    kept: list[dict[str, Any]] = []
    excluded_low_evidence = 0
    for row in rows:
        if int(row["guide_count"]) < min_guide_count:
            excluded_low_evidence += 1
            continue
        position = int(row["position"])
        record = dict(row)
        record["position"] = position
        record["residue_group"] = residue_group(row["gene"], position, window)
        record["assay_id"] = assay_id
        kept.append(record)

    if not kept:
        raise ValueError(
            f"No variants survived min_guide_count={min_guide_count}; lower it."
        )

    groups = sorted({row["residue_group"] for row in kept})

    # Length proxy: the highest residue observed for each protein.
    protein_length: dict[str, int] = {}
    for row in kept:
        gene = row["gene"]
        protein_length[gene] = max(protein_length.get(gene, 0), row["position"])

    group_gene = {row["residue_group"]: row["gene"] for row in kept}

    if length_strata_edges:
        group_strata = {
            group: length_stratum(protein_length[gene], length_strata_edges)
            for group, gene in group_gene.items()
        }
        assignment = assign_partitions_stratified(group_strata, fractions, seed)
        stratification = {
            "enabled": True,
            "edges": length_strata_edges,
            "groups_per_stratum": {
                stratum: sum(1 for value in group_strata.values() if value == stratum)
                for stratum in sorted(set(group_strata.values()))
            },
        }
    else:
        assignment = assign_partitions(groups, fractions, seed)
        stratification = {
            "enabled": False,
            "warning": (
                "Residue-group count tracks protein length, so this split is "
                "partly a draw by length. Pass --length-strata to balance it."
            ),
        }
    for row in kept:
        row["partition"] = assignment[row["residue_group"]]

    anchors = [row for row in kept if row["partition"] == "anchor"]
    query = [row for row in kept if row["partition"] == "query"]
    test = [row for row in kept if row["partition"] == "test"]

    public = output_directory / "public"
    private = output_directory / "private"
    audit = output_directory / "audit"

    # Agent-visible: anchor values in full.
    anchor_sum = write_csv(anchors, public / "anchor_observations.csv", PUBLIC_VARIANT_FIELDS)

    # Agent-visible: query menu with identity and cost, and deliberately no score.
    menu = [dict(row, cost=1) for row in query]
    menu_sum = write_csv(menu, public / "eligible_experiments.csv", MENU_FIELDS)

    # Agent-visible: the test identifiers it must predict, with no values.
    targets = [
        {key: row[key] for key in ("variant_id", "assay_id", "editor", "cell_line", "arm")}
        for row in test
    ]
    targets_sum = write_csv(
        targets,
        public / "prediction_targets.csv",
        ["variant_id", "assay_id", "editor", "cell_line", "arm"],
    )

    def to_private(rows_in: list[dict[str, Any]]) -> list[dict[str, Any]]:
        return [dict(row, score=row["lfc"]) for row in rows_in]

    oracle_sum = write_csv(to_private(query), private / "oracle_values.csv", PRIVATE_FIELDS)
    sealed_sum = write_csv(to_private(test), private / "sealed_test_values.csv", PRIVATE_FIELDS)
    sealed_pairs_sum = write_csv(
        [{"variant_id": row["variant_id"], "assay_id": row["assay_id"]} for row in test],
        private / "sealed_pairs.csv",
        ["variant_id", "assay_id"],
    )

    group_partition = defaultdict(set)
    for row in kept:
        group_partition[row["residue_group"]].add(row["partition"])
    straddling = sorted(g for g, parts in group_partition.items() if len(parts) > 1)

    manifest = {
        "built_from": str(variants_path),
        "assay_id": assay_id,
        "seed": seed,
        "residue_group_window": window,
        "partition_fractions": {
            "anchor": fractions[0], "query": fractions[1], "test": fractions[2],
        },
        "min_guide_count": min_guide_count,
        "excluded_low_evidence_rows": excluded_low_evidence,
        "rows": {
            "total": len(kept),
            "anchor": len(anchors),
            "query": len(query),
            "test": len(test),
        },
        "unique_variants": {
            "anchor": len({row["variant_id"] for row in anchors}),
            "query": len({row["variant_id"] for row in query}),
            "test": len({row["variant_id"] for row in test}),
        },
        "residue_groups": {
            "total": len(groups),
            "anchor": sum(1 for g in groups if assignment[g] == "anchor"),
            "query": sum(1 for g in groups if assignment[g] == "query"),
            "test": sum(1 for g in groups if assignment[g] == "test"),
        },
        "groups_straddling_partitions": straddling,
        "length_stratification": stratification,
        "median_protein_length_by_partition": {
            name: statistics.median(
                [protein_length[row["gene"]] for row in rows_in]
            ) if rows_in else None
            for name, rows_in in (
                ("anchor", anchors), ("query", query), ("test", test)
            )
        },
        "checksums": {
            "public/anchor_observations.csv": anchor_sum,
            "public/eligible_experiments.csv": menu_sum,
            "public/prediction_targets.csv": targets_sum,
            "private/oracle_values.csv": oracle_sum,
            "private/sealed_test_values.csv": sealed_sum,
            "private/sealed_pairs.csv": sealed_pairs_sum,
        },
        "access_rule": (
            "Mount only public/ into the agent runtime. private/ belongs to the "
            "oracle and evaluator processes."
        ),
    }
    audit.mkdir(parents=True, exist_ok=True)
    (audit / "split_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def audit_leakage(output_directory: Path) -> dict[str, Any]:
    """Assert that no sealed answer is reachable from the agent-visible files."""
    public = output_directory / "public"
    private = output_directory / "private"
    errors: list[str] = []

    sealed = read_csv(private / "sealed_test_values.csv")
    sealed_pairs = {(row["variant_id"], row["assay_id"]) for row in sealed}
    sealed_scores = {row["score"] for row in sealed}
    sealed_variants = {row["variant_id"] for row in sealed}

    oracle = read_csv(private / "oracle_values.csv")
    oracle_pairs = {(row["variant_id"], row["assay_id"]) for row in oracle}

    overlap = sealed_pairs & oracle_pairs
    if overlap:
        errors.append(
            f"{len(overlap)} pairs are both purchasable and sealed, for example "
            f"{sorted(overlap)[:3]}"
        )

    sealed_groups = {row["residue_group"] for row in sealed}
    oracle_groups = {row["residue_group"] for row in oracle}
    anchors = read_csv(public / "anchor_observations.csv")
    anchor_groups = {row["residue_group"] for row in anchors}
    for name, groups in (("query", oracle_groups), ("anchor", anchor_groups)):
        shared = sealed_groups & groups
        if shared:
            errors.append(
                f"{len(shared)} residue groups appear in both the sealed test and "
                f"the {name} set: {sorted(shared)[:3]}"
            )

    # No public file may carry a sealed score, nor a sealed variant's value.
    for path in sorted(public.glob("*.csv")):
        rows = read_csv(path)
        columns = set(rows[0]) if rows else set()
        value_columns = columns & {"lfc", "score", "sgrna_score"}
        for row in rows:
            if row.get("variant_id") in sealed_variants and value_columns:
                errors.append(
                    f"{path.name} exposes a value column for sealed variant "
                    f"{row['variant_id']}"
                )
                break
            for column in value_columns:
                if row.get(column) in sealed_scores and row.get("variant_id") in sealed_variants:
                    errors.append(f"{path.name} contains a sealed score")
                    break

    menu = read_csv(public / "eligible_experiments.csv")
    menu_columns = set(menu[0]) if menu else set()
    forbidden = menu_columns & {"lfc", "score", "sgrna_score", "disrupted"}
    if forbidden:
        errors.append(f"The experiment menu exposes outcome columns: {sorted(forbidden)}")

    menu_sealed = {(row["variant_id"], row["assay_id"]) for row in menu} & sealed_pairs
    if menu_sealed:
        errors.append(f"{len(menu_sealed)} sealed pairs are listed as purchasable")

    return {
        "valid": not errors,
        "sealed_rows": len(sealed),
        "query_rows": len(oracle),
        "anchor_rows": len(anchors),
        "sealed_residue_groups": len(sealed_groups),
        "errors": errors,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--variants", type=Path, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument("--assay-id", default="cell_fitness_lfc")
    parser.add_argument("--residue-group-window", type=int, default=25)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--anchor-fraction", type=float, default=0.30)
    parser.add_argument("--query-fraction", type=float, default=0.40)
    parser.add_argument("--min-guide-count", type=int, default=1)
    parser.add_argument(
        "--length-strata", type=int, nargs="+",
        help="Upper edges of protein-length bands, for example 250 600 1200. "
             "Residue groups are then drawn within each band.",
    )
    args = parser.parse_args()

    test_fraction = 1.0 - args.anchor_fraction - args.query_fraction
    if test_fraction <= 0:
        raise SystemExit("anchor-fraction plus query-fraction must be below 1.0")

    manifest = build(
        args.variants,
        args.output_directory,
        args.assay_id,
        args.residue_group_window,
        args.seed,
        (args.anchor_fraction, args.query_fraction, test_fraction),
        args.min_guide_count,
        args.length_strata,
    )
    report = audit_leakage(args.output_directory)
    manifest["leakage_audit"] = report
    (args.output_directory / "audit" / "split_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))
    if not report["valid"]:
        raise SystemExit("Leakage audit failed; do not run a scored evaluation.")


if __name__ == "__main__":
    main()
