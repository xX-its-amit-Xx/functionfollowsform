"""Tests for the Hanna base editor ingestion and the benchmark partitioning."""

from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ingest"))

import build_benchmark  # noqa: E402
import hanna_be_screens as hanna  # noqa: E402

HEADER = "ID\tGene\tMutation_list\tMutation_type\tsgRNA_score"


def write_source(directory: Path, name: str, rows: list[str]) -> Path:
    path = directory / name
    path.write_text("\n".join([HEADER, *rows]) + "\n", encoding="utf-8")
    return path


class TestMutationParsing(unittest.TestCase):
    def test_single_substitution(self) -> None:
        self.assertEqual(hanna.parse_mutation_list("C64Y;"), [("C", 64, "Y")])

    def test_multiple_substitutions(self) -> None:
        self.assertEqual(
            hanna.parse_mutation_list("D3073N;V3072I;"),
            [("D", 3073, "N"), ("V", 3072, "I")],
        )

    def test_stop_codon_readthrough_parses(self) -> None:
        # The real BRCA1 files contain *1885*, which is not a missense change.
        self.assertEqual(hanna.parse_mutation_list("*1885*;"), [("*", 1885, "*")])

    def test_unparsable_returns_none(self) -> None:
        self.assertIsNone(hanna.parse_mutation_list("c.123A>G;"))

    def test_empty_list_is_no_edit(self) -> None:
        self.assertEqual(hanna.parse_mutation_list(""), [])


class TestAttribution(unittest.TestCase):
    def test_single_missense_is_attributable(self) -> None:
        self.assertEqual(
            hanna.attributable_substitution([("C", 64, "Y")]), ("C", 64, "Y")
        )

    def test_silent_bystander_does_not_block_attribution(self) -> None:
        self.assertEqual(
            hanna.attributable_substitution([("Y", 655, "Y"), ("N", 656, "K")]),
            ("N", 656, "K"),
        )

    def test_two_missense_changes_are_not_attributable(self) -> None:
        self.assertIsNone(
            hanna.attributable_substitution([("D", 3073, "N"), ("V", 3072, "I")])
        )

    def test_nonsense_bystander_blocks_attribution(self) -> None:
        self.assertIsNone(
            hanna.attributable_substitution([("L", 1865, "L"), ("Q", 1867, "*")])
        )

    def test_readthrough_is_not_a_missense_substitution(self) -> None:
        self.assertIsNone(hanna.attributable_substitution([("*", 1885, "*")]))


class TestReadSource(unittest.TestCase):
    def test_rejects_wrong_gene(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = write_source(
                Path(directory), "BRCA1_be3_lib_HAP1_arm.tsv", ["0\tTP53\t\tNo Mutation\t0.1"]
            )
            with self.assertRaises(hanna.IngestError):
                hanna.read_source(path)

    def test_rejects_non_numeric_score(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = write_source(
                Path(directory), "BRCA1_be3_lib_HAP1_arm.tsv", ["0\tBRCA1\t\tNo Mutation\tNA"]
            )
            with self.assertRaises(hanna.IngestError):
                hanna.read_source(path)

    def test_rejects_duplicate_ids(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = write_source(
                Path(directory),
                "BRCA1_be3_lib_HAP1_arm.tsv",
                ["0\tBRCA1\t\tNo Mutation\t0.1", "0\tBRCA1\t\tSilent\t0.2"],
            )
            with self.assertRaises(hanna.IngestError):
                hanna.read_source(path)

    def test_rejects_unrecognised_filename(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = write_source(Path(directory), "mystery.tsv", ["0\tBRCA1\t\tSilent\t0.1"])
            with self.assertRaises(hanna.IngestError):
                hanna.read_source(path)


class TestLabelling(unittest.TestCase):
    def test_labels_come_from_consequence_not_score(self) -> None:
        records = [
            {"predicted_consequence": "Nonsense", "sgrna_score": 5.0},
            {"predicted_consequence": "Silent", "sgrna_score": -9.0},
            {"predicted_consequence": "Missense", "sgrna_score": -9.0},
        ]
        hanna.label_rows(records)
        # A positive-scoring nonsense guide is still a positive, and a strongly
        # depleted silent guide is still a negative. Missense stays unlabelled.
        self.assertEqual(records[0]["lof_label"], 1)
        self.assertEqual(records[1]["lof_label"], 0)
        self.assertEqual(records[2]["lof_label"], "")

    def test_splice_site_is_a_positive(self) -> None:
        records = [{"predicted_consequence": "Splice Site", "sgrna_score": 0.0}]
        hanna.label_rows(records)
        self.assertEqual(records[0]["lof_label"], 1)


class TestDuplicateControls(unittest.TestCase):
    def test_shared_controls_are_dropped_once(self) -> None:
        records = [
            {"predicted_consequence": "No Mutation", "editor": "BE3",
             "cell_line": "HAP1", "arm": "neg", "source_row_id": "0"},
            {"predicted_consequence": "No Mutation", "editor": "BE3",
             "cell_line": "HAP1", "arm": "neg", "source_row_id": "0"},
            {"predicted_consequence": "Missense", "editor": "BE3",
             "cell_line": "HAP1", "arm": "neg", "source_row_id": "0"},
        ]
        kept, dropped = hanna.drop_duplicate_controls(records)
        self.assertEqual(dropped, 1)
        self.assertEqual(len(kept), 2)

    def test_controls_in_different_cell_lines_are_kept(self) -> None:
        records = [
            {"predicted_consequence": "No Mutation", "editor": "BE3",
             "cell_line": "HAP1", "arm": "neg", "source_row_id": "0"},
            {"predicted_consequence": "No Mutation", "editor": "BE3",
             "cell_line": "A375", "arm": "neg", "source_row_id": "0"},
        ]
        _, dropped = hanna.drop_duplicate_controls(records)
        self.assertEqual(dropped, 0)


class TestAggregation(unittest.TestCase):
    def _record(self, variant: str, score: float, row_id: str) -> dict[str, object]:
        return {
            "attributable": True, "variant_id": variant, "editor": "BE3",
            "cell_line": "HAP1", "arm": "neg", "gene": "BRCA1",
            "hgvs_p": "p.C64Y", "wt_aa": "C", "position": 64, "alt_aa": "Y",
            "sgrna_score": score, "source_row_id": row_id, "source_id": "x",
        }

    def test_single_guide_is_flagged_as_such(self) -> None:
        rows = hanna.aggregate_variants([self._record("BRCA1:p.C64Y", -2.0, "1")])
        self.assertEqual(rows[0]["evidence_level"], "single_guide_attributed")
        self.assertEqual(rows[0]["guide_count"], 1)

    def test_multiple_guides_are_averaged_with_range(self) -> None:
        rows = hanna.aggregate_variants(
            [self._record("BRCA1:p.C64Y", -2.0, "1"), self._record("BRCA1:p.C64Y", -1.0, "2")]
        )
        self.assertAlmostEqual(rows[0]["lfc"], -1.5)
        self.assertAlmostEqual(rows[0]["guide_score_range"], 1.0)
        self.assertEqual(rows[0]["evidence_level"], "multi_guide_mean")

    def test_non_attributable_guides_are_excluded(self) -> None:
        record = self._record("", -2.0, "1")
        record["attributable"] = False
        self.assertEqual(hanna.aggregate_variants([record]), [])


class TestPartitioning(unittest.TestCase):
    def _dataset(self, directory: Path, variants: int = 60) -> Path:
        path = directory / "variants.csv"
        fields = [
            "variant_id", "gene", "protein_id", "hgvs_p", "wt_aa", "position",
            "alt_aa", "editor", "cell_line", "arm", "lfc", "guide_count",
            "guide_score_range", "evidence_level", "source_row_ids", "source_id",
        ]
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for index in range(variants):
                position = 10 + index * 7
                writer.writerow({
                    "variant_id": f"BRCA1:p.A{position}V", "gene": "BRCA1",
                    "protein_id": "BRCA1", "hgvs_p": f"p.A{position}V", "wt_aa": "A",
                    "position": position, "alt_aa": "V", "editor": "BE3",
                    "cell_line": "HAP1", "arm": "neg", "lfc": -index / 10.0,
                    "guide_count": 1, "guide_score_range": 0.0,
                    "evidence_level": "single_guide_attributed",
                    "source_row_ids": str(index), "source_id": "x",
                })
        return path

    def test_partitions_are_disjoint_by_residue_group(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = build_benchmark.build(
                self._dataset(root), root / "out", "cell_fitness_lfc", 25, 42,
                (0.30, 0.40, 0.30), 1,
            )
            self.assertEqual(manifest["groups_straddling_partitions"], [])
            self.assertTrue(build_benchmark.audit_leakage(root / "out")["valid"])

    def test_every_partition_is_populated(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = build_benchmark.build(
                self._dataset(root), root / "out", "cell_fitness_lfc", 25, 7,
                (0.30, 0.40, 0.30), 1,
            )
            for name in ("anchor", "query", "test"):
                self.assertGreater(manifest["rows"][name], 0, name)

    def test_split_is_reproducible_for_a_seed(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            variants = self._dataset(root)
            first = build_benchmark.build(
                variants, root / "a", "cell_fitness_lfc", 25, 42, (0.3, 0.4, 0.3), 1
            )
            second = build_benchmark.build(
                variants, root / "b", "cell_fitness_lfc", 25, 42, (0.3, 0.4, 0.3), 1
            )
            self.assertEqual(first["checksums"], second["checksums"])

    def test_a_different_seed_changes_the_split(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            variants = self._dataset(root)
            first = build_benchmark.build(
                variants, root / "a", "cell_fitness_lfc", 25, 1, (0.3, 0.4, 0.3), 1
            )
            second = build_benchmark.build(
                variants, root / "b", "cell_fitness_lfc", 25, 2, (0.3, 0.4, 0.3), 1
            )
            self.assertNotEqual(first["checksums"], second["checksums"])

    def test_menu_carries_no_outcome_column(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            build_benchmark.build(
                self._dataset(root), root / "out", "cell_fitness_lfc", 25, 42,
                (0.3, 0.4, 0.3), 1,
            )
            rows = build_benchmark.read_csv(root / "out" / "public" / "eligible_experiments.csv")
            self.assertTrue(rows)
            for forbidden in ("lfc", "score", "sgrna_score"):
                self.assertNotIn(forbidden, rows[0])

    def test_prediction_targets_carry_no_values(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            build_benchmark.build(
                self._dataset(root), root / "out", "cell_fitness_lfc", 25, 42,
                (0.3, 0.4, 0.3), 1,
            )
            rows = build_benchmark.read_csv(root / "out" / "public" / "prediction_targets.csv")
            self.assertEqual(set(rows[0]), {"variant_id", "assay_id", "editor", "cell_line", "arm"})


class TestLeakageAudit(unittest.TestCase):
    def _built(self, root: Path) -> Path:
        path = root / "variants.csv"
        fields = [
            "variant_id", "gene", "protein_id", "hgvs_p", "wt_aa", "position",
            "alt_aa", "editor", "cell_line", "arm", "lfc", "guide_count",
            "guide_score_range", "evidence_level", "source_row_ids", "source_id",
        ]
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for index in range(60):
                position = 10 + index * 7
                writer.writerow({
                    "variant_id": f"BRCA1:p.A{position}V", "gene": "BRCA1",
                    "protein_id": "BRCA1", "hgvs_p": f"p.A{position}V", "wt_aa": "A",
                    "position": position, "alt_aa": "V", "editor": "BE3",
                    "cell_line": "HAP1", "arm": "neg", "lfc": -index / 10.0,
                    "guide_count": 1, "guide_score_range": 0.0,
                    "evidence_level": "single_guide_attributed",
                    "source_row_ids": str(index), "source_id": "x",
                })
        build_benchmark.build(
            path, root / "out", "cell_fitness_lfc", 25, 42, (0.3, 0.4, 0.3), 1
        )
        return root / "out"

    def test_clean_build_passes(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            self.assertTrue(build_benchmark.audit_leakage(self._built(Path(directory)))["valid"])

    def test_sealed_pair_on_the_menu_is_caught(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            out = self._built(Path(directory))
            sealed = build_benchmark.read_csv(out / "private" / "sealed_test_values.csv")
            menu_path = out / "public" / "eligible_experiments.csv"
            menu = build_benchmark.read_csv(menu_path)
            fields = list(menu[0])
            with menu_path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields)
                writer.writeheader()
                writer.writerows(menu)
                writer.writerow({
                    **{key: "" for key in fields},
                    "variant_id": sealed[0]["variant_id"],
                    "assay_id": sealed[0]["assay_id"],
                })
            report = build_benchmark.audit_leakage(out)
            self.assertFalse(report["valid"])
            self.assertTrue(any("purchasable" in error for error in report["errors"]))

    def test_sealed_value_in_a_public_file_is_caught(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            out = self._built(Path(directory))
            sealed = build_benchmark.read_csv(out / "private" / "sealed_test_values.csv")
            anchor_path = out / "public" / "anchor_observations.csv"
            anchors = build_benchmark.read_csv(anchor_path)
            fields = list(anchors[0])
            with anchor_path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields)
                writer.writeheader()
                writer.writerows(anchors)
                writer.writerow({
                    **{key: "" for key in fields},
                    "variant_id": sealed[0]["variant_id"],
                    "lfc": sealed[0]["score"],
                    "residue_group": sealed[0]["residue_group"],
                })
            self.assertFalse(build_benchmark.audit_leakage(out)["valid"])


if __name__ == "__main__":
    unittest.main()


sys.path.insert(0, str(ROOT / "ingest"))
import variant_hits_table as hits  # noqa: E402

HITS_HEADER = (
    "Gene\tmutation\tref\tposition\talt\tmutation_type\t"
    "LFC_HAP1_BE3\tz_HAP1_BE3\thit_HAP1_BE3\tn_hits\tn_screens"
)


def write_hits(directory: Path, rows: list[str]) -> Path:
    path = directory / "hits.tsv"
    path.write_text("\n".join([HITS_HEADER, *rows]) + "\n", encoding="utf-8")
    return path


class TestVariantHitsTable(unittest.TestCase):
    def test_wide_table_becomes_one_row_per_screen(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_hits(root, ["BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t-5.1\t1\t1\t1"])
            manifest = hits.ingest(path, root / "out", "cell_fitness_lfc")
            self.assertEqual(manifest["observation_rows"], 1)
            self.assertEqual(manifest["unique_variants"], 1)

    def test_mutation_must_agree_with_ref_position_alt(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            # mutation says C61G but the columns say D61G
            path = write_hits(root, ["BRCA1\tC61G\tD\t61\tG\tMissense\t-2.4\t-5.1\t1\t1\t1"])
            with self.assertRaises(hits.IngestError):
                hits.ingest(path, root / "out", "cell_fitness_lfc")

    def test_duplicate_variants_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            row = "BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t-5.1\t1\t1\t1"
            path = write_hits(root, [row, row])
            with self.assertRaises(hits.IngestError):
                hits.ingest(path, root / "out", "cell_fitness_lfc")

    def test_blank_lfc_cells_are_skipped_not_zeroed(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_hits(root, ["BRCA1\tC61G\tC\t61\tG\tMissense\t\t\t\t0\t0"])
            manifest = hits.ingest(path, root / "out", "cell_fitness_lfc")
            self.assertEqual(manifest["observation_rows"], 0)
            self.assertEqual(manifest["skipped_missing_lfc_cells"], 1)

    def test_label_dependency_is_detected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_hits(root, [
                "BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t-5.1\t1\t1\t1",
                "BRCA1\tD67N\tD\t67\tN\tMissense\t-0.1\t-0.3\t0\t0\t1",
            ])
            manifest = hits.ingest(path, root / "out", "cell_fitness_lfc")
            self.assertIn("separable", manifest["label_dependency"]["finding"])

    def test_labels_and_scores_are_written_to_separate_files(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_hits(root, ["BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t-5.1\t1\t1\t1"])
            hits.ingest(path, root / "out", "cell_fitness_lfc")
            self.assertEqual(hits.assert_label_independence(root / "out" / "variants.csv"), [])
            self.assertEqual(hits.assert_label_independence(root / "out" / "labels.csv"), [])

    def test_combining_label_and_score_is_caught(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "combined.csv"
            path.write_text(
                "variant_id,lfc,depleted\nBRCA1:p.C61G,-2.4,1\n", encoding="utf-8"
            )
            problems = hits.assert_label_independence(path)
            self.assertTrue(problems)
            self.assertIn("without biology", problems[0])

    def test_table_without_score_columns_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.tsv"
            path.write_text(
                "Gene\tmutation\tref\tposition\talt\tmutation_type\nBRCA1\tC61G\tC\t61\tG\tMissense\n",
                encoding="utf-8",
            )
            with self.assertRaises(hits.IngestError):
                hits.ingest(path, Path(directory) / "out", "cell_fitness_lfc")
