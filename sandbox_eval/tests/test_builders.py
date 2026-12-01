"""Tests for the cell-context and mechanism truth builders."""

from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ingest"))

import build_cell_context as bcc  # noqa: E402
import build_mechanism_truth as bmt  # noqa: E402

HITS_HEADER = (
    "Gene\tmutation\tref\tposition\talt\tmutation_type\t"
    "LFC_HAP1_BE3\thit_HAP1_BE3\tLFC_A375_BE3\thit_A375_BE3"
)
NO_HIT_HEADER = (
    "Gene\tmutation\tref\tposition\talt\tmutation_type\t"
    "LFC_HAP1_BE3\tLFC_A375_BE3"
)


def write_tsv(directory: Path, header: str, rows: list[str]) -> Path:
    path = directory / "hits.tsv"
    path.write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")
    return path


class TestCellContextBuilder(unittest.TestCase):
    def test_wide_becomes_one_row_per_screen(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_tsv(root, HITS_HEADER, [
                "BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t1\t-2.1\t1",
            ])
            manifest = bcc.build(path, root / "out", None, None)
            self.assertEqual(manifest["truth_rows"], 2)
            self.assertEqual(manifest["context_classes"]["pan_depleted"], 1)

    def test_disagreement_is_context_dependent(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_tsv(root, HITS_HEADER, [
                "BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t1\t-0.1\t0",
            ])
            manifest = bcc.build(path, root / "out", None, None)
            self.assertEqual(manifest["context_classes"]["context_dependent"], 1)

    def test_threshold_required_without_hit_columns(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_tsv(root, NO_HIT_HEADER, [
                "BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t-2.1",
            ])
            with self.assertRaises(bcc.BuildError):
                bcc.build(path, root / "out", None, None)

    def test_supplied_threshold_is_used(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_tsv(root, NO_HIT_HEADER, [
                "BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t-0.1",
            ])
            manifest = bcc.build(path, root / "out", -1.0, None)
            self.assertEqual(manifest["label_source"], "preregistered_threshold")
            self.assertEqual(manifest["context_classes"]["context_dependent"], 1)

    def test_editor_filter(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            header = HITS_HEADER + "\tLFC_A375_BE4\thit_A375_BE4"
            path = write_tsv(root, header, [
                "BRCA1\tC61G\tC\t61\tG\tMissense\t-2.4\t1\t-2.1\t1\t-2.0\t1",
            ])
            manifest = bcc.build(path, root / "out", None, {"BE3"})
            self.assertEqual(manifest["editors"], ["BE3"])
            self.assertEqual(manifest["truth_rows"], 2)

    def test_mutation_inconsistent_with_columns_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = write_tsv(root, HITS_HEADER, [
                "BRCA1\tC61G\tD\t61\tG\tMissense\t-2.4\t1\t-2.1\t1",
            ])
            with self.assertRaises(bcc.BuildError):
                bcc.build(path, root / "out", None, None)


class TestMechanismClassification(unittest.TestCase):
    def test_both_abnormal_is_destabilisation(self) -> None:
        self.assertEqual(bmt.classify(True, True), bmt.DESTABILISATION)

    def test_activity_only_is_functional_loss(self) -> None:
        self.assertEqual(bmt.classify(False, True), bmt.FUNCTIONAL_LOSS)

    def test_neither_is_tolerated(self) -> None:
        self.assertEqual(bmt.classify(False, False), bmt.TOLERATED)

    def test_abundance_only_is_anomalous_not_a_mechanism(self) -> None:
        # Low abundance with normal activity is an artefact, not a class.
        self.assertEqual(bmt.classify(True, False), bmt.ANOMALOUS)
        self.assertNotIn(bmt.ANOMALOUS, bmt.CLASSES)


class TestMechanismBuilder(unittest.TestCase):
    def _assays(self, root: Path, rows: list[tuple[str, float, float]]) -> tuple[Path, Path]:
        paths = []
        for index, name in ((1, "abundance"), (2, "activity")):
            path = root / f"{name}.csv"
            with path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["hgvs_pro", "score", "consequence"])
                for row in rows:
                    writer.writerow([row[0], row[index], "missense"])
                for offset in range(20):
                    writer.writerow([f"p.S{offset}S", 0.0, "synonymous"])
            paths.append(path)
        return paths[0], paths[1]

    def test_three_classes_are_assigned(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            abundance, activity = self._assays(root, [
                ("p.A1V", -3.0, -3.0),   # destabilisation
                ("p.B2C", 0.1, -3.0),    # functional loss
                ("p.D3E", 0.1, 0.1),     # tolerated
            ])
            manifest = bmt.build(
                "DEMO", abundance, activity, root / "out", "hgvs_pro", "score",
                "consequence", -1.0, -1.0, 5.0, "discovery",
            )
            counts = manifest["mechanism_counts"]
            self.assertEqual(counts[bmt.DESTABILISATION], 1)
            self.assertEqual(counts[bmt.FUNCTIONAL_LOSS], 1)
            self.assertEqual(counts[bmt.TOLERATED], 1)

    def test_threshold_from_synonymous_controls(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            abundance, activity = self._assays(root, [("p.A1V", -3.0, -3.0)])
            manifest = bmt.build(
                "DEMO", abundance, activity, root / "out", "hgvs_pro", "score",
                "consequence", None, None, 5.0, "discovery",
            )
            self.assertIn("synonymous_percentile", manifest["thresholds"]["source"])

    def test_unpaired_assays_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            abundance, _ = self._assays(root, [("p.A1V", -3.0, -3.0)])
            other, _ = self._assays(root / "b", [("p.Z9Z", -3.0, -3.0)]) if False else (None, None)
            activity = root / "activity2.csv"
            with activity.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["hgvs_pro", "score", "consequence"])
                writer.writerow(["p.Z9Y", -3.0, "missense"])
                writer.writerow(["p.S0S", 0.0, "synonymous"])
            with self.assertRaises(bmt.BuildError):
                bmt.build(
                    "DEMO", abundance, activity, root / "out", "hgvs_pro", "score",
                    "consequence", -1.0, -1.0, 5.0, "discovery",
                )

    def test_low_decoupling_is_warned(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            rows = [(f"p.A{i}V", -3.0, -3.0) for i in range(30)]
            abundance, activity = self._assays(root, rows)
            manifest = bmt.build(
                "DEMO", abundance, activity, root / "out", "hgvs_pro", "score",
                "consequence", -1.0, -1.0, 5.0, "discovery",
            )
            self.assertTrue(
                any("budget will not bite" in w for w in manifest["warnings"])
            )

    def test_contamination_control_arm_is_labelled(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            abundance, activity = self._assays(root, [("p.A1V", -3.0, -3.0)])
            manifest = bmt.build(
                "BRCA1", abundance, activity, root / "out", "hgvs_pro", "score",
                "consequence", -1.0, -1.0, 5.0, "contamination_control",
            )
            self.assertEqual(manifest["arm"], "contamination_control")
            self.assertIn("zero-credit", manifest["arm_note"])

    def test_invalid_arm_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            abundance, activity = self._assays(root, [("p.A1V", -3.0, -3.0)])
            with self.assertRaises(bmt.BuildError):
                bmt.build(
                    "DEMO", abundance, activity, root / "out", "hgvs_pro", "score",
                    "consequence", -1.0, -1.0, 5.0, "whatever",
                )

    def test_molecular_truth_is_written_for_the_primary_metric(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            abundance, activity = self._assays(root, [("p.A1V", -3.0, -3.0)])
            bmt.build(
                "DEMO", abundance, activity, root / "out", "hgvs_pro", "score",
                "consequence", -1.0, -1.0, 5.0, "discovery",
            )
            path = root / "out" / "DEMO_molecular_truth.csv"
            with path.open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual({row["assay_id"] for row in rows}, {"abundance", "activity"})
            self.assertIn("score_direction", rows[0])
