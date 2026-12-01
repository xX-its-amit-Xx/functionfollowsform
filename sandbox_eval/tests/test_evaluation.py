"""Dependency-free tests. Run with: python -m unittest discover sandbox_eval/tests"""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "evaluation"))

import common  # noqa: E402
import credit_curve  # noqa: E402
import molecular  # noqa: E402
import stage1  # noqa: E402
import stage2  # noqa: E402
import stage3  # noqa: E402
import validate_trace  # noqa: E402

EXAMPLES = ROOT / "examples"


def write(directory: Path, name: str, text: str) -> Path:
    path = directory / name
    path.write_text(text.strip() + "\n", encoding="utf-8")
    return path


class TestMetrics(unittest.TestCase):
    def test_spearman_is_rank_based(self) -> None:
        self.assertAlmostEqual(common.safe_spearman([1, 2, 3], [10, 20, 30]), 1.0)
        self.assertAlmostEqual(common.safe_spearman([1, 2, 3], [30, 20, 10]), -1.0)

    def test_spearman_undefined_on_constant_input(self) -> None:
        self.assertIsNone(common.safe_spearman([1, 1, 1], [1, 2, 3]))

    def test_average_precision_ties_are_pessimistic(self) -> None:
        # A constant score must not score better than chance prevalence.
        self.assertAlmostEqual(common.average_precision([1, 0, 1, 0], [0.5] * 4), 0.5)

    def test_average_precision_is_order_independent(self) -> None:
        first = common.average_precision([1, 0, 1, 0], [0.9, 0.9, 0.1, 0.1])
        second = common.average_precision([0, 1, 0, 1], [0.9, 0.9, 0.1, 0.1])
        self.assertEqual(first, second)

    def test_auprc_undefined_without_positives(self) -> None:
        self.assertIsNone(common.average_precision([0, 0], [0.4, 0.6]))

    def test_roc_auc_handles_ties(self) -> None:
        self.assertAlmostEqual(common.roc_auc([1, 0], [0.5, 0.5]), 0.5)


class TestInputValidation(unittest.TestCase):
    def test_duplicate_keys_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = write(
                Path(directory),
                "truth.csv",
                "protein_id,variant_id,lfc\nA,p.X1Y,-1\nA,p.X1Y,-2",
            )
            with self.assertRaises(ValueError):
                common.read_csv(path, ["protein_id", "variant_id", "lfc"], ["protein_id", "variant_id"])

    def test_missing_column_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = write(Path(directory), "truth.csv", "protein_id,variant_id\nA,p.X1Y")
            with self.assertRaises(ValueError):
                common.read_csv(path, ["protein_id", "variant_id", "lfc"], ["protein_id", "variant_id"])


class TestStages(unittest.TestCase):
    def test_stage1_example(self) -> None:
        report = stage1.score(
            EXAMPLES / "stage1_truth.csv",
            EXAMPLES / "stage1_predictions.csv",
            None, True, [10], min_positives=1,
        )
        self.assertEqual(report["fixed_denominator"], 6)
        self.assertEqual(report["coverage"], 1.0)
        self.assertAlmostEqual(report["macro_gene_auprc"], 1.0)

    def test_underpowered_genes_are_undetermined_not_dropped(self) -> None:
        # The fixture has 2 and 1 positives. At the default threshold neither
        # gene can be assessed, and the macro average must say so rather than
        # quietly averaging whatever happened to be computable.
        report = stage1.score(
            EXAMPLES / "stage1_truth.csv",
            EXAMPLES / "stage1_predictions.csv",
            None, True, [10], min_positives=5,
        )
        self.assertEqual(report["genes_capable"], 0)
        self.assertEqual(report["genes_undetermined"], 2)
        self.assertIsNone(report["macro_gene_auprc"])
        self.assertIsNotNone(report["pooled_auprc"])

    def test_gene_with_no_positives_is_named_not_skipped(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            truth = write(root, "t.csv",
                "gene,variant_id,lfc,lethal\n"
                "G1,p.A1V,-2.0,1\nG1,p.B2C,-0.1,0\n"
                "G2,p.C3D,-0.1,0\nG2,p.D4E,0.1,0")
            predictions = write(root, "p.csv",
                "gene,variant_id,lethal_probability\n"
                "G1,p.A1V,0.9\nG1,p.B2C,0.1\nG2,p.C3D,0.2\nG2,p.D4E,0.1")
            report = stage1.score(truth, predictions, None, True, [10], min_positives=1)
            self.assertIn("G2", report["undetermined_genes"])
            self.assertIn("no positive", report["undetermined_genes"]["G2"]["reason"])
            self.assertEqual(report["genes_capable"], 1)

    def test_stage1_requires_a_preregistered_threshold(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            truth = write(root, "t.csv", "gene,variant_id,lfc\nG,p.A1V,-2.0")
            predictions = write(
                root, "p.csv", "gene,variant_id,lethal_probability\nG,p.A1V,0.9"
            )
            with self.assertRaises(ValueError):
                stage1.score(truth, predictions, None, True, [10])

    def test_stage1_missing_predictions_lower_coverage_not_denominator(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            truth = write(
                root,
                "t.csv",
                "gene,variant_id,lfc,lethal\nG,p.A1V,-2.0,1\nG,p.B2C,-0.1,0",
            )
            predictions = write(
                root, "p.csv", "gene,variant_id,lethal_probability\nG,p.A1V,0.9"
            )
            report = stage1.score(truth, predictions, None, True, [10])
            self.assertEqual(report["fixed_denominator"], 2)
            self.assertEqual(report["predicted_count"], 1)
            self.assertAlmostEqual(report["coverage"], 0.5)

    def test_stage1_rejects_probability_outside_unit_interval(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            truth = write(root, "t.csv", "gene,variant_id,lfc,lethal\nG,p.A1V,-2.0,1")
            predictions = write(
                root, "p.csv", "gene,variant_id,lethal_probability\nG,p.A1V,1.4"
            )
            with self.assertRaises(ValueError):
                stage1.score(truth, predictions, None, True, [10])

    def test_stage2_example(self) -> None:
        report = stage2.score(
            EXAMPLES / "stage2_truth.csv", EXAMPLES / "stage2_predictions.csv"
        )
        self.assertGreater(report["macro_protein_spearman"], 0.9)

    def test_stage3_rejects_labels_outside_the_ontology(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            truth = write(
                root, "t.csv", "variant_id,mechanism_labels\nG:p.A1V,catalytic_loss"
            )
            predictions = write(
                root, "p.csv", "variant_id,mechanism_labels\nG:p.A1V,made_up_label"
            )
            with self.assertRaises(ValueError):
                stage3.score(truth, predictions, stage3.DEFAULT_LABELS, 0.5)

    def test_stage3_macro_f1_ignores_unsupported_classes(self) -> None:
        report = stage3.score(
            EXAMPLES / "stage3_truth.csv",
            EXAMPLES / "stage3_predictions.csv",
            stage3.DEFAULT_LABELS,
            0.5,
        )
        self.assertIsNone(report["per_class"]["altered_ptm"]["f1"])
        self.assertAlmostEqual(report["supported_class_macro_f1"], 1.0)


class TestMolecular(unittest.TestCase):
    def test_primary_metric_is_macro_assay_spearman(self) -> None:
        report = molecular.score(
            EXAMPLES / "molecular_truth.csv",
            EXAMPLES / "molecular_predictions_credits10.csv",
            "lower_is_disrupted",
        )
        self.assertEqual(report["primary_metric"], "macro_assay_spearman")
        self.assertEqual(report["assays_scored"], ["bard1_binding", "e3_ligase"])
        self.assertGreater(report["macro_assay_spearman"], 0.8)

    def test_depleted_and_tolerated_subsets_are_reported(self) -> None:
        report = molecular.score(
            EXAMPLES / "molecular_truth.csv",
            EXAMPLES / "molecular_predictions_credits10.csv",
            "lower_is_disrupted",
        )
        subsets = report["per_assay"]["bard1_binding"]["by_variant_class"]
        self.assertIn("depleted", subsets)
        self.assertIn("tolerated", subsets)

    def test_score_direction_must_be_valid(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            truth = write(
                root,
                "t.csv",
                "variant_id,assay_id,score,score_direction\nG:p.A1V,binding,-1,sideways",
            )
            predictions = write(
                root, "p.csv", "variant_id,assay_id,predicted_score\nG:p.A1V,binding,-1"
            )
            with self.assertRaises(ValueError):
                molecular.score(truth, predictions, "lower_is_disrupted")


class TestCreditCurve(unittest.TestCase):
    def test_run_specification_parsing(self) -> None:
        name, checkpoints = credit_curve.parse_run("adaptive:0=a.csv,10=b.csv")
        self.assertEqual(name, "adaptive")
        self.assertEqual(sorted(checkpoints), [0, 10])

    def test_malformed_run_specification_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            credit_curve.parse_run("adaptive-0=a.csv")

    def test_curve_area_and_gain(self) -> None:
        run = credit_curve.evaluate_run(
            "adaptive",
            {
                0: EXAMPLES / "molecular_predictions_credits0.csv",
                2: EXAMPLES / "molecular_predictions_credits2.csv",
                5: EXAMPLES / "molecular_predictions_credits5.csv",
                10: EXAMPLES / "molecular_predictions_credits10.csv",
            },
            EXAMPLES / "molecular_truth.csv",
            "lower_is_disrupted",
        )
        self.assertEqual(run["final_credits"], 10)
        self.assertIsNotNone(run["credit_curve_area"])
        self.assertGreater(run["gain_over_zero_credits"], 0)

    def test_missing_zero_credit_checkpoint_warns(self) -> None:
        run = credit_curve.evaluate_run(
            "adaptive",
            {10: EXAMPLES / "molecular_predictions_credits10.csv"},
            EXAMPLES / "molecular_truth.csv",
            "lower_is_disrupted",
        )
        self.assertTrue(any("zero-credit" in warning for warning in run["warnings"]))


class TestTraceValidation(unittest.TestCase):
    def _ledger(self, **overrides: object) -> list[dict[str, object]]:
        event = {
            "event_id": "event-1",
            "variant_id": "G:p.A1V",
            "assay_id": "binding",
            "status": "observed",
            "charge": 1,
            "remaining": 9,
            "pre_entry_id": "pre-1",
            "timestamp": "2026-12-01T10:01:00Z",
        }
        event.update(overrides)
        return [event]

    def _notebook(self) -> list[dict[str, object]]:
        return [
            {"entry_id": "pre-1", "phase": "pre", "timestamp": "2026-12-01T10:00:00Z"},
            {
                "entry_id": "post-1",
                "phase": "post",
                "timestamp": "2026-12-01T10:02:00Z",
                "result_event_id": "event-1",
            },
        ]

    def test_valid_trace(self) -> None:
        report = validate_trace.validate(self._ledger(), self._notebook(), 10)
        self.assertTrue(report["valid"])
        self.assertEqual(report["spent"], 1)

    def test_charge_without_preregistration_fails(self) -> None:
        report = validate_trace.validate(
            self._ledger(pre_entry_id="missing"), self._notebook(), 10
        )
        self.assertFalse(report["valid"])

    def test_charge_without_post_update_fails(self) -> None:
        notebook = [entry for entry in self._notebook() if entry["phase"] == "pre"]
        report = validate_trace.validate(self._ledger(), notebook, 10)
        self.assertFalse(report["valid"])

    def test_budget_overspend_fails(self) -> None:
        ledger = []
        notebook = []
        for index in range(3):
            ledger.append(
                {
                    "event_id": f"event-{index}",
                    "variant_id": f"G:p.A{index}V",
                    "assay_id": "binding",
                    "status": "observed",
                    "charge": 1,
                    "pre_entry_id": f"pre-{index}",
                    "timestamp": f"2026-12-01T10:0{index}:30Z",
                }
            )
            notebook.append(
                {
                    "entry_id": f"pre-{index}",
                    "phase": "pre",
                    "timestamp": f"2026-12-01T10:0{index}:00Z",
                }
            )
            notebook.append(
                {
                    "entry_id": f"post-{index}",
                    "phase": "post",
                    "result_event_id": f"event-{index}",
                    "timestamp": f"2026-12-01T10:0{index}:40Z",
                }
            )
        report = validate_trace.validate(ledger, notebook, 2)
        self.assertFalse(report["valid"])
        self.assertTrue(any("exceeding budget" in error for error in report["errors"]))

    def test_sealed_pair_query_fails(self) -> None:
        report = validate_trace.validate(
            self._ledger(),
            self._notebook(),
            10,
            {("G:p.A1V", "binding")},
        )
        self.assertFalse(report["valid"])
        self.assertTrue(any("sealed" in error for error in report["errors"]))

    def test_uncharged_status_must_not_be_charged(self) -> None:
        report = validate_trace.validate(
            self._ledger(status="withheld"), self._notebook(), 10
        )
        self.assertFalse(report["valid"])


if __name__ == "__main__":
    unittest.main()
