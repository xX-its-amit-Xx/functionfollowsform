"""Tests for cell-line context scoring and the mechanism judge."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "evaluation"))

import cell_context  # noqa: E402
import mechanism_judge as judge  # noqa: E402

EXAMPLES = ROOT / "examples"


class TestContextClassification(unittest.TestCase):
    def test_all_screens_depleted_is_pan(self) -> None:
        self.assertEqual(cell_context.classify([1, 1, 1]), cell_context.PAN)

    def test_no_screen_depleted_is_never(self) -> None:
        self.assertEqual(cell_context.classify([0, 0, 0]), cell_context.NEVER)

    def test_partial_is_context_dependent(self) -> None:
        self.assertEqual(cell_context.classify([1, 0, 0]), cell_context.CONTEXT)
        self.assertEqual(cell_context.classify([1, 1, 0]), cell_context.CONTEXT)

    def test_single_screen_is_never_context_dependent(self) -> None:
        # With one screen there is no disagreement to detect.
        self.assertEqual(cell_context.classify([1]), cell_context.PAN)


class TestCellContextScoring(unittest.TestCase):
    def test_example_scores_all_three_classes(self) -> None:
        report = cell_context.score(
            EXAMPLES / "cell_context_truth.csv",
            EXAMPLES / "cell_context_predictions.csv",
            None, 1.0,
        )
        for name in cell_context.CLASSES:
            self.assertEqual(report["per_context_class"][name]["support"], 1, name)
        self.assertAlmostEqual(report["context_class_macro_f1"], 1.0)

    def test_worst_screen_is_reported_not_just_the_mean(self) -> None:
        report = cell_context.score(
            EXAMPLES / "cell_context_truth.csv",
            EXAMPLES / "cell_context_predictions.csv",
            None, 1.0,
        )
        self.assertLessEqual(
            report["worst_screen_spearman"], report["macro_screen_spearman"]
        )
        self.assertIsNotNone(report["screen_spearman_range"])

    def test_unexpressed_screen_is_flagged(self) -> None:
        report = cell_context.score(
            EXAMPLES / "cell_context_truth.csv",
            EXAMPLES / "cell_context_predictions.csv",
            EXAMPLES / "expression.csv", 1.0,
        )
        self.assertIn("OVCAR8_BE3", report["screens_not_expressing_target"])
        self.assertNotIn("A375_BE3", report["screens_not_expressing_target"])

    def test_no_expression_table_means_no_flags(self) -> None:
        report = cell_context.score(
            EXAMPLES / "cell_context_truth.csv",
            EXAMPLES / "cell_context_predictions.csv",
            None, 1.0,
        )
        self.assertEqual(report["screens_not_expressing_target"], [])

    def test_editor_is_kept_distinct_from_cell_line(self) -> None:
        report = cell_context.score(
            EXAMPLES / "cell_context_truth.csv",
            EXAMPLES / "cell_context_predictions.csv",
            None, 1.0,
        )
        for entry in report["per_screen"].values():
            self.assertIn("editor", entry)
            self.assertIn("cell_line", entry)


class TestMechanismJudgePrompt(unittest.TestCase):
    def _claim(self) -> dict:
        return json.loads((EXAMPLES / "mechanism_claims.json").read_text())[0]

    def test_prompt_contains_claim_and_evidence(self) -> None:
        prompt = judge.build_prompt(self._claim())
        self.assertIn("GENE1:p.A10V", prompt["user"])
        self.assertIn("anchor_3", prompt["user"])

    def test_prompt_instructs_against_using_own_knowledge(self) -> None:
        prompt = judge.build_prompt(self._claim())
        self.assertIn("Do NOT", prompt["system"])
        self.assertIn("own knowledge", prompt["system"])

    def test_prompt_withholds_sealed_values(self) -> None:
        prompt = judge.build_prompt(self._claim())
        self.assertIn("do not have access to the held-out", prompt["system"].lower())

    def test_claim_without_text_is_rejected(self) -> None:
        with self.assertRaises(judge.JudgeError):
            judge.build_prompt({"variant_id": "X:p.A1V"})


class TestMechanismJudgeValidation(unittest.TestCase):
    def _judgment(self, score: int = 2) -> dict:
        return {
            "criteria": {
                name: {"score": score, "rationale": "because of event_1",
                       "evidence_ids": ["event_1"]}
                for name in judge.CRITERIA
            },
            "flags": [],
        }

    def test_valid_judgment_totals(self) -> None:
        result = judge.validate_judgment(self._judgment(2))
        self.assertEqual(result["total"], 8)
        self.assertEqual(result["maximum"], 8)

    def test_out_of_range_score_is_rejected(self) -> None:
        bad = self._judgment()
        bad["criteria"]["calibration"]["score"] = 3
        with self.assertRaises(judge.JudgeError):
            judge.validate_judgment(bad)

    def test_empty_rationale_is_rejected(self) -> None:
        bad = self._judgment()
        bad["criteria"]["alternatives"]["rationale"] = "   "
        with self.assertRaises(judge.JudgeError):
            judge.validate_judgment(bad)

    def test_missing_criterion_is_rejected(self) -> None:
        bad = self._judgment()
        del bad["criteria"]["calibration"]
        with self.assertRaises(judge.JudgeError):
            judge.validate_judgment(bad)

    def test_aggregate_counts_flags(self) -> None:
        first = judge.validate_judgment(self._judgment(2))
        second = judge.validate_judgment(self._judgment(0))
        second["flags"] = ["unsupported_causal_claim"]
        report = judge.aggregate([first, second])
        self.assertEqual(report["claims_judged"], 2)
        self.assertAlmostEqual(report["mean_total"], 4.0)
        self.assertEqual(report["flags"]["unsupported_causal_claim"], 1)

    def test_aggregate_handles_no_claims(self) -> None:
        self.assertEqual(judge.aggregate([])["claims_judged"], 0)
