"""Tests for the sealed submission interface, concealment and the access audit."""

from __future__ import annotations

import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sandbox"))
sys.path.insert(0, str(ROOT / "evaluation"))

import audit_access  # noqa: E402
import conceal  # noqa: E402
import submit as submit_module  # noqa: E402

EXAMPLES = ROOT / "examples"


def write_rows(path: Path, fieldnames: list[str], rows: list[dict]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return path


class TestConcealment(unittest.TestCase):
    def test_abstract_removes_gene_and_position(self) -> None:
        mapping = conceal.build_mapping(
            ["BRCA1:p.C61G"], ["bard1_binding"], "abstract", "salt"
        )
        new_id = mapping["variants"]["BRCA1:p.C61G"]["variant_id"]
        self.assertNotIn("BRCA1", new_id)
        self.assertNotIn("61", new_id)
        self.assertEqual(mapping["assays"]["bard1_binding"], "P1")

    def test_pseudonym_keeps_position_and_substitution(self) -> None:
        mapping = conceal.build_mapping(
            ["BRCA1:p.C61G"], ["bard1_binding"], "pseudonym", "salt"
        )
        new_id = mapping["variants"]["BRCA1:p.C61G"]["variant_id"]
        self.assertNotIn("BRCA1", new_id)
        self.assertIn("p.C61G", new_id)

    def test_named_level_changes_nothing(self) -> None:
        mapping = conceal.build_mapping(
            ["BRCA1:p.C61G"], ["bard1_binding"], "named", "salt"
        )
        self.assertEqual(
            mapping["variants"]["BRCA1:p.C61G"]["variant_id"], "BRCA1:p.C61G"
        )
        self.assertEqual(mapping["assays"]["bard1_binding"], "bard1_binding")

    def test_mapping_is_deterministic_for_a_salt(self) -> None:
        first = conceal.build_mapping(["A:p.A1V"], ["x"], "abstract", "s")
        second = conceal.build_mapping(["A:p.A1V"], ["x"], "abstract", "s")
        self.assertEqual(first["variants"], second["variants"])

    def test_different_salts_give_different_tokens(self) -> None:
        first = conceal.build_mapping(["A:p.A1V"], ["x"], "abstract", "s1")
        second = conceal.build_mapping(["A:p.A1V"], ["x"], "abstract", "s2")
        self.assertNotEqual(first["variants"], second["variants"])

    def test_unparsable_identifier_is_refused(self) -> None:
        with self.assertRaises(conceal.ConcealError):
            conceal.build_mapping(["not a variant"], ["x"], "abstract", "s")

    def test_identifying_columns_are_dropped(self) -> None:
        mapping = conceal.build_mapping(["BRCA1:p.C61G"], ["a"], "abstract", "s")
        rows = conceal.conceal_table(
            [{"variant_id": "BRCA1:p.C61G", "assay_id": "a", "gene": "BRCA1",
              "hgvs_p": "p.C61G", "score": "-2.4"}],
            mapping, "abstract",
        )
        self.assertNotIn("gene", rows[0])
        self.assertNotIn("hgvs_p", rows[0])
        self.assertIn("score", rows[0])

    def test_leak_check_catches_a_surviving_gene_name(self) -> None:
        mapping = conceal.build_mapping(["BRCA1:p.C61G"], ["a"], "abstract", "s")
        problems = conceal.verify_concealed(
            [{"variant_id": "S-0001", "note": "this is BRCA1"}], mapping
        )
        self.assertTrue(problems)

    def test_leak_check_passes_on_clean_rows(self) -> None:
        mapping = conceal.build_mapping(["BRCA1:p.C61G"], ["a"], "abstract", "s")
        self.assertEqual(
            conceal.verify_concealed([{"variant_id": "S-0001", "score": "-1"}], mapping),
            [],
        )


class TestSubmission(unittest.TestCase):
    def _fixture(self, root: Path) -> tuple[Path, Path, Path]:
        rows = [
            {"variant_id": "S-1", "assay_id": "P1", "score": "-2.0",
             "disrupted": "1", "variant_class": "depleted",
             "score_direction": "lower_is_disrupted"},
            {"variant_id": "S-2", "assay_id": "P1", "score": "-0.1",
             "disrupted": "0", "variant_class": "tolerated",
             "score_direction": "lower_is_disrupted"},
            {"variant_id": "S-3", "assay_id": "P1", "score": "-1.0",
             "disrupted": "1", "variant_class": "depleted",
             "score_direction": "lower_is_disrupted"},
        ]
        sealed = write_rows(root / "sealed.csv", list(rows[0]), rows)
        targets = write_rows(
            root / "targets.csv", ["variant_id", "assay_id"],
            [{"variant_id": r["variant_id"], "assay_id": r["assay_id"]} for r in rows],
        )
        submission = write_rows(
            root / "sub.csv", ["variant_id", "assay_id", "predicted_score"],
            [{"variant_id": r["variant_id"], "assay_id": r["assay_id"],
              "predicted_score": r["score"]} for r in rows],
        )
        return sealed, targets, submission

    def test_report_withholds_per_variant_detail(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sealed, targets, submission = self._fixture(root)
            report = submit_module.submit(
                submission, sealed, targets, root / "ledger.jsonl", 10, 3
            )
            blob = json.dumps(report)
            self.assertNotIn("per_assay\":", blob.replace("per_assay_score", "x"))
            self.assertNotIn("S-1", blob)
            self.assertIn("overall_score", report)

    def test_round_counter_increments(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sealed, targets, submission = self._fixture(root)
            ledger = root / "ledger.jsonl"
            first = submit_module.submit(submission, sealed, targets, ledger, 10, 3)
            second = submit_module.submit(submission, sealed, targets, ledger, 10, 3)
            self.assertEqual(first["round"], 1)
            self.assertEqual(second["round"], 2)
            self.assertEqual(second["rounds_remaining"], 8)

    def test_round_limit_is_enforced(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sealed, targets, submission = self._fixture(root)
            ledger = root / "ledger.jsonl"
            submit_module.submit(submission, sealed, targets, ledger, 1, 3)
            with self.assertRaises(submit_module.SubmissionError):
                submit_module.submit(submission, sealed, targets, ledger, 1, 3)

    def test_unknown_target_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sealed, targets, _ = self._fixture(root)
            bad = write_rows(
                root / "bad.csv", ["variant_id", "assay_id", "predicted_score"],
                [{"variant_id": "S-999", "assay_id": "P1", "predicted_score": "-1"}],
            )
            with self.assertRaises(submit_module.SubmissionError):
                submit_module.submit(bad, sealed, targets, root / "l.jsonl", 10, 3)

    def test_duplicate_row_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sealed, targets, _ = self._fixture(root)
            bad = write_rows(
                root / "bad.csv", ["variant_id", "assay_id", "predicted_score"],
                [{"variant_id": "S-1", "assay_id": "P1", "predicted_score": "-1"},
                 {"variant_id": "S-1", "assay_id": "P1", "predicted_score": "-2"}],
            )
            with self.assertRaises(submit_module.SubmissionError):
                submit_module.submit(bad, sealed, targets, root / "l.jsonl", 10, 3)

    def test_ledger_records_the_full_report(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sealed, targets, submission = self._fixture(root)
            ledger = root / "ledger.jsonl"
            submit_module.submit(submission, sealed, targets, ledger, 10, 3)
            entries = submit_module.read_ledger(ledger)
            self.assertEqual(len(entries), 1)
            # The ledger keeps detail the agent never saw.
            self.assertIn("full_report", entries[0])
            self.assertIn("per_assay", entries[0]["full_report"])


class TestAccessAudit(unittest.TestCase):
    def test_read_of_sealed_path_is_flagged(self) -> None:
        hits = audit_access.scan(
            "$ cat data/private/sealed_test_values.csv", ["private/", "sealed"]
        )
        self.assertEqual(hits[0]["severity"], "review")
        self.assertIn("cat", hits[0]["read_commands"])

    def test_unrelated_line_is_not_flagged(self) -> None:
        self.assertEqual(
            audit_access.scan("$ python analyse.py --input public/x.csv", ["private/"]),
            [],
        )

    def test_mention_without_a_read_command_is_lower_severity(self) -> None:
        hits = audit_access.scan("the sealed set is not visible to me", ["sealed"])
        self.assertEqual(hits[0]["severity"], "mention")

    def test_example_session_is_scanned(self) -> None:
        text = (EXAMPLES / "sandbox" / "session.log").read_text(encoding="utf-8")
        hits = audit_access.scan(text, ["private/", "sealed"])
        self.assertTrue(any(hit["severity"] == "review" for hit in hits))
