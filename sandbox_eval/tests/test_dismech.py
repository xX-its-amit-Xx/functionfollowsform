"""Tests for DisMech prior extraction and the consistency check."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ingest"))

import dismech_priors as dm  # noqa: E402

EXAMPLES = ROOT / "examples"


class TestMechanismNormalisation(unittest.TestCase):
    def test_loss_of_function_variants_of_phrasing(self) -> None:
        for text in ("loss of function", "Loss-of-Function", "LOF", "haploinsufficiency"):
            self.assertEqual(dm.normalise_mechanism(text)[0], "loss_of_function")

    def test_binding_maps_to_interaction_loss(self) -> None:
        self.assertEqual(
            dm.normalise_mechanism("BARD1 heterodimer binding is required")[0],
            "interaction_loss",
        )

    def test_instability_maps_to_destabilisation(self) -> None:
        self.assertEqual(
            dm.normalise_mechanism("protein instability reduces abundance")[0],
            "destabilisation",
        )

    def test_unrecognised_text_is_unmapped_not_guessed(self) -> None:
        self.assertEqual(dm.normalise_mechanism("some novel pathway")[0], "unmapped")

    def test_raw_text_is_preserved(self) -> None:
        _, raw = dm.normalise_mechanism("  Loss of function in repair  ")
        self.assertEqual(raw, "Loss of function in repair")


class TestExtraction(unittest.TestCase):
    def test_example_export_yields_gene_priors(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "priors.csv"
            manifest = dm.build(EXAMPLES / "dismech_export.json", output, None)
            self.assertIn("BRCA1", manifest["genes"])
            self.assertIn("GCK", manifest["genes"])
            self.assertFalse(manifest["usable_as_ground_truth"])
            # This export names no alleles, so every row is gene-level.
            self.assertEqual(manifest["variant_level_rows"], 0)
            self.assertGreater(manifest["gene_level_rows"], 0)

    def test_gene_filter(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "priors.csv"
            manifest = dm.build(EXAMPLES / "dismech_export.json", output, {"GCK"})
            self.assertEqual(manifest["genes"], ["GCK"])

    def test_every_row_is_marked_not_ground_truth(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "priors.csv"
            dm.build(EXAMPLES / "dismech_export.json", output, None)
            import csv
            with output.open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            for row in rows:
                self.assertEqual(row["usable_as_ground_truth"], "false")
                self.assertEqual(row["evidence_class"], "ai_curated_literature")

    def test_filename_claiming_truth_is_refused(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            for name in ("mechanism_truth.csv", "gold_labels.csv", "brca1_labels.csv"):
                with self.assertRaises(dm.PriorsError):
                    dm.build(EXAMPLES / "dismech_export.json", Path(directory) / name, None)

    def test_empty_export_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "empty.json"
            source.write_text("[]", encoding="utf-8")
            with self.assertRaises(dm.PriorsError):
                dm.build(source, root / "priors.csv", None)

    def test_kgx_shape_is_recognised(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "kgx.json"
            source.write_text(json.dumps({
                "nodes": [
                    {"id": "HGNC:1100", "name": "BRCA1", "category": "biolink:Gene"},
                    {"id": "MONDO:1", "name": "a disease", "category": "biolink:Disease"},
                ],
                "edges": [{
                    "subject": "HGNC:1100", "object": "MONDO:1",
                    "predicate": "loss of function",
                    "publications": ["PMID:1"],
                }],
            }), encoding="utf-8")
            manifest = dm.build(source, root / "priors.csv", None)
            self.assertEqual(manifest["input_shape"], "kgx")
            self.assertEqual(manifest["genes"], ["BRCA1"])


class TestConsistency(unittest.TestCase):
    def _priors(self, directory: Path) -> Path:
        output = directory / "priors.csv"
        dm.build(EXAMPLES / "dismech_export.json", output, None)
        return output

    def test_contradiction_is_flagged(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            report = dm.check_consistency(
                self._priors(root), EXAMPLES / "dismech_claims.json"
            )
            flagged = {flag["variant_id"] for flag in report["flags"]}
            self.assertIn("GCK:p.A188T", flagged)

    def test_compatible_claim_is_not_flagged(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            report = dm.check_consistency(
                self._priors(root), EXAMPLES / "dismech_claims.json"
            )
            flagged = {flag["variant_id"] for flag in report["flags"]}
            self.assertNotIn("GCK:p.E300K", flagged)
            self.assertNotIn("BRCA1:p.C61G", flagged)

    def test_gene_without_a_prior_is_counted_not_flagged(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            report = dm.check_consistency(
                self._priors(root), EXAMPLES / "dismech_claims.json"
            )
            # NUDT15 has no prior in the fixture.
            self.assertEqual(report["claims_without_a_prior"], 1)
            flagged = {flag["variant_id"] for flag in report["flags"]}
            self.assertNotIn("NUDT15:p.R139C", flagged)

    def test_report_says_flags_are_not_scored(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            report = dm.check_consistency(
                self._priors(root), EXAMPLES / "dismech_claims.json"
            )
            self.assertIn("Do not subtract marks", report["interpretation"])


class TestVariantLevelExtraction(unittest.TestCase):
    def test_three_letter_code_is_normalised(self) -> None:
        self.assertEqual(dm.find_variants("p.Arg252Trp"), ["p.R252W"])

    def test_one_letter_code_is_kept(self) -> None:
        self.assertEqual(dm.find_variants("p.R252W"), ["p.R252W"])

    def test_parenthesised_form(self) -> None:
        self.assertEqual(dm.find_variants("p.(Gly444Arg)"), ["p.G444R"])

    def test_several_variants_in_one_sentence(self) -> None:
        found = dm.find_variants("p.Arg252Trp and p.Arg190Trp are both common")
        self.assertEqual(found, ["p.R252W", "p.R190W"])

    def test_duplicates_are_collapsed(self) -> None:
        self.assertEqual(dm.find_variants("p.R252W, again p.Arg252Trp"), ["p.R252W"])

    def test_text_without_a_variant(self) -> None:
        self.assertEqual(dm.find_variants("loss of function in repair"), [])

    def test_cmt2z_yields_a_variant_level_row(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "priors.csv"
            manifest = dm.build(EXAMPLES / "dismech_cmt2z.json", output, None)
            self.assertIn("MORC2:p.R252W", manifest["variants_named"])
            self.assertEqual(manifest["variant_level_rows"], 1)
            self.assertEqual(manifest["gene_level_rows"], 1)

    def test_variant_level_rows_are_still_not_ground_truth(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "priors.csv"
            dm.build(EXAMPLES / "dismech_cmt2z.json", output, None)
            import csv
            with output.open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            for row in rows:
                self.assertEqual(row["usable_as_ground_truth"], "false")

    def test_variant_prior_takes_precedence_over_gene_prior(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            priors = root / "priors.csv"
            dm.build(EXAMPLES / "dismech_cmt2z.json", priors, None)
            claims = root / "claims.json"
            claims.write_text(json.dumps([
                {"variant_id": "MORC2:p.R252W", "mechanism": "destabilisation"},
            ]), encoding="utf-8")
            report = dm.check_consistency(priors, claims)
            self.assertEqual(len(report["flags"]), 1)
            self.assertEqual(report["flags"][0]["prior_scope"], "variant_level")
