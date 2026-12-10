"""The source discriminator must never let a confidence number travel without its direction.

WHY (D-564). A predicted model and an experimental structure put a number in the same column of the
same file format, pointing opposite ways: an AlphaFold B-factor column holds pLDDT (higher is better,
0-100), an experimental one holds a temperature factor in square angstroms (lower is better). A naive
`>= 70` gate therefore rejects every well-resolved experimental residue - the open item measured 0 of
18 passing. These tests exist so that failure cannot be reintroduced by a caller who sees a bare number.
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "harness"))
import annotate_structure_source as A


def test_every_confidence_value_carries_a_direction():
    rows = A.build()
    bare = [r for r in rows if r["confidence_value"] and not r["confidence_better"]]
    assert not bare, f"{len(bare)} rows carry a confidence number with no direction attached"


def test_the_two_scales_point_opposite_ways():
    """If this ever reads the same way for both, the trap is back."""
    assert A.SCALES["pLDDT"]["better"] == "higher"
    assert A.SCALES["b_factor"]["better"] == "lower"
    assert A.SCALES["pLDDT"]["better"] != A.SCALES["b_factor"]["better"]


def test_an_alphafold_entry_is_never_called_experimental():
    rows = A.build()
    wrong = [r for r in rows
             if r["structure_entry"].startswith("AF-") and r["structure_source"] == "experimental"]
    assert not wrong, "a predicted model was labelled experimental"


def test_a_predicted_row_is_never_given_the_b_factor_scale():
    rows = A.build()
    wrong = [r for r in rows if r["structure_source"] == "predicted" and r["confidence_kind"] != "pLDDT"]
    assert not wrong, f"{len(wrong)} predicted rows carry something other than a pLDDT scale"


def test_the_discriminator_would_actually_recognise_an_experimental_row():
    """Mutation test. The experimental branch is unreachable from today's data, so prove it works.

    Without this, the three tests above would pass on a discriminator that simply cannot see an
    experimental structure at all - which is the shape of defect D-561 and D-562 were both instances
    of: a check that cannot represent the thing it is supposed to catch.
    """
    row = {"gene": "NF1", "position": "1700", "ref_aa": "K", "alphafold_entry": "6OB3",
           "b_factor": "18.4", "plddt": "", "phi_deg": "-61.0"}
    got = A.classify(row)
    assert got["structure_source"] == "experimental"
    assert got["confidence_kind"] == "b_factor"
    assert got["confidence_better"] == "lower"
    assert got["usable_for_angles"] == "True"


def test_a_row_with_no_structure_claims_nothing():
    got = A.classify({"gene": "NF1", "position": "2000", "ref_aa": "A",
                      "alphafold_entry": "", "plddt": "", "phi_deg": ""})
    assert got["structure_source"] == "none"
    assert got["confidence_kind"] == ""
    assert got["confidence_better"] == ""
