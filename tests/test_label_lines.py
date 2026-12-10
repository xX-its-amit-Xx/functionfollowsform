"""Our scorers must restrict to the box's declared label lines by CONSTRUCTION, not by memory.

WHY (D-553, closing D-319). The box declares `label_cell_lines` in `public.json`. Until this tick no
scorer read that declaration: the three names were literals in the harness, and `label_cell_lines`
was read by exactly one file in the repository, where it is written rather than consumed. The
restriction was correct and unchecked - so a change to the box would have left every scorer quietly
using the old three.

These tests do not change what runs. They make the literals unable to diverge from the box in silence.
"""
import os
import re
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "harness"))
HARNESS = os.path.join(ROOT, "harness")
BOX_PUBLIC = os.path.join(ROOT, "starter", "sandboxes", "ffff-val", "public.json")
pytestmark = pytest.mark.skipif(
    not os.path.exists(BOX_PUBLIC),
    reason="the box tree is not present; nothing to check its declaration against")


def _declared():
    import label_lines
    return label_lines.declared()


def test_the_box_declares_both_lists():
    label, alll = _declared()
    assert len(label) >= 1 and len(alll) > len(label), (
        f"label lines {label} and all lines {alll} - the box must declare both, with at least one "
        f"line outside the label, or the non-label purchases it sells make no sense")


def test_every_hard_coded_label_tuple_matches_the_box():
    """`LABEL_LINES = (...)` anywhere in the harness must equal what the box declares."""
    label, _allluk = _declared()
    found = 0
    for name in sorted(os.listdir(HARNESS)):
        if not name.endswith(".py"):
            continue
        src = open(os.path.join(HARNESS, name), encoding="utf-8").read()
        for m in re.finditer(r"^LABEL_LINES\s*=\s*\(([^)]*)\)", src, re.M):
            got = tuple(re.findall(r'"([^"]+)"', m.group(1)))
            found += 1
            assert got == label, (
                f"{name} hard-codes LABEL_LINES={got} but the box declares {label}")
    assert found >= 2, (
        f"only {found} hard-coded LABEL_LINES tuples found in the harness - if they were removed in "
        f"favour of reading the box, delete this test rather than leaving it passing vacuously")


def test_the_single_line_default_is_a_label_line():
    label, _ = _declared()
    src = open(os.path.join(HARNESS, "score_skills_on_val.py"), encoding="utf-8").read()
    m = re.search(r'^DEFAULT_CELL_LINE\s*=\s*"([^"]+)"', src, re.M)
    assert m, "score_skills_on_val.py no longer declares DEFAULT_CELL_LINE"
    assert m.group(1) in label, (
        f"the scorer's single-line default is {m.group(1)!r}, which the box does not list as a label "
        f"line {label} - that is a score computed outside the label")


def test_no_scorer_treats_a_non_label_line_as_a_label_line():
    """The two lines outside the label are the ones the box sells for generality. A scorer that put
    one in its label tuple would be scoring against something the label was never defined on - and
    the box's own price list once claimed those lines say nothing about the answer, which D-078
    measured as false. Either way they must not leak into a label set."""
    import label_lines
    outside = label_lines.non_label()
    assert outside, "the box declares no non-label lines, so this check has nothing to protect"
    for name in sorted(os.listdir(HARNESS)):
        if not name.endswith(".py"):
            continue
        src = open(os.path.join(HARNESS, name), encoding="utf-8").read()
        for m in re.finditer(r"^LABEL_LINES\s*=\s*\(([^)]*)\)", src, re.M):
            got = set(re.findall(r'"([^"]+)"', m.group(1)))
            leaked = sorted(got & set(outside))
            assert not leaked, f"{name}'s LABEL_LINES includes non-label line(s) {leaked}"
