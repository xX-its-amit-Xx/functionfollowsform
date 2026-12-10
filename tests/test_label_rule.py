"""The validation box's documented label rule must reproduce the counts its own spec publishes.

WHY (D-551). D-324 found two `tolerated` rules in this project: the box's `private/HIDDEN.md` states a
three-clause rule, and `harness/build_val_box.py` uses a recovered `TOLERATED_BAND = -0.31`. The item
has stood for weeks with the rebuild left to Amit, because it changes the box this session developed
against - but nobody had run the documented rule end to end against the spec's own numbers. It does
reproduce them, exactly, which settles which of the two is the odd one out.

These tests keep that settled. They are skipped when the box's private data is absent, because
`private/` is outside git by design and a successor cloning the repo will not have it - a test that
fails for a missing-by-design file teaches its reader to ignore failures.
"""
import os
import sys
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "harness"))
BOX = os.path.join("starter", "sandboxes", "ffff-val")
PRIV = os.path.join(ROOT, BOX, "private")
pytestmark = pytest.mark.skipif(
    not os.path.exists(os.path.join(PRIV, "lfc_by_guide.csv")),
    reason="the box's private/ data is outside git by design; nothing to check without it")

# The builder's shortfall, measured at D-551. A ratchet in BOTH directions: if it moves, either the
# builder changed or the data did, and both are things to look at rather than absorb.
BUILDER_TOLERATED_SHORTFALL = 74


def _counts():
    import check_label_rule as C
    cut, stated = C.stated(BOX)
    rows = C.read(BOX, "lfc.csv")
    import collections
    guides = collections.defaultdict(list)
    for g in C.read(BOX, "lfc_by_guide.csv"):
        guides[(g["gene"], g["position"], g["ref_aa"], g["alt_aa"])].append(float(g["lfc"]))
    doc, bld = collections.Counter(), collections.Counter()
    for r in rows:
        key = (r["gene"], r["position"], r["ref_aa"], r["alt_aa"])
        lfc, n, gl = float(r["lfc"]), int(r["n_guides"]), guides.get(
            (r["gene"], r["position"], r["ref_aa"], r["alt_aa"]), [])
        doc["fatal" if lfc < cut else
            "tolerated" if len(gl) >= 2 and all(v >= cut for v in gl) else "undetermined"] += 1
        bld["fatal" if lfc < cut else
            "tolerated" if n >= 2 and lfc >= C.BUILDER_BAND else "undetermined"] += 1
    return cut, stated, doc, bld


def test_the_documented_rule_reproduces_the_boxs_own_counts():
    cut, (f, t, u), doc, _bld = _counts()
    assert (doc["fatal"], doc["tolerated"], doc["undetermined"]) == (f, t, u), (
        f"the spec publishes {f}/{t}/{u} and its own stated rule gives "
        f"{doc['fatal']}/{doc['tolerated']}/{doc['undetermined']} - one of the two is wrong")


def test_the_builders_shortfall_is_the_measured_one():
    _cut, _stated, doc, bld = _counts()
    short = doc["tolerated"] - bld["tolerated"]
    assert short == BUILDER_TOLERATED_SHORTFALL, (
        f"the builder's tolerated pool is short by {short}, not the {BUILDER_TOLERATED_SHORTFALL} "
        f"measured at D-551. Either the builder's rule changed or the data did.")


def test_every_disagreement_runs_the_same_way():
    """D-324's direction claim, asserted rather than trusted: the builder is STRICTER, never looser."""
    import check_label_rule as C
    import collections
    cut, _stated = C.stated(BOX)
    rows = C.read(BOX, "lfc.csv")
    guides = collections.defaultdict(list)
    for g in C.read(BOX, "lfc_by_guide.csv"):
        guides[(g["gene"], g["position"], g["ref_aa"], g["alt_aa"])].append(float(g["lfc"]))
    for r in rows:
        key = (r["gene"], r["position"], r["ref_aa"], r["alt_aa"])
        lfc, n, gl = float(r["lfc"]), int(r["n_guides"]), guides.get(key, [])
        d = ("fatal" if lfc < cut else
             "tolerated" if len(gl) >= 2 and all(v >= cut for v in gl) else "undetermined")
        b = ("fatal" if lfc < cut else
             "tolerated" if n >= 2 and lfc >= C.BUILDER_BAND else "undetermined")
        if d != b:
            assert (d, b) == ("tolerated", "undetermined"), (
                f"{key} is {d} documented and {b} in the builder - a disagreement in the other "
                f"direction would mean the builder is LOOSER than the spec somewhere")
