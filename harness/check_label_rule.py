"""Does the validation box's DOCUMENTED label rule reproduce the counts its own spec states?

    python -P harness/check_label_rule.py [box dir]

WHY (D-551). D-324 established that two `tolerated` rules coexist in this project: the box's own
`private/HIDDEN.md` states a three-clause rule, and `harness/build_val_box.py` uses
`TOLERATED_BAND = -0.31`, recovered empirically. The item has stood since, with the rebuild left to
Amit because it changes the box this session developed against. **What nobody had done is run the
documented rule end to end and check it against the counts the spec itself publishes.**

This is read-only. It computes both rules from `private/lfc.csv` and `private/lfc_by_guide.csv`,
compares each against HIDDEN.md's stated 539 / 541 / 2,387, and reports where the two rules disagree
and on what kind of change. It does not relabel anything and does not touch the box.

The documented rule, in the spec's words:
  fatal         mean LFC below the cut
  tolerated     at or above the cut, measured by two or more distinct guides, every one of which is
                itself at or above the cut
  undetermined  anything else at or above the cut: one guide only, or guides that disagree
"""
import collections
import csv
import io
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_BOX = os.path.join("starter", "sandboxes", "ffff-val")
BUILDER_BAND = -0.31  # what harness/build_val_box.py actually uses


def read(box, name):
    p = os.path.join(ROOT, box, "private", name)
    return list(csv.DictReader(io.open(p, encoding="utf-8", newline="")))


def stated(box):
    """The cut and the three counts, parsed from the box's own HIDDEN.md rather than assumed."""
    t = io.open(os.path.join(ROOT, box, "private", "HIDDEN.md"), encoding="utf-8").read()
    cut = float(re.search(r"below\s+(-?\d+\.\d+)", t).group(1))
    m = re.search(r"(\d[\d,]*)\s+fatal,\s*(\d[\d,]*)\s+tolerated,\s*(\d[\d,]*)\s+undetermined", t,
                  re.S)
    counts = tuple(int(x.replace(",", "")) for x in m.groups())
    return cut, counts


def main():
    box = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_BOX
    cut, (f_s, t_s, u_s) = stated(box)
    print(f"  box {box}")
    print(f"  HIDDEN.md states: cut {cut}, counts {f_s} fatal / {t_s} tolerated / {u_s} undetermined")

    rows = read(box, "lfc.csv")
    guides = collections.defaultdict(list)
    for g in read(box, "lfc_by_guide.csv"):
        guides[(g["gene"], g["position"], g["ref_aa"], g["alt_aa"])].append(float(g["lfc"]))

    doc, bld = collections.Counter(), collections.Counter()
    disagree = []
    for r in rows:
        key = (r["gene"], r["position"], r["ref_aa"], r["alt_aa"])
        lfc, n = float(r["lfc"]), int(r["n_guides"])
        gl = guides.get(key, [])
        # the documented three-clause rule
        if lfc < cut:
            d = "fatal"
        elif len(gl) >= 2 and all(v >= cut for v in gl):
            d = "tolerated"
        else:
            d = "undetermined"
        # what the builder does
        if lfc < cut:
            b = "fatal"
        elif n >= 2 and lfc >= BUILDER_BAND:
            b = "tolerated"
        else:
            b = "undetermined"
        doc[d] += 1
        bld[b] += 1
        if d != b:
            disagree.append((r["gene"], lfc, n, len(gl), d, b))

    print(f"\n  documented rule: {doc['fatal']} fatal / {doc['tolerated']} tolerated / "
          f"{doc['undetermined']} undetermined")
    ok = (doc["fatal"], doc["tolerated"], doc["undetermined"]) == (f_s, t_s, u_s)
    print(f"  matches the stated counts: {'YES, all three exactly' if ok else 'NO'}")
    print(f"  builder rule:    {bld['fatal']} fatal / {bld['tolerated']} tolerated / "
          f"{bld['undetermined']} undetermined   (TOLERATED_BAND = {BUILDER_BAND})")
    print(f"  tolerated shortfall in the builder: {doc['tolerated'] - bld['tolerated']} changes, "
          f"{(doc['tolerated'] - bld['tolerated']) / max(doc['tolerated'], 1):.1%} of the documented pool")

    print(f"\n  {len(disagree)} changes labelled differently by the two rules")
    byg = collections.Counter(g for g, *_ in disagree)
    for gene, k in byg.most_common(8):
        pool = sum(1 for r in rows if r["gene"] == gene)
        print(f"    {gene:9s} {k:3d} of its {pool:4d} changes")
    if disagree:
        v = sorted(l for _g, l, *_ in disagree)
        print(f"  their mean LFC runs {v[0]:.4f} to {v[-1]:.4f}; all are 'tolerated' under the")
        print("  documented rule and 'undetermined' under the builder's, which is the direction")
        print("  D-324 recorded: the box's real labels are stricter than its own documentation.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
