"""Does a base edit's lethality depend on WHICH CELL LINE it is measured in?

This is the measurement behind D-452 to D-457, and the reason it exists as a file is that I ran it six
times in throwaway shell heredocs. The numbers reached DECISIONS.md; the code did not. Anyone wanting
to check the week's central claim would have had to rewrite it from prose, which is exactly the
situation the project's own rule against unreproducible figures is meant to prevent.

    python -P harness/measure_line_dependence.py

Reads ONLY the validation box (ffff-val). The test box is never opened, by standing instruction.

WHAT IT MEASURES, AND THE FIVE CONTROLS IN THE ORDER THEY SHOULD HAVE BEEN RUN
-----------------------------------------------------------------------------
A change is "line-dependent" when it is called lethal in one line and tolerated in another, by more
than the measurement noise on each side of the threshold. Six passes of this went out to Amit, four of
them corrections. Each control below killed or shrank a claim, and the order matters: control 4 should
have been first, because every earlier number was computed against the threshold it tests.

  0. OPPORTUNITY. A change lethal in NO line cannot disagree - there is nothing to disagree about. The
     denominator is changes lethal in at least one line, not all 3,467. Getting this wrong understated
     the headline by a factor of five (6.7% against 31.7%) and made ICAM1's "0 of 106" look like a
     finding when it was 0 of 3 chances.  [D-454]
  1. GUIDE COVERAGE. If a change were read by one guide in one line and three in another, it would
     disagree for reasons of evidence, not biology. It is even for all 3,467.  [D-452]
  2. GLOBAL LINE SENSITIVITY. A uniformly more sensitive line produces line-dependent calls with no
     context effect at all. The whole spread of per-line medians is 0.0681 log2 units, a third of the
     replicate gap - so it explains little, and 105 of 234 actively VIOLATE the ordering.  [D-453]
  3. CALL DEPTH. A call far below the threshold cannot be flipped by noise, so a gene with deep calls
     would disagree less for trivial reasons. It predicts the reverse of what is there: PIK3CA's calls
     are the SHALLOWEST and disagree least.  [D-455]
  4. THE THRESHOLD ITSELF. Every figure above is computed against one constant. Moving it shows the
     9.8x PIK3CA/EEF2 contrast is a local maximum at exactly the box's own cut; 1.6-3.6x elsewhere.
     THIS IS THE CHEAPEST CONTROL AND IT TOOK THE HEADLINE BACK.  [D-456]
  5. PER-GENE NOISE. The box applies ONE global noise constant to every gene, and EEF2's measurements
     are 2.6x noisier than PIK3CA's - which is what would fake the whole result. Scoring each change
     against its OWN guide spread narrows the contrast to 4.1x, where it holds.  [D-457]

WHAT SURVIVED ALL FIVE: roughly a quarter to a half of lethal calls are line-dependent, rising with how
lethal the call is; and EEF2 is about 2 to 4 times more line-dependent than PIK3CA.
WHAT DID NOT: the tenfold contrast, ICAM1 as an interesting gene, and a lead near EEF2's K525
methylation site that turned out to be the dataset's single most common death pattern.

WHAT NONE OF IT CAN DO: separate biology from line-dependent EDITING EFFICIENCY. The box guarantees
only that a guide which never edits fails everywhere together; partial, line-dependent editing is not
excluded, and no file in the box can exclude it. That needs amplicon sequencing of the edited locus per
site per line - the experiment named in D-458.
"""
import collections
import csv
import os
import statistics as stt
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PRIV = os.path.join(ROOT, "starter", "sandboxes", "ffff-val", "private")

# The box's own published constants, not invented here.
CUT = -0.8547      # 5th percentile of 94,611 non-targeting control guides
REPL = 0.2032      # within-change replicate gap: A375 edited twice, two base editors
CTRL_SD = 0.4295   # control-guide standard deviation
LINES = ("A375", "HA1E", "HAP1", "MELJUSO", "OVCAR8")
LABEL_LINES = ("HAP1", "MELJUSO", "OVCAR8")   # the three the box's label is defined on
FOCUS = ("PIK3CA", "EEF2", "SLC25A28", "BCL2L1", "MED12", "BRCA2", "NF1", "KPNB1")


def load():
    """per-change per-line lfc, and per-change per-guide lfc (the direct noise measure)."""
    by_line = collections.defaultdict(dict)
    with open(os.path.join(PRIV, "lfc_by_line.csv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            by_line[(r["gene"], r["position"], r["ref_aa"], r["alt_aa"])][r["cell_line"]] = \
                float(r["lfc"])
    by_guide = collections.defaultdict(list)
    with open(os.path.join(PRIV, "lfc_by_guide.csv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            by_guide[(r["gene"], r["position"], r["ref_aa"], r["alt_aa"])].append(float(r["lfc"]))
    guides = {}
    with open(os.path.join(PRIV, "lfc_by_line.csv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            guides.setdefault((r["gene"], r["position"], r["ref_aa"], r["alt_aa"]), {})[
                r["cell_line"]] = int(r["n_guides"])
    return by_line, by_guide, guides


def is_opportunity(d, cut=CUT):
    """Control 0: can this change disagree at all? Only if something kills it somewhere."""
    return any(v < cut for v in d.values())


def disagrees(d, cut=CUT, noise=REPL):
    """Lethal in one line and tolerated in another, each by more than `noise`."""
    return (min(d.values()) < cut - noise
            and max(d.values()) > cut + noise
            and len({v < cut for v in d.values()}) > 1)


def own_noise(key, by_guide):
    """Control 5: this change's OWN half-spread across guides, falling back to the constant."""
    g = by_guide.get(key, [])
    return (max(g) - min(g)) / 2 if len(g) >= 2 else REPL


def main():
    by_line, by_guide, guides = load()
    n = len(by_line)
    print("=" * 94)
    print(f"LINE DEPENDENCE IN ffff-val   {n} changes, {len(LINES)} lines   cut={CUT}  repl={REPL}")
    print("=" * 94)

    # ---- control 1: guide coverage -------------------------------------------------------------
    uneven = sum(1 for k in guides if len(set(guides[k].values())) > 1)
    print(f"\n[1] GUIDE COVERAGE  uneven across lines in {uneven} of {n} changes"
          f"   {'-> cannot explain anything' if uneven == 0 else '-> CONFOUNDED'}")

    # ---- control 0 + the headline --------------------------------------------------------------
    opp = {k: d for k, d in by_line.items() if is_opportunity(d)}
    disc = {k: d for k, d in opp.items() if disagrees(d)}
    print(f"\n[0] OPPORTUNITY     {len(opp)} of {n} changes are lethal in >=1 line")
    print(f"    HEADLINE        {len(disc)} disagree = {100*len(disc)/len(opp):.1f}% of opportunities"
          f"   (and only {100*len(disc)/n:.1f}% of all changes - the wrong denominator)")

    # ---- control 2: global line sensitivity ----------------------------------------------------
    med = {l: stt.median([d[l] for d in by_line.values()]) for l in LINES}
    order = sorted(LINES, key=lambda l: med[l])
    rank = {l: i for i, l in enumerate(order)}
    spread = med[order[-1]] - med[order[0]]
    viol = 0
    for d in disc.values():
        dead = [l for l in LINES if d[l] < CUT - REPL]
        live = [l for l in LINES if d[l] > CUT + REPL]
        if any(rank[f] > rank[a] for f in dead for a in live):
            viol += 1
    print(f"\n[2] GLOBAL ORDERING " + "  ".join(f"{l} {med[l]:+.4f}" for l in order))
    print(f"    spread {spread:.4f} log2 - {'SMALLER' if spread < REPL else 'LARGER'} than the "
          f"replicate gap {REPL}, so it explains {'little' if spread < REPL else 'a lot'}")
    print(f"    {viol} of {len(disc)} disagreements VIOLATE it ({100*viol/len(disc):.1f}%)"
          f" - no global sensitivity story can produce those")

    # ---- control 3 + 5, per gene ---------------------------------------------------------------
    print(f"\n[3+5] PER GENE, with call depth and each change's own noise")
    print(f"    {'gene':<10}{'opps':>6}{'disc':>6}{'rate':>8}{'med depth':>11}"
          f"{'guide noise':>13}{'rate w/own':>12}")
    for gene in FOCUS:
        go = {k: d for k, d in opp.items() if k[0] == gene}
        if not go:
            continue
        gd = sum(1 for d in go.values() if disagrees(d))
        depth = stt.median([CUT - min(d.values()) for d in go.values()])
        sp = [max(x) - min(x) for k, x in by_guide.items() if k[0] == gene and len(x) >= 2]
        gd_own = sum(1 for k, d in go.items() if disagrees(d, noise=own_noise(k, by_guide)))
        print(f"    {gene:<10}{len(go):>6}{gd:>6}{100*gd/len(go):>7.1f}%{depth:>11.4f}"
              f"{(stt.median(sp) if sp else float('nan')):>13.4f}{100*gd_own/len(go):>11.1f}%")
    allsp = [max(x) - min(x) for x in by_guide.values() if len(x) >= 2]
    print(f"    {'ALL':<10}{len(opp):>6}{len(disc):>6}{100*len(disc)/len(opp):>7.1f}%"
          f"{stt.median([CUT-min(d.values()) for d in opp.values()]):>11.4f}"
          f"{stt.median(allsp):>13.4f}")
    print(f"    NOTE: the box publishes its noise as {REPL}; its own guide data give a median of "
          f"{stt.median(allsp):.4f}")
    print(f"    and a p90 of {sorted(allsp)[int(.9*len(allsp))]:.4f} over the {len(allsp)} changes "
          f"with 2+ guides. The constant is LOW.")

    # ---- control 4: the threshold, which should have come first ---------------------------------
    print(f"\n[4] THE THRESHOLD ITSELF - the cheapest control, and the one that took the headline back")
    print(f"    {'cut':>9}{'PIK3CA':>16}{'EEF2':>16}{'ALL':>18}{'ratio':>8}")
    for cut in (-0.5, -0.65, CUT, -1.0, -1.25, -1.5):
        res = {}
        for gene in ("PIK3CA", "EEF2", None):
            o = [d for k, d in by_line.items()
                 if (gene is None or k[0] == gene) and is_opportunity(d, cut)]
            c = sum(1 for d in o if disagrees(d, cut=cut))
            res[gene] = (c, len(o))
        (cp, op), (ce, oe), (ca, oa) = res["PIK3CA"], res["EEF2"], res[None]
        rp = 100 * cp / op if op else float("nan")
        re_ = 100 * ce / oe if oe else float("nan")
        mark = "  <- the box's own cut" if abs(cut - CUT) < 1e-9 else ""
        print(f"    {cut:>9.4f}{f'{cp}/{op} = {rp:.1f}%':>16}{f'{ce}/{oe} = {re_:.1f}%':>16}"
              f"{f'{ca}/{oa} = {100*ca/oa:.1f}%':>18}{(re_/rp if rp else float('nan')):>7.1f}x{mark}")

    # ---- which lines die, as orientation --------------------------------------------------------
    pat = collections.Counter(tuple(l for l in LINES if d[l] < CUT) for d in disc.values())
    print(f"\n[orientation] WHICH LINES DIE, over the {len(disc)} disagreements")
    for p, c in pat.most_common(4):
        note = ""
        if set(p) == set(LABEL_LINES):
            note = "  <- exactly the label lines; the MODAL pattern, so not a signal on its own"
        if p == ("HAP1",):
            note = "  <- HAP1 alone; consistent with its being near-haploid (hypothesis, D-453)"
        print(f"    {100*c/len(disc):>5.1f}%  {c:>4}  {','.join(p) or '(none)'}{note}")

    print("\n" + "=" * 94)
    print("SURVIVES ALL FIVE: a quarter to a half of lethal calls are line-dependent, rising with")
    print("lethality; EEF2 is ~2-4x more line-dependent than PIK3CA.")
    print("CANNOT BE SETTLED HERE: biology versus line-dependent editing efficiency. No file in the")
    print("box can exclude it. See D-458 for the amplicon-sequencing experiment that would.")
    print("=" * 94)
    return 0


if __name__ == "__main__":
    sys.exit(main())
