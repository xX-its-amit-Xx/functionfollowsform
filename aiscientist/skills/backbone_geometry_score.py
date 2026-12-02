#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""backbone_geometry_score.py -- the EVALUATOR for backbone_geometry.py.

This is a DIFFERENT PROGRAM from the skill, and the separation is the point. The
skill is forbidden to read a log fold change, a fatal label or a guide count
(assertion A8 in `backbone_geometry.py`); the evaluator must read all three. Keeping
them in one file is how a first-principles rule quietly becomes a fitted one.

WHICH BOX THIS SCORES ON, AND WHY IT IS NOT A VALIDATION-BOX SCORE
------------------------------------------------------------------
`ffff-val`, the validation box, DOES NOT EXIST. Checked mechanically, not assumed:
there is no `starter/sandboxes/ffff-val` and no `sandboxes/ffff-val`. Building it is
the top blocker in `BACKLOG.md`. So this is NOT the number `HIERARCHY.md` asks for,
and it must not be quoted as one.

What it is instead: a HELD-OUT-GENE score on the panel-wide curated files, with
`ffff-proto5`'s three held-out target genes REMOVED. Those three are read from
proto5's PUBLIC `sandbox.json` (`held_out_BRCA1`, `held_out_HNRNPU`,
`held_out_MED12`); proto5's `private/` is not opened by this file or by any file in
this skill. Removing them is what makes this safe to run before the single test
measurement: nothing here can tune against the box we report.

THREE REASONS THE NUMBER BELOW IS OPTIMISTIC, STATED BEFORE IT IS SHOWN
-----------------------------------------------------------------------
1. The CONTOUR layer is label-blind: Q1 looked at no log fold change at all, and the
   contours and thresholds were fixed by the Richardson laboratory and by cctbx long
   before this project existed. That layer's number is honestly out-of-sample.
2. The PROLINE layer is NOT label-blind. Q2's central design decision -- no fatal
   branch, and the one tolerated branch shipped OFF -- was made by looking at fatal
   rates on this same panel. So the proline layer's contribution here is in-sample,
   and its true out-of-sample contribution is at best zero (which is what Q2
   predicted: "the honest expected contribution of this question to the +0.091 bar is
   zero or negative").
3. The split is by GENE, not by box. A real validation box is built from the same
   public data by the same script with disjoint targets, and would differ in its
   label reliability, its base rate and its guide coverage. A per-gene split shares
   all the panel-level choices.

THE LABEL IS ONE-SIDED, WHICH BOUNDS EVERY NUMBER HERE
-------------------------------------------------------
`fatal` is log fold change below the 5th percentile of non-targeting control guides
for that (editor, cell line) pair, copied from `features/baseline_results.json`
`_meta`, never refitted. A near-zero log fold change is ambiguous between "tolerated"
and "never edited", at an editing-failure rate of roughly a third (D-045), so every
"tolerated" row is contaminated at an unknown, non-random rate -- and the
contamination tracks guide efficiency, which is sequence context, which correlates
with everything. Separately, D-057 measured that about a third of this box's fatal
labels would flip if the experiment were run again with a different editor (fatal
replication 64.8% over 3,256 A375 changes). A rule that disagrees with a label is
sometimes right while the label is wrong, in both directions.

THE TWO CEILINGS, BOTH QUOTED
------------------------------
  * +0.441 POOLED (D-030): one guide's fatal call used to predict another guide's on
    the SAME change, n=4,266, pooled across genes and cell lines. The physics
    baseline's mean missense MCC of +0.091 is 20.6% of it. "Pooled" is part of the
    number: within gene and cell line the reliability falls from 0.639 to 0.553.
  * +0.7578 MEASURED FROM A TRUE REPLICATE (D-057): be4's label used to predict be3's
    on the same change in the same cell line (A375), n=3,256 changes, tp 306 fp 77
    fn 89 tn 2,784. This is a second real experiment, so nothing can beat it, and it
    is measured rather than modelled. `BACKLOG.md` requires every task-1 score to be
    quoted against it.

RUN IT
------
    python -P aiscientist/skills/backbone_geometry_score.py
    python -P aiscientist/skills/backbone_geometry_score.py --proline-tolerated
    python -P aiscientist/skills/backbone_geometry_score.py --strained fatal
    python -P aiscientist/skills/backbone_geometry_score.py --all-genes   # no split

Its captured output is in `aiscientist/skills/backbone_geometry.md`.
"""

import csv
import json
import math
import os
import sys
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))

MIN_FATAL_TO_SCORE = 5       # D-038's gate, quoted with every per-group number
MIN_TOTAL_TO_SCORE = 20

CEILING_POOLED = 0.441       # D-030, pooled across genes and cell lines
CEILING_REPLICATE = 0.7578   # D-057, measured be4 -> be3 in A375
BASELINE_PHYSICS = 0.091     # D-030 / D-023, mean missense MCC at the 5/20 gate


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


bg = _load(os.path.join(HERE, "backbone_geometry.py"), "ffff_backbone_geometry")


def held_out_genes():
    """proto5's three held-out target genes, from its PUBLIC sandbox.json. Its
    private/ is never opened. If the file is missing, fail rather than silently
    scoring on the test box's genes."""
    path = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto5", "sandbox.json")
    if not os.path.exists(path):
        raise SystemExit(
            "cannot find proto5's public sandbox.json at the expected place, so the "
            "held-out genes cannot be excluded mechanically. Refusing to score: a split "
            "that is promised rather than checked is not a split (HIERARCHY.md).")
    with open(path, "r", encoding="utf-8") as fh:
        blob = json.load(fh)
    genes = sorted(k[len("held_out_"):] for k in blob["held_out"] if k.startswith("held_out_"))
    if not genes:
        raise SystemExit("proto5's sandbox.json lists no held_out_* keys; refusing to score.")
    return genes


def validation_split_exists():
    """Is there a real validation box yet? Answered by looking, not by remembering."""
    for d in ("starter/sandboxes/ffff-val", "sandboxes/ffff-val"):
        if os.path.isdir(os.path.join(ROOT, *d.split("/"))):
            return True
    return False


def thresholds():
    path = os.path.join(ROOT, "features", "baseline_results.json")
    with open(path, "r", encoding="utf-8") as fh:
        meta = json.load(fh)["_meta"]
    return ({k: v["threshold_lfc"] for k, v in meta["thresholds_per_editor_cell_line"].items()},
            meta["control_percentile"])


def mcc(tp, fp, fn, tn):
    num = tp * tn - fp * fn
    den = math.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (num / den) if den else 0.0


def confusion(rows):
    tp = sum(1 for r in rows if r["pred"] and r["fatal"])
    fp = sum(1 for r in rows if r["pred"] and not r["fatal"])
    fn = sum(1 for r in rows if not r["pred"] and r["fatal"])
    tn = sum(1 for r in rows if not r["pred"] and not r["fatal"])
    return tp, fp, fn, tn


def counts(rows):
    return (len(rows),
            len(set((r["gene"], r["position"], r["alt_aa"]) for r in rows)),
            len(set(r["gene"] for r in rows)))


def rate(rows):
    if not rows:
        return float("nan"), 0, 0
    f = sum(1 for r in rows if r["fatal"])
    return f / float(len(rows)), f, len(rows)


def build(store, exclude, opts):
    """One row per (gene, position, alt_aa, editor, cell_line), with the skill's call
    and the label beside it. The skill never sees the label."""
    thr, pctile = thresholds()
    path = os.path.join(ROOT, "features", "residue_features.csv")
    out, skipped = [], {"excluded_gene": 0, "no_threshold": 0, "no_lfc": 0, "raised": 0}
    cache = {}
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            if row["is_stop_gain"].strip().lower() in ("true", "1") or row["alt_aa"] in ("*", ""):
                continue
            gene = row["gene"]
            if gene in exclude:
                skipped["excluded_gene"] += 1
                continue
            key = "%s/%s" % (row["editor"], row["cell_line"])
            if key not in thr:
                skipped["no_threshold"] += 1
                continue
            try:
                lfc = float(row["lfc_mean"])
            except (TypeError, ValueError):
                skipped["no_lfc"] += 1
                continue
            ck = (gene, int(row["position"]), row["ref_aa"], row["alt_aa"])
            if ck not in cache:
                try:
                    r = bg.call_change(ck[0], ck[1], ck[2], ck[3], store=store, **opts)
                    cache[ck] = (r["call"], r["layer"], r["confidence"],
                                 (r["contour_layer"] or {}).get("verdict"),
                                 (r["geometry"] or {}).get("plddt"),
                                 (r["geometry"] or {}).get("rsa"))
                except (ValueError, AssertionError):
                    cache[ck] = None
            if cache[ck] is None:
                skipped["raised"] += 1
                continue
            call, layer, conf, verdict, plddt, rsa = cache[ck]
            try:
                nguides = int(row["n_guides"])
            except (TypeError, ValueError):
                nguides = 0
            out.append({
                "gene": gene, "position": ck[1], "ref_aa": ck[2], "alt_aa": ck[3],
                "editor": row["editor"], "cell_line": row["cell_line"],
                "n_guides": nguides, "lfc": lfc,
                "fatal": lfc < thr[key],
                "call": call, "layer": layer, "confidence": conf, "verdict": verdict,
                "plddt": plddt, "rsa": rsa,
                "pred": call == "fatal_by_physics",
            })
    return out, skipped, pctile


def report(rows, exclude, opts, pctile):
    print("=" * 78)
    print("PROVISIONAL HELD-OUT-GENE SCORE -- NOT a validation-box score")
    print("=" * 78)
    print("ffff-val exists on disk: %s" % validation_split_exists())
    print("genes excluded (proto5's held-out targets, from its PUBLIC sandbox.json): %s"
          % ", ".join(exclude))
    print("options: %s" % opts)
    print("fatal label: lfc_mean below the %.0fth percentile of non-targeting control "
          "guides for that (editor, cell line) pair, copied from "
          "features/baseline_results.json _meta, never refitted" % pctile)
    r, c, g = counts(rows)
    base, nf, nt = rate(rows)
    print("\nrows / distinct changes / genes: %d / %d / %d" % (r, c, g))
    print("fatal base rate: %d of %d rows = %.2f%%" % (nf, nt, 100 * base))

    print("\n-- 1. POOLED MISSENSE MCC, abstention counted as 'not fatal' --")
    tp, fp, fn, tn = confusion(rows)
    m = mcc(tp, fp, fn, tn)
    print("   tp %d  fp %d  fn %d  tn %d" % (tp, fp, fn, tn))
    print("   MCC %+.4f" % m)
    print("   against the POOLED ceiling +%.3f (D-030):            %.1f%% of achievable"
          % (CEILING_POOLED, 100 * m / CEILING_POOLED))
    print("   against the MEASURED REPLICATE ceiling +%.4f (D-057): %.1f%% of achievable"
          % (CEILING_REPLICATE, 100 * m / CEILING_REPLICATE))
    print("   the physics baseline is +%.3f mean missense MCC at the %d-fatal / %d-total "
          "gate (D-030, D-038)" % (BASELINE_PHYSICS, MIN_FATAL_TO_SCORE, MIN_TOTAL_TO_SCORE))
    print("   WHAT THIS NUMBER IS NOT: the baseline's +0.091 is a MEAN OVER SCORABLE "
          "(gene x cell line) GROUPS at a matched-budget operating point, where the "
          "predicted-positive count is set equal to the actual fatal count. This is a "
          "single pooled MCC from a three-valued call that abstains on most rows and has "
          "no budget to match. The two are not the same quantity and should not be "
          "subtracted from one another.")

    print("\n-- 2. WHERE IT SPEAKS, AND WITH WHAT PRECISION --")
    for call in ("fatal_by_physics", "tolerated_by_physics", "physics_has_nothing_to_say"):
        sub = [x for x in rows if x["call"] == call]
        if not sub:
            continue
        rt, f, n = rate(sub)
        rr, cc, gg = counts(sub)
        print("   %-28s %5d rows / %4d changes / %2d genes   fatal %3d of %4d = %6.2f%%  "
              "lift %.2fx" % (call, rr, cc, gg, f, n, 100 * rt, rt / base if base else 0))
    hi = [x for x in rows if x["pred"] and x["confidence"] == "high"]
    md = [x for x in rows if x["pred"] and x["confidence"] == "medium"]
    for label, sub in (("  of which confidence=high", hi), ("  of which confidence=medium", md)):
        if sub:
            rt, f, n = rate(sub)
            rr, cc, gg = counts(sub)
            print("   %-28s %5d rows / %4d changes / %2d genes   fatal %3d of %4d = %6.2f%%  "
                  "lift %.2fx" % (label, rr, cc, gg, f, n, 100 * rt, rt / base if base else 0))

    print("\n-- 3. PER GENE, with each gene's fatal-call count beside it (D-308) --")
    print("   the %d-fatal / %d-total gate is quoted with every number (D-038)"
          % (MIN_FATAL_TO_SCORE, MIN_TOTAL_TO_SCORE))
    per = {}
    for x in rows:
        per.setdefault(x["gene"], []).append(x)
    scored = []
    print("   %-10s %6s %6s %6s %6s %6s %9s  %s"
          % ("gene", "rows", "fatal", "fired", "tp", "fp", "MCC", "gate"))
    for gene, sub in sorted(per.items()):
        fired = [x for x in sub if x["pred"]]
        if not fired:
            continue
        tp, fp, fn, tn = confusion(sub)
        nfat = sum(1 for x in sub if x["fatal"])
        gate = "scorable" if (nfat >= MIN_FATAL_TO_SCORE and len(sub) >= MIN_TOTAL_TO_SCORE) \
            else "UNPOWERED"
        m_g = mcc(tp, fp, fn, tn)
        if gate == "scorable":
            scored.append(m_g)
        print("   %-10s %6d %6d %6d %6d %6d  %+8.4f  %s"
              % (gene, len(sub), nfat, len(fired), tp, fp, m_g, gate))
    if scored:
        print("   mean MCC over the %d genes that fire AND pass the gate: %+.4f"
              % (len(scored), sum(scored) / len(scored)))
    print("   genes that fire at all: %d of %d in the split"
          % (len([1 for _g, s in per.items() if any(x['pred'] for x in s)]), len(per)))

    print("\n-- 4. BY SUBSTITUTION TYPE (a gain confined to one type is that type) --")
    bytype = {}
    for x in rows:
        bytype.setdefault((x["ref_aa"], x["alt_aa"]), []).append(x)
    for (ra, aa), sub in sorted(bytype.items()):
        fired = [x for x in sub if x["pred"]]
        if not fired:
            continue
        rt, f, n = rate(fired)
        rest = [x for x in sub if not x["pred"]]
        rt2, f2, n2 = rate(rest)
        print("   %s->%s  fired %4d rows / %3d changes / %2d genes  fatal %3d of %4d = "
              "%6.2f%%   not fired %6.2f%% (%d of %d)"
              % ((ra, aa) + counts(fired) + (f, n, 100 * rt, 100 * rt2, f2, n2)))

    print("\n-- 5. CONTROL: guide count. A contrast that lives only on single-guide rows")
    print("      is editing or measurement noise (this is what killed Q2's zeta axis) --")
    for label, pred in (("n_guides == 1", lambda x: x["n_guides"] == 1),
                        ("n_guides >= 2", lambda x: x["n_guides"] >= 2)):
        sub = [x for x in rows if pred(x)]
        fired = [x for x in sub if x["pred"]]
        if not sub:
            continue
        b, _f, _n = rate(sub)
        rt, f, n = rate(fired)
        print("   %-14s  all %5d rows base %6.2f%%   fired %4d rows / %3d changes / %2d "
              "genes  fatal %6.2f%%  lift %.2fx"
              % ((label, len(sub), 100 * b) + (len(fired),) + counts(fired)[1:]
                 + (100 * rt, (rt / b) if b else 0)))

    print("\n-- 6. CONTROL: within gene. The only composition-free test (D-204) --")
    higher = lower = equal = 0
    for gene, sub in sorted(per.items()):
        fired = [x for x in sub if x["pred"]]
        rest = [x for x in sub if not x["pred"]]
        if not fired or not rest:
            continue
        a, _fa, _na = rate(fired)
        b, _fb, _nb = rate(rest)
        if a > b:
            higher += 1
        elif a < b:
            lower += 1
        else:
            equal += 1
    print("   among the genes carrying rows on BOTH sides: fired-side fatal rate higher in "
          "%d genes, lower in %d, equal in %d" % (higher, lower, equal))
    print("   (Q2's zeta axis was higher in 6 and lower in 8, which is how it died)")

    print("\n-- 7. CONTROL: the pLDDT floor is a burial filter, so a pLDDT+RSA-matched null")
    print("      (failure mode F9: a gain that is burial is not a gain) --")
    fired = [x for x in rows if x["pred"] and x["plddt"] is not None and x["rsa"] is not None]
    pool = [x for x in rows if not x["pred"] and x["plddt"] is not None
            and x["rsa"] is not None]
    if fired and pool:
        def cell(x):
            p = x["plddt"]
            band = 0 if p < 50 else 1 if p < 70 else 2 if p < 90 else 3
            r_ = x["rsa"]
            q = 0 if r_ < 0.05 else 1 if r_ < 0.25 else 2 if r_ < 0.5 else 3
            return (band, q)
        want = {}
        for x in fired:
            want[cell(x)] = want.get(cell(x), 0) + 1
        matched = []
        for key, n in want.items():
            cands = [x for x in pool if cell(x) == key]
            matched.extend(cands[:n] if len(cands) >= n else cands)
        rt, f, n = rate(fired)
        rt2, f2, n2 = rate(matched)
        print("   fired                      fatal %3d of %4d = %6.2f%%" % (f, n, 100 * rt))
        print("   pLDDT-band x RSA-quartile matched comparison  fatal %3d of %4d = %6.2f%%"
              % (f2, n2, 100 * rt2))
        print("   ratio %.2fx  (matched on 4 pLDDT bands x 4 RSA bins; the match is by "
              "cell count, not by propensity, and it does NOT control for gene, protein "
              "length, substitution type or guide count -- items 3 to 6 above do those "
              "separately and none of them is a joint control)"
              % ((rt / rt2) if rt2 else float("nan")))

    print("\n-- 8. BY CELL LINE AND EDITOR: five lines measuring the SAME changes are ONE")
    print("      estimate, not five (D-034). Printed so nobody reads it as replication --")
    byline = {}
    for x in rows:
        byline.setdefault("%s/%s" % (x["editor"], x["cell_line"]), []).append(x)
    for key, sub in sorted(byline.items()):
        fired = [x for x in sub if x["pred"]]
        if not fired:
            continue
        tp, fp, fn, tn = confusion(sub)
        rt, f, n = rate(fired)
        b, _f, _n = rate(sub)
        print("   %-14s fired %4d rows / %3d changes  fatal %6.2f%% vs base %6.2f%%  "
              "MCC %+.4f" % ((key, len(fired), counts(fired)[1], 100 * rt, 100 * b,
                              mcc(tp, fp, fn, tn))))
    print("   the same %d distinct changes are behind every line above."
          % counts([x for x in rows if x["pred"]])[1])
    return m


def main(argv):
    opts = {"plddt_floor": bg.PLDDT_FLOOR_DEFAULT,
            "include_ileval": "--include-ileval" in argv,
            "strained_collapse": "abstain",
            "enable_proline_tolerated_branch": "--proline-tolerated" in argv}
    if "--strained" in argv:
        opts["strained_collapse"] = argv[argv.index("--strained") + 1]
    exclude = set() if "--all-genes" in argv else set(held_out_genes())
    if "--all-genes" in argv:
        print("WARNING: --all-genes includes proto5's held-out target genes. This number "
              "may NOT be reported as a validation score and may not be used to choose "
              "anything.\n")
    store = bg.get_store()
    rows, skipped, pctile = build(store, exclude, opts)
    print("rows skipped while building: %s\n" % skipped)
    report(rows, sorted(exclude) or ["none"], opts, pctile)
    print("\n" + "=" * 78)
    print("WHAT THIS SCORE DOES NOT COVER")
    print("=" * 78)
    print(__doc__.split("THREE REASONS")[1].split("RUN IT")[0].strip())
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
