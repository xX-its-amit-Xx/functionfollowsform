#!/usr/bin/env python
"""Per-gene reliability with CONFIDENCE INTERVALS, and on the correct sample size.

WHY THIS SUPERSEDES features/ceiling_by_gene.py's per-gene table (D-308).

ffff-cases found an inflation in their own per-gene counts and warned me. I had the
SAME error. My `pairs_by_gene` collected one replicate pair per
(change, editor, cell line), so a change measured by two guides across six
editor-and-line combinations contributed **six** pairs built from the **same two
sgRNAs**. CUL3's "30 pairs" is really about 5 distinct changes. Two consequences,
and the second is worse than the first:

  1. The sample size is inflated roughly six-fold, so every per-gene confidence
     interval I implied was about 2.4 times too narrow.
  2. Pooling lines into one correlation lets BETWEEN-CELL-LINE variance inflate it.
     If a gene is lethal in HAP1 and tolerated in MELJUSO, both guides report that
     difference faithfully - so they agree, and the agreement is real biology rather
     than measurement precision. Reliability is supposed to measure how well a guide
     reproduces ITSELF, which only a within-line comparison can do.

So reliability is computed here **within gene AND within cell line**, where the
independent unit is one distinct change, and the sample size is the number of such
changes - typically a dozen or two, not hundreds.

WHY INTERVALS CHANGE THE DECISION, not just the error bars. D-308 excluded CD81,
PEX10, STEAP3 and TNFSF10 from scoring because their point estimates fell below a
0.2 reliability floor. With honest intervals those estimates cannot support
exclusion: several span almost the entire possible range. Excluding a gene on a
point estimate of 0.198 whose interval reaches +0.8 is a decision made on noise -
and it would be noise baked into a design rule, which is worse than noise in a
reported statistic because it silently propagates.

**The criterion must therefore be ASYMMETRIC**, which is ffff-cases's formulation
and I adopt it: INCLUDE a gene whose interval lies confidently above the floor;
do NOT EXCLUDE a gene whose point estimate merely falls below it. "Not demonstrably
reliable" and "demonstrably unreliable" are different claims, and only the first is
supported by data this thin.

What survives from D-308 is the COUNT-based criterion, because a count is decidable
where a correlation is not: a gene with too few fatal calls among replicate pairs
cannot support a binary task, and no confidence interval is needed to say so. That
is rechecked here on uninflated per-line counts.

Usage:  python features/reliability_ci.py
Reads:  C:\\Temp\\ffff\\curated\\guide_lfc.csv
Writes: features/reliability_ci.json, features/reliability_ci.md
"""
import csv
import json
import math
import os
import random
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SCREEN = r"C:\Temp\ffff\curated\guide_lfc.csv"
SEED = 20261201
FLOOR = 0.2
MIN_CHANGES = 8          # below this, not even an interval is worth printing
MIN_FATAL_PAIRS = 5      # count-based gate for the binary task


def pearson(xs, ys):
    if len(xs) < 3:
        return None
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    dy = math.sqrt(sum((b - my) ** 2 for b in ys))
    return None if dx == 0 or dy == 0 else num / (dx * dy)


def fisher_ci(r, n, z=1.96):
    """95% interval for a correlation, via Fisher's z transform.

    Fisher's z = atanh(r) is used because the sampling distribution of r itself is
    skewed and bounded at +/-1, whereas atanh(r) is approximately normal with
    standard error 1/sqrt(n-3). Transform, add the margin, transform back."""
    if r is None or n is None or n < 5 or abs(r) >= 1:
        return None, None
    zr = math.atanh(r)
    se = 1.0 / math.sqrt(n - 3)
    return math.tanh(zr - z * se), math.tanh(zr + z * se)


def mcc(tp, tn, fp, fn):
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return None if den == 0 else (tp * tn - fp * fn) / den


def main():
    rng = random.Random(SEED)
    obs = defaultdict(list)
    controls = defaultdict(list)
    with open(SCREEN, newline="") as f:
        for r in csv.DictReader(f):
            try:
                lfc = float(r["LFC"])
            except (ValueError, KeyError):
                continue
            if r["category"] == "No Mutation":
                controls[(r["editor"], r["cell_line"])].append(lfc)
                continue
            if not (r["first_edit_pos"] and r["first_edit_ref"] and r["first_edit_alt"]):
                continue
            obs[(r["gene"], r["first_edit_pos"], r["first_edit_ref"], r["first_edit_alt"],
                 r["editor"], r["cell_line"], r["screen"], r["library"])].append(
                     (r["guide_id"], lfc))

    thr = {}
    for (e, c), v in controls.items():
        s = sorted(v)
        thr[(e, c)] = s[max(0, min(len(s) - 1, int(round(0.05 * len(s))) - 1))]

    # independent unit: one distinct change, within one gene AND one cell line
    by_gl = defaultdict(list)
    for k, v in obs.items():
        ids = [g for g, _ in v]
        if len(v) < 2 or len(set(ids)) < len(ids):
            continue
        g1, g2 = rng.sample(v, 2)
        by_gl[(k[0], k[4], k[5])].append((g1[1], g2[1], thr.get((k[4], k[5]))))

    # how badly was the old count inflated?
    distinct_changes = defaultdict(set)
    for k, v in obs.items():
        ids = [g for g, _ in v]
        if len(v) >= 2 and len(set(ids)) == len(ids):
            distinct_changes[k[0]].add((k[1], k[2], k[3]))

    out = {"_meta": {
        "supersedes": "the per-gene table in features/ceiling_by_gene.md (D-308)",
        "error_corrected": "replicate pairs were collected per (change, editor, cell "
                           "line), so one change with two guides contributed six pairs "
                           "built from the same two sgRNAs - a ~6x inflation of n, and "
                           "pooling lines let between-cell-line biology inflate the "
                           "correlation itself",
        "independent_unit": "one distinct change within one gene and one cell line",
        "interval_method": "Fisher z transform, atanh(r) +/- 1.96/sqrt(n-3), back-transformed",
        "criterion": "ASYMMETRIC - include a gene whose interval lies above the floor; "
                     "do NOT exclude a gene whose point estimate merely falls below it",
        "floor": FLOOR, "seed": SEED,
    }, "per_gene_cell_line": {}, "per_gene": {}}

    for (g, ed, cl), recs in sorted(by_gl.items()):
        n = len(recs)
        r = pearson([a for a, _b, _c in recs], [b for _a, b, _c in recs]) if n >= 3 else None
        lo, hi = fisher_ci(r, n)
        t = [0, 0, 0, 0]
        for a, b, cut in recs:
            if cut is None:
                continue
            fa, fb = a < cut, b < cut
            if fa and fb:
                t[0] += 1
            elif not fa and not fb:
                t[1] += 1
            elif fa:
                t[2] += 1
            else:
                t[3] += 1
        out["per_gene_cell_line"][f"{g}|{ed}|{cl}"] = {
            "n_distinct_changes": n,
            "reliability": None if r is None else round(r, 4),
            "ci95_low": None if lo is None else round(lo, 4),
            "ci95_high": None if hi is None else round(hi, 4),
            "n_fatal_replicate_pairs": t[0] + t[2],
            "binary_ceiling_mcc": (round(mcc(*t), 4)
                                   if (t[0] + t[2]) >= MIN_FATAL_PAIRS and mcc(*t) is not None
                                   else None),
        }

    # per gene: the median of its per-line reliabilities, with the interval taken
    # from the line with the most changes (the best-powered single estimate)
    bygene = defaultdict(list)
    for key, v in out["per_gene_cell_line"].items():
        g = key.split("|")[0]
        bygene[g].append(v)
    for g, vs in sorted(bygene.items()):
        rel = [v["reliability"] for v in vs if v["reliability"] is not None]
        best = max(vs, key=lambda v: v["n_distinct_changes"])
        n_ind = len(distinct_changes[g])
        verdict = "undetermined"
        if best["ci95_low"] is not None and best["ci95_low"] > FLOOR:
            verdict = "confidently above floor"
        elif best["ci95_high"] is not None and best["ci95_high"] < FLOOR:
            verdict = "confidently below floor"
        out["per_gene"][g] = {
            "n_distinct_changes_with_2plus_guides": n_ind,
            "old_inflated_pair_count": n_ind * len(vs),
            "median_per_line_reliability": round(statistics.median(rel), 4) if rel else None,
            "best_powered_line_n": best["n_distinct_changes"],
            "best_powered_reliability": best["reliability"],
            "ci95": [best["ci95_low"], best["ci95_high"]],
            "verdict": verdict if n_ind >= MIN_CHANGES else "too few changes to rate",
            "max_fatal_replicate_pairs_any_line": max(
                v["n_fatal_replicate_pairs"] for v in vs),
            "supports_binary_task": max(
                v["n_fatal_replicate_pairs"] for v in vs) >= MIN_FATAL_PAIRS,
        }

    above = sorted(g for g, v in out["per_gene"].items()
                   if v["verdict"] == "confidently above floor")
    below = sorted(g for g, v in out["per_gene"].items()
                   if v["verdict"] == "confidently below floor")
    undet = sorted(g for g, v in out["per_gene"].items()
                   if v["verdict"] == "undetermined")
    no_binary = sorted(g for g, v in out["per_gene"].items()
                       if not v["supports_binary_task"])
    ns = [v["n_distinct_changes_with_2plus_guides"] for v in out["per_gene"].values()]
    out["_summary"] = {
        "genes": len(out["per_gene"]),
        "median_distinct_changes_per_gene": statistics.median(ns),
        "confidently_above_floor_INCLUDE": above,
        "confidently_below_floor": below,
        "undetermined_NOT_a_failure": undet,
        "genes_failing_the_COUNT_gate_for_binary_task": no_binary,
        "note": "only the count gate is decidable at these sample sizes; the "
                "reliability floor can include but must not exclude",
    }

    with open(os.path.join(HERE, "reliability_ci.json"), "w") as f:
        json.dump(out, f, indent=1)

    s = out["_summary"]
    L = ["# Per-gene reliability, with intervals and on the correct sample size", "",
         "**This supersedes the per-gene table in `ceiling_by_gene.md` (D-308).**", "",
         "## The error, which I shared with ffff-cases", "",
         "I collected one replicate pair per (change, editor, cell line). A change measured by two guides",
         "across six editor-and-line combinations therefore contributed **six** pairs built from the **same",
         "two sgRNAs**. Two consequences, the second worse than the first:", "",
         "1. Sample size inflated about six-fold, so every per-gene interval I implied was ~2.4x too narrow.",
         "2. Pooling lines let **between-cell-line variance** inflate the correlation. If a gene is lethal in",
         "   HAP1 and tolerated in MELJUSO, both guides report that faithfully - so they agree, and the",
         "   agreement is real biology, not measurement precision. Reliability must measure how well a guide",
         "   reproduces *itself*, which only a within-line comparison does.", "",
         f"Corrected: the independent unit is one distinct change within one gene and one cell line. The",
         f"**median gene has {s['median_distinct_changes_per_gene']:.0f} such changes**, not hundreds.", "",
         "## Why intervals change the decision rather than decorating it", "",
         "D-308 excluded CD81, PEX10, STEAP3 and TNFSF10 because their point estimates fell below a 0.2",
         "floor. With honest intervals those estimates cannot carry an exclusion - several span almost the",
         "whole possible range. **Excluding a gene on a point estimate of 0.198 whose interval reaches +0.8",
         "is a decision made on noise**, and noise baked into a design rule is worse than noise in a",
         "reported statistic, because the rule propagates silently into everything scored afterwards.", "",
         "**The criterion must be asymmetric** (ffff-cases's formulation, adopted): INCLUDE a gene whose",
         "interval lies confidently above the floor; do **not** EXCLUDE a gene whose point estimate merely",
         "falls below it. *Not demonstrably reliable* and *demonstrably unreliable* are different claims,",
         "and only the first is supported by data this thin.", "",
         "## Result", "",
         f"- Genes rated: **{s['genes']}**",
         f"- **Confidently above the floor, safe to INCLUDE: {len(s['confidently_above_floor_INCLUDE'])}** — "
         f"{', '.join(s['confidently_above_floor_INCLUDE'])}",
         f"- **Confidently below the floor: {len(s['confidently_below_floor'])}** — "
         f"{', '.join(s['confidently_below_floor']) or 'NONE'}",
         f"- Undetermined, which is *not* a failure: **{len(s['undetermined_NOT_a_failure'])}** — "
         f"{', '.join(s['undetermined_NOT_a_failure'])}", "",
         "## What survives from D-308: the COUNT gate", "",
         "A count is decidable where a correlation is not. A gene with too few fatal calls among replicate",
         "pairs cannot support a binary task, and no interval is needed to say so - the fatal calls either",
         f"exist or they do not. Rechecked here on **uninflated per-line counts** (gate: at least",
         f"{MIN_FATAL_PAIRS} fatal replicate pairs in at least one cell line).", "",
         f"**Genes failing the count gate, so unable to support task 1: "
         f"{len(s['genes_failing_the_COUNT_gate_for_binary_task'])}** — "
         f"{', '.join(s['genes_failing_the_COUNT_gate_for_binary_task'])}", "",
         "## Per gene", "",
         "| gene | distinct changes | old inflated count | median per-line r | best-powered r | 95% interval | verdict | max fatal pairs | task 1? |",
         "|---|---|---|---|---|---|---|---|---|"]
    for g, v in sorted(out["per_gene"].items(),
                       key=lambda kv: -(kv[1]["best_powered_reliability"]
                                        if kv[1]["best_powered_reliability"] is not None else -9)):
        ci = v["ci95"]
        cis = "-" if ci[0] is None else f"[{ci[0]:+.2f}, {ci[1]:+.2f}]"
        L.append(f"| {g} | {v['n_distinct_changes_with_2plus_guides']} | "
                 f"{v['old_inflated_pair_count']} | {v['median_per_line_reliability']} | "
                 f"{v['best_powered_reliability']} | {cis} | {v['verdict']} | "
                 f"{v['max_fatal_replicate_pairs_any_line']} | "
                 f"{'yes' if v['supports_binary_task'] else '**no**'} |")
    L.append("")
    with open(os.path.join(HERE, "reliability_ci.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(json.dumps(s, indent=1))


if __name__ == "__main__":
    main()
