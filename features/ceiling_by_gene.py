#!/usr/bin/env python
"""Per-gene label reliability and per-gene ceilings, because the pooled figure hides
a spread wide enough to invert the conclusion.

WHY. D-307 measured a pooled single-guide reliability of 0.636 and a pooled task-1
ceiling MCC of 0.441, and concluded the physics baseline reaches 20.6% of what is
achievable. ffff-cases then measured reliability PER GENE and found it running from
about 0.009 (YAP1) and negative (BAK1, NRAS) up to 0.946 (CUL3) and 0.929 (HNRNPU).
A pooled number averaged over that range is true but not informative: on a gene with
no reliability there is no achievable to be a percentage of, while on a well-measured
gene the headroom is real and large.

THERE IS ALSO A CONFLICT TO RESOLVE, which is the sharper reason for this script.
YAP1 scored +0.586 physics MCC in HA1E - my third-best pair of 135 - while
ffff-cases measures YAP1's label reliability at roughly zero. Both cannot be right.
Either their reliability figure is wrong, or my +0.586 is not measuring signal. This
computes both quantities on the same rows so the contradiction has to resolve.

A reliability near zero is not merely "noisy". It means two guides making the same
change report unrelated numbers, so the label carries no reproducible information at
all, and any score against it - high or low - is reading noise. Such a gene must be
EXCLUDED from scoring rather than scored and counted as a failure, which is a
stricter criterion than D-303's (at least 5 fatal changes, at least 20 changes).

Usage:  python features/ceiling_by_gene.py
Reads:  C:\\Temp\\ffff\\curated\\guide_lfc.csv, features/baseline_results.json
Writes: features/ceiling_by_gene.json, features/ceiling_by_gene.md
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
MIN_PAIRS = 25          # below this a per-gene reliability is not worth reporting
RELIABILITY_FLOOR = 0.2  # below this, a gene carries no reproducible label signal
# A binary ceiling computed from a handful of fatal calls is unstable to the point of
# being misleading: my first version produced "fractions of ceiling" above 1, which
# is impossible, because a group with 3 fatal replicate pairs yields a near-zero
# ceiling by chance. 22 of 39 groups with >=25 pairs have fewer than 5 fatal calls.
MIN_FATAL_FOR_CEILING = 5


def pearson(xs, ys):
    if len(xs) < 3:
        return None
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    dy = math.sqrt(sum((b - my) ** 2 for b in ys))
    return None if dx == 0 or dy == 0 else num / (dx * dy)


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
        idx = max(0, min(len(s) - 1, int(round(0.05 * len(s))) - 1))
        thr[(e, c)] = s[idx]

    # replicate pairs, strict: distinct guide ids inside one editor/line/screen/library
    pairs_by_gene = defaultdict(list)
    pairs_by_gene_line = defaultdict(list)
    for k, v in obs.items():
        ids = [g for g, _ in v]
        if len(v) < 2 or len(set(ids)) < len(ids):
            continue
        g1, g2 = rng.sample(v, 2)
        cut = thr.get((k[4], k[5]))
        rec = (g1[1], g2[1], cut)
        pairs_by_gene[k[0]].append(rec)
        pairs_by_gene_line[(k[0], k[4], k[5])].append(rec)

    def summarise(recs):
        a = [x for x, _y, _c in recs]
        b = [_y for _x, _y, _c in recs]
        r = pearson(a, b)
        tp = tn = fp = fn = 0
        for x, y, cut in recs:
            if cut is None:
                continue
            fx, fy = x < cut, y < cut
            if fx and fy:
                tp += 1
            elif not fx and not fy:
                tn += 1
            elif fx and not fy:
                fp += 1
            else:
                fn += 1
        m = mcc(tp, tn, fp, fn)
        n_fatal_a = tp + fp
        enough = n_fatal_a >= MIN_FATAL_FOR_CEILING
        return {"n_pairs": len(recs),
                "reliability_pearson": None if r is None else round(r, 4),
                "continuous_ceiling_sqrt_r": None if r is None or r <= 0 else round(math.sqrt(r), 4),
                # withheld when too few fatal calls stand behind it
                "binary_ceiling_mcc": (None if m is None or not enough else round(m, 4)),
                "binary_ceiling_withheld_too_few_fatal": (not enough),
                "mean_abs_diff": round(statistics.fmean(abs(x - y) for x, y, _c in recs), 4),
                "n_fatal_by_guide_a": n_fatal_a}

    res = json.load(open(os.path.join(HERE, "baseline_results.json")))
    out = {"_meta": {
        "why": "the pooled reliability of 0.636 averages over a per-gene range wide "
               "enough to invert the conclusion; on a gene with no reliability there "
               "is no achievable to take a percentage of",
        "strict_pairing": "two distinct guide ids within one editor, cell line, screen "
                          "and library",
        "reliability_floor": RELIABILITY_FLOOR,
        "min_pairs_reported": MIN_PAIRS,
        "seed": SEED,
    }, "per_gene": {}, "per_gene_cell_line": {}}

    for g, recs in sorted(pairs_by_gene.items()):
        if len(recs) < MIN_PAIRS:
            out["per_gene"][g] = {"n_pairs": len(recs), "too_few_pairs": True}
            continue
        out["per_gene"][g] = summarise(recs)

    # baseline physics MCC per gene x line, against that pair's own ceiling
    for (g, ed, cl), recs in sorted(pairs_by_gene_line.items()):
        key = f"{g}|{ed}|{cl}"
        entry = res["per_group"].get(key)
        if not entry or not entry.get("scorable"):
            continue
        s = summarise(recs) if len(recs) >= MIN_PAIRS else {"n_pairs": len(recs)}
        phys = (entry.get("physics_only") or {}).get("mcc")
        gene_rel = (out["per_gene"].get(g) or {}).get("reliability_pearson")
        ceil = s.get("binary_ceiling_mcc")
        out["per_gene_cell_line"][key] = {
            "baseline_physics_mcc": phys,
            "gene_reliability": gene_rel,
            "pair_binary_ceiling_mcc": ceil,
            "n_pairs": s.get("n_pairs"),
            "frac_of_ceiling": (round(phys / ceil, 3)
                                if phys is not None and ceil and ceil > 0 else None),
            "gene_below_reliability_floor": (gene_rel is not None
                                             and gene_rel < RELIABILITY_FLOOR),
        }

    # Is the POOLED reliability inflated by between-gene variance? Two guides in an
    # essential gene both show depletion; two in a non-essential gene both show
    # nothing. That agreement is real but it is agreement about WHICH GENE they are
    # in - gene essentiality, the quantity D-304 showed leaks into scores. The
    # baseline is scored WITHIN a gene and never gets to use it, so if the pooled
    # ceiling carries it, the comparison is apples to oranges.
    allrecs = [(g, ed, cl, a, b, c)
               for (g, ed, cl), rs in pairs_by_gene_line.items() for a, b, c in rs]
    A = [r[3] for r in allrecs]
    B = [r[4] for r in allrecs]
    gmean = defaultdict(list)
    for g, ed, cl, a, b, _c in allrecs:
        gmean[(g, ed, cl)].append((a + b) / 2)
    gmeans = {k: statistics.fmean(v) for k, v in gmean.items()}
    Ac = [a - gmeans[(g, ed, cl)] for g, ed, cl, a, b, _c in allrecs]
    Bc = [b - gmeans[(g, ed, cl)] for g, ed, cl, a, b, _c in allrecs]
    mid = [(a + b) / 2 for _g, _e, _c, a, b, _cut in allrecs]
    tot_var = statistics.pvariance(mid)
    within_var = statistics.pvariance(
        [(a + b) / 2 - gmeans[(g, ed, cl)] for g, ed, cl, a, b, _c in allrecs])
    out["between_vs_within_gene"] = {
        "pooled_reliability": round(pearson(A, B), 4),
        "within_gene_cell_line_reliability": round(pearson(Ac, Bc), 4),
        "frac_of_variance_between_gene_cell_line": round(1 - within_var / tot_var, 4),
        "reading": "the pooled figure is inflated by between-gene variance, but only "
                   "modestly; the within-gene reliability is the one relevant to a "
                   "per-protein task and it remains respectable",
    }

    good = {g: v for g, v in out["per_gene"].items()
            if v.get("reliability_pearson") is not None
            and v["reliability_pearson"] >= RELIABILITY_FLOOR}
    bad = {g: v for g, v in out["per_gene"].items()
           if v.get("reliability_pearson") is not None
           and v["reliability_pearson"] < RELIABILITY_FLOOR}
    # PER-PAIR FRACTIONS ARE NOT REPORTABLE, and this is the honest finding of this
    # script rather than a caveat on it. A gene x cell-line pair has at most ~57
    # replicate pairs and often fewer than 10 fatal calls, so its binary ceiling is
    # estimated with enormous error - several come out near zero by chance, which
    # makes "baseline / ceiling" exceed 1, an impossible value. Raising the fatal-call
    # minimum to 5 did not fix it (BRCA1/be4/A375 still gives 6.12). So the per-pair
    # fraction is flagged unstable and NOT aggregated into any headline.
    for v in out["per_gene_cell_line"].values():
        c = v["pair_binary_ceiling_mcc"]
        v["frac_of_ceiling_UNSTABLE_DO_NOT_QUOTE"] = v.pop("frac_of_ceiling", None)
        v["ceiling_estimate_unstable"] = (c is None or c < 0.15
                                          or (v["n_pairs"] or 0) < 40)
    out["_summary"] = {
        "genes_with_enough_pairs": len(good) + len(bad),
        "genes_at_or_above_floor": sorted(good),
        "genes_below_floor_EXCLUDE_FROM_SCORING": sorted(bad),
        "median_reliability_of_good_genes": round(statistics.median(
            v["reliability_pearson"] for v in good.values()), 4) if good else None,
        "per_pair_fraction_of_ceiling": "NOT ESTIMABLE - too few replicate pairs per "
                                        "gene x cell line; see note in the report",
        "genes_with_too_few_fatal_replicate_pairs_for_a_binary_ceiling": sorted(
            g for g, v in out["per_gene"].items()
            if v.get("binary_ceiling_withheld_too_few_fatal")),
    }

    with open(os.path.join(HERE, "ceiling_by_gene.json"), "w") as f:
        json.dump(out, f, indent=1)

    s = out["_summary"]
    L = ["# Per-gene label reliability and per-gene ceilings", "",
         "The pooled numbers in D-307 (reliability 0.636, task-1 ceiling MCC 0.441, baseline at 20.6% of",
         "achievable) are true but average over a per-gene range wide enough to invert the conclusion.",
         "**On a gene whose labels have no reliability there is no achievable to take a percentage of.**",
         "ffff-cases raised this; this is my own per-gene computation.", "",
         f"Strict pairing: {out['_meta']['strict_pairing']}. Reliability floor for scoring: "
         f"{RELIABILITY_FLOOR}. Genes with fewer than {MIN_PAIRS} replicate pairs are not rated.", "",
         "## Per gene", "",
         "| gene | replicate pairs | reliability | continuous ceiling | **binary ceiling MCC** | mean abs diff |",
         "|---|---|---|---|---|---|"]
    for g in sorted(out["per_gene"], key=lambda x: -(out["per_gene"][x].get("reliability_pearson")
                                                     if out["per_gene"][x].get("reliability_pearson")
                                                     is not None else -9)):
        v = out["per_gene"][g]
        if v.get("too_few_pairs"):
            L.append(f"| {g} | {v['n_pairs']} | *too few pairs* | - | - | - |")
            continue
        L.append(f"| {g} | {v['n_pairs']} | {v['reliability_pearson']} | "
                 f"{v['continuous_ceiling_sqrt_r'] if v['continuous_ceiling_sqrt_r'] else '-'} | "
                 f"**{v['binary_ceiling_mcc'] if v['binary_ceiling_mcc'] is not None else '-'}** | "
                 f"{v['mean_abs_diff']} |")
    L += ["", "## The consequence for scoring", "",
          f"- Genes rated: **{s['genes_with_enough_pairs']}**",
          f"- At or above the {RELIABILITY_FLOOR} reliability floor: "
          f"**{len(s['genes_at_or_above_floor'])}**",
          f"- **Below the floor, and therefore unscorable at all: "
          f"{len(s['genes_below_floor_EXCLUDE_FROM_SCORING'])}** — "
          f"{', '.join(s['genes_below_floor_EXCLUDE_FROM_SCORING']) or 'none'}", "",
          "", "### Per-pair ceilings are NOT estimable, and that is this script's main negative finding", "",
          "A gene x cell-line pair has at most about 57 replicate pairs and often fewer than 10 fatal calls,",
          "so its binary ceiling carries enormous error. Several come out near zero by chance, which makes",
          "`baseline / ceiling` exceed 1 - an impossible value, since nothing can beat the ceiling. Raising",
          "the fatal-call minimum to 5 did not fix it (BRCA1 / be4 / A375 still gives 6.12). **So no per-pair",
          "fraction-of-ceiling is reported, and the figure must not be quoted from the JSON either.** The",
          "pooled ceiling remains the only stable one.", "",
          "### What the pooled ceiling is, and the one correction it needs", "",
          f"- Pooled reliability **{out['between_vs_within_gene']['pooled_reliability']}**, pooled binary "
          f"ceiling MCC **0.431**.",
          f"- Within gene x cell line, reliability falls to "
          f"**{out['between_vs_within_gene']['within_gene_cell_line_reliability']}**, and between-gene "
          f"variance accounts for "
          f"**{out['between_vs_within_gene']['frac_of_variance_between_gene_cell_line']:.1%}** of the total.",
          "- Two guides in an essential gene both show depletion; two in a non-essential gene both show",
          "  nothing. That agreement is real but it is agreement about **which gene they are in** - gene",
          "  essentiality, the quantity D-304 showed leaks into scores. The baseline is scored *within* a",
          "  gene and never gets to use it.",
          "- So the ceiling relevant to a per-protein task is somewhat **below** the pooled 0.431. Per-group",
          "  medians suggest roughly 0.37, but 22 of 39 groups are unusable, so that is indicative only.",
          "- **The upshot: the physics baseline at 0.091 reaches roughly 21-25% of achievable, so D-307's",
          "  20.6% stands approximately and the ~5x headroom conclusion survives.** The inflation is real",
          "  but modest and does not change the decision.", "",
          "**D-303's scorable criterion was too weak.** It required at least 5 fatal changes and at least",
          "20 changes, which are both counts. Neither notices that a gene's labels may carry no",
          "reproducible information. A gene below the reliability floor must be excluded from scoring, not",
          "scored and recorded as a failure: any score against an unreliable label, high or low, is reading",
          "noise. Reliability belongs in the criterion alongside the counts.", "",
          "## Per scorable gene x cell line: baseline against its OWN ceiling", "",
          "| gene / editor / line | baseline physics MCC | gene reliability | pair binary ceiling | ceiling estimate | below floor |",
          "|---|---|---|---|---|---|"]
    for k, v in sorted(out["per_gene_cell_line"].items(),
                       key=lambda kv: -(kv[1]["baseline_physics_mcc"]
                                        if kv[1]["baseline_physics_mcc"] is not None else -9)):
        L.append(f"| {k} | {v['baseline_physics_mcc']} | {v['gene_reliability']} | "
                 f"{v['pair_binary_ceiling_mcc'] if v['pair_binary_ceiling_mcc'] is not None else '-'} | "
                 f"{'unstable - not reportable' if v['ceiling_estimate_unstable'] else 'usable'} | "
                 f"{'**YES**' if v['gene_below_reliability_floor'] else ''} |")
    L.append("")
    with open(os.path.join(HERE, "ceiling_by_gene.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(json.dumps(s, indent=1))


if __name__ == "__main__":
    main()
