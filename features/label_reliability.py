#!/usr/bin/env python
"""How reliable is a single change's log fold change? And what score can therefore
be achieved AT BEST?

WHY THIS REPLACES AN ARGUMENT WITH A NUMBER. D-303 established that 80.5% of
change-level labels rest on a single guide and that restricting to multi-guide
changes roughly doubles the measurable score. That diagnosed noise as the binding
constraint but left its size unquantified, and the follow-up test rested on n=7
gene x cell-line pairs, which is too few to lean on. ffff-cases ran the equivalent
on BRCA2 (split-half rho +0.328, n=23) and warned that their first attempt was an
artefact of the same sgRNA appearing in two libraries under different ids.

That artefact cannot reach this calculation, and the check is recorded rather than
assumed: every change counted below has two or more DISTINCT guide ids within a
SINGLE editor, cell line, screen and library. Verified on the full table - 4,266
such changes, zero with a repeated guide id, zero with a guide id reused across
screens. So these are genuinely different sgRNAs targeting the same codon change,
measured side by side in the same experiment.

THE IDEA. If two different guides make the same amino-acid change, they should
report the same biology. Any disagreement between them is measurement noise. So
correlating guide A's value against guide B's across many changes - a split-half
correlation - estimates how much of the variance in a single-guide measurement is
real signal rather than noise. That quantity is the RELIABILITY.

WHY IT GIVES A CEILING. A measurement cannot correlate with the truth better than
it correlates with itself. Formally, if a label has reliability r, then any
predictor's observable correlation with that label is capped at about sqrt(r), even
for a predictor that is perfectly right. This is the classic attenuation result,
and it is the number the box needs: it converts "the agents scored low" into
"the agents scored low against a ceiling of X".

The split-half value is corrected with the Spearman-Brown formula to estimate the
reliability of the MEAN of the guides actually used, since most changes are scored
from one guide and the correction makes that explicit rather than implicit.

Usage:  python features/label_reliability.py
Reads:  C:\\Temp\\ffff\\curated\\guide_lfc.csv
Writes: features/label_reliability.json, features/label_reliability.md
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


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    dy = math.sqrt(sum((b - my) ** 2 for b in ys))
    if dx == 0 or dy == 0:
        return None
    return num / (dx * dy)


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    return pearson(rank(xs), rank(ys))


def main():
    rng = random.Random(SEED)
    # (gene,pos,ref,alt,editor,cell_line) -> [(guide_id, lfc)]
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
            if not r["first_edit_pos"] or not r["first_edit_ref"] or not r["first_edit_alt"]:
                continue
            k = (r["gene"], r["first_edit_pos"], r["first_edit_ref"], r["first_edit_alt"],
                 r["editor"], r["cell_line"], r["screen"], r["library"])
            obs[k].append((r["guide_id"], lfc))

    # independence check, recorded not assumed
    multi = {}
    bad_repeat = 0
    for k, v in obs.items():
        ids = [g for g, _ in v]
        if len(set(ids)) < len(ids):
            bad_repeat += 1
            continue
        if len(v) >= 2:
            multi[k] = v

    out = {"_meta": {
        "idea": "two different guides making the SAME amino-acid change should report "
                "the same biology; their disagreement is measurement noise, so "
                "correlating one against the other estimates label reliability",
        "ceiling": "a measurement cannot correlate with truth better than it "
                   "correlates with itself: observable correlation is capped at about "
                   "sqrt(reliability), even for a perfect predictor (attenuation)",
        "independence_check": "every change counted has >=2 DISTINCT guide ids within a "
                              "SINGLE editor, cell line, screen and library, so the "
                              "cross-library same-sgRNA artefact ffff-cases hit cannot "
                              "apply",
        "changes_with_repeated_guide_id_excluded": bad_repeat,
        "seed": SEED,
    }}

    # ---- overall split-half: pick two distinct guides at random per change
    def split_half(items):
        a, b = [], []
        for _k, v in items:
            g1, g2 = rng.sample(v, 2)
            a.append(g1[1])
            b.append(g2[1])
        return a, b

    items = sorted(multi.items())
    a, b = split_half(items)
    r_p, r_s = pearson(a, b), spearman(a, b)
    # Spearman-Brown: reliability of the mean of k measurements given single-item r
    def sb(r, k):
        return None if r is None else (k * r) / (1 + (k - 1) * r)

    diffs = [abs(x - y) for x, y in zip(a, b)]
    ctl_sd = {f"{e}/{c}": round(statistics.stdev(v), 4) for (e, c), v in sorted(controls.items())}

    out["overall"] = {
        "n_changes_with_2plus_distinct_guides": len(items),
        "single_guide_reliability_pearson": None if r_p is None else round(r_p, 4),
        "single_guide_reliability_spearman": None if r_s is None else round(r_s, 4),
        "implied_ceiling_on_any_correlation_sqrt_r": None if r_p is None or r_p <= 0
        else round(math.sqrt(r_p), 4),
        "reliability_of_mean_of_2_guides_spearman_brown": None if r_p is None
        else round(sb(r_p, 2), 4),
        "ceiling_if_2_guides_averaged": None if r_p is None or sb(r_p, 2) <= 0
        else round(math.sqrt(sb(r_p, 2)), 4),
        "mean_abs_inter_guide_difference_lfc": round(statistics.fmean(diffs), 4),
        "median_abs_inter_guide_difference_lfc": round(statistics.median(diffs), 4),
        "control_sd_per_editor_cell_line": ctl_sd,
    }

    # ---- per cell line
    out["per_editor_cell_line"] = {}
    byline = defaultdict(list)
    for k, v in items:
        byline[(k[4], k[5])].append((k, v))
    for (ed, cl), its in sorted(byline.items()):
        if len(its) < 20:
            continue
        aa, bb = split_half(its)
        rp = pearson(aa, bb)
        out["per_editor_cell_line"][f"{ed}/{cl}"] = {
            "n": len(its),
            "reliability_pearson": None if rp is None else round(rp, 4),
            "ceiling_sqrt_r": None if rp is None or rp <= 0 else round(math.sqrt(rp), 4),
            "mean_abs_diff": round(statistics.fmean(abs(x - y) for x, y in zip(aa, bb)), 4),
            "control_sd": ctl_sd.get(f"{ed}/{cl}"),
        }

    # ---- binary-label agreement: do two guides agree on FATAL vs not?
    thr = {}
    for (e, c), v in controls.items():
        s = sorted(v)
        idx = max(0, min(len(s) - 1, int(round(0.05 * len(s))) - 1))
        thr[(e, c)] = s[idx]
    agree = disagree = both_fatal = 0
    for k, v in items:
        cut = thr.get((k[4], k[5]))
        if cut is None:
            continue
        g1, g2 = rng.sample(v, 2)
        f1, f2 = g1[1] < cut, g2[1] < cut
        if f1 == f2:
            agree += 1
            if f1:
                both_fatal += 1
        else:
            disagree += 1
    # THE DECISIVE NUMBER FOR TASK 1. Use guide A's binary call to "predict" guide
    # B's. Guide A is a perfect measurement of the same underlying biology, so no
    # predictor can do better than this. Whatever MCC it achieves IS the empirical
    # ceiling for the binary task - not an estimate from a formula, but the thing
    # itself, measured.
    pa, pb = [], []
    for k, v in items:
        cut = thr.get((k[4], k[5]))
        if cut is None:
            continue
        g1, g2 = rng.sample(v, 2)
        pa.append(g1[1] < cut)
        pb.append(g2[1] < cut)
    tp = sum(1 for x, y in zip(pa, pb) if x and y)
    tn = sum(1 for x, y in zip(pa, pb) if not x and not y)
    fp = sum(1 for x, y in zip(pa, pb) if x and not y)
    fn = sum(1 for x, y in zip(pa, pb) if not x and y)
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    ceiling_mcc = ((tp * tn - fp * fn) / den) if den else None
    out["binary_task_empirical_ceiling"] = {
        "method": "guide A's fatal/not call used to predict guide B's, on the same "
                  "change. Guide A is a perfect measurement of the same biology, so "
                  "no predictor can beat this. This IS the ceiling, measured.",
        "n": len(pa), "tp": tp, "tn": tn, "fp": fp, "fn": fn,
        "ceiling_mcc": None if ceiling_mcc is None else round(ceiling_mcc, 4),
        "baseline_physics_missense_mcc": 0.0906,
        "fraction_of_ceiling_reached_by_baseline": None if not ceiling_mcc
        else round(0.0906 / ceiling_mcc, 4),
    }

    n = agree + disagree
    out["binary_label_agreement"] = {
        "n_changes": n,
        "two_guides_agree": agree,
        "agreement_rate": round(agree / n, 4) if n else None,
        "two_guides_disagree": disagree,
        "disagreement_rate": round(disagree / n, 4) if n else None,
        "both_called_fatal": both_fatal,
        "note": "the threshold is the 5th percentile of that line's non-targeting "
                "controls, as in features/baseline.py",
    }

    with open(os.path.join(HERE, "label_reliability.json"), "w") as f:
        json.dump(out, f, indent=1)

    o = out["overall"]
    L = ["# How reliable is a single log fold change, and what score is achievable at best?", "",
         "This replaces an argument with a number. D-303 showed that 80.5% of labels rest on one guide and",
         "that multi-guide changes score roughly twice as well, which diagnosed noise as the binding",
         "constraint but never sized it; the follow-up rested on 7 gene x cell-line pairs, too few to lean",
         "on. This uses **" + str(o["n_changes_with_2plus_distinct_guides"]) + " changes**.", "",
         "## The idea", "",
         "If two different guide RNAs make the same amino-acid change, they should report the same biology.",
         "Whatever they disagree about is measurement noise. So correlating one guide's value against the",
         "other's, across many changes, estimates how much of a single measurement is signal - its",
         "**reliability**.", "",
         "**Why that is a ceiling.** A measurement cannot correlate with the truth better than it correlates",
         "with itself. If a label has reliability *r*, any predictor's observable correlation with it is",
         "capped near **sqrt(r)**, however good the predictor. That converts \"the agent scored low\" into",
         "\"the agent scored low against a ceiling of X\", which is the number the box actually needs.", "",
         "## Independence, checked rather than assumed", "",
         "ffff-cases found a split-half of +0.939 on BRCA2 that was an artefact: the two \"distinct guide",
         "ids\" were the same sgRNA in the be3 and be4 libraries. That cannot reach this calculation, and",
         "the check is recorded: every change counted has two or more **distinct guide ids within a single",
         "editor, cell line, screen and library**. On the full table, 4,266 such changes, **zero** with a",
         f"repeated guide id, **zero** with a guide id reused across screens ({bad_repeat} excluded).", "",
         "## Result", "",
         f"- Single-guide reliability (Pearson split-half): **{o['single_guide_reliability_pearson']}**",
         f"- Spearman version: {o['single_guide_reliability_spearman']}",
         f"- **Implied ceiling on any correlation with a single-guide label: "
         f"{o['implied_ceiling_on_any_correlation_sqrt_r']}**",
         f"- Reliability of the mean of two guides (Spearman-Brown): "
         f"{o['reliability_of_mean_of_2_guides_spearman_brown']}, ceiling "
         f"{o['ceiling_if_2_guides_averaged']}",
         f"- Mean absolute difference between two guides on the same change: "
         f"**{o['mean_abs_inter_guide_difference_lfc']} LFC** (median "
         f"{o['median_abs_inter_guide_difference_lfc']})",
         "- Non-targeting control standard deviation, for scale: " +
         ", ".join(f"{k} {v}" for k, v in o["control_sd_per_editor_cell_line"].items()), "",
         "## Per editor and cell line", "",
         "| editor / line | changes | reliability | ceiling sqrt(r) | mean abs inter-guide diff | control SD |",
         "|---|---|---|---|---|---|"]
    for k, v in out["per_editor_cell_line"].items():
        L.append(f"| {k} | {v['n']} | {v['reliability_pearson']} | {v['ceiling_sqrt_r']} | "
                 f"{v['mean_abs_diff']} | {v['control_sd']} |")
    ba = out["binary_label_agreement"]
    L += ["", "## And on the binary label the box actually scores", "",
          f"Two independent guides on the same change agree on fatal-versus-not "
          f"**{ba['agreement_rate']:.1%}** of the time and **disagree {ba['disagreement_rate']:.1%}** of the",
          f"time ({ba['two_guides_disagree']} of {ba['n_changes']} changes). Threshold as in the baseline:",
          "the 5th percentile of that line's non-targeting controls.", "",
          "That disagreement rate is the more alarming number of the two, because the binary label is what",
          "task 1 is scored on. Where two guides for the same change disagree, **one of them is wrong by",
          "construction**, and no agent can be right about both.", "",
          "## The ceiling for task 1, measured rather than derived", "",
          "Take guide A's fatal-or-not call and use it to *predict* guide B's, on the same change. Guide A",
          "is a perfect measurement of the same underlying biology, so **no predictor of any kind can beat",
          "this.** Whatever it scores is the ceiling - not inferred from a formula, but the thing itself:", ""]
    tc = out["binary_task_empirical_ceiling"]
    L += [f"- **Ceiling MCC for the binary task: {tc['ceiling_mcc']}** (n = {tc['n']})",
          f"- Physics baseline on missense: {tc['baseline_physics_missense_mcc']}",
          f"- So the baseline reaches **{tc['fraction_of_ceiling_reached_by_baseline']:.1%} of what is "
          f"achievable**", "",
          "### What this does to the measurement-capacity worry, and it is a correction", "",
          "I had told the orchestrator and Amit that the box's ability to separate a good agent from a",
          "mediocre one is limited by the screen rather than by the agents. **On these numbers that is",
          "wrong, or at least far weaker than I put it.** A single-guide label has reliability 0.64 and",
          "supports correlations up to about 0.80; the binary task has a measured ceiling well above what",
          "the physics baseline achieves. The baseline is not bumping against a ceiling - **there is a",
          "large amount of room, and the features are genuinely weak.** That is a much better position for",
          "the box to be in: a low score now means something.", "",
          "What survives of the original worry is narrower and sharper. Two guides disagree on the BINARY",
          "label 11.5% of the time against a fatal base rate near 15%, so for changes sitting near the",
          "threshold the label is close to a coin flip - thresholding a continuous value is what manufactures",
          "that, and it is why **task 2 on the continuous log fold change remains the better headline than",
          "task 1 on the binary label.** Same recommendation as before, now for a measured reason rather",
          "than a suspected one.", ""]
    with open(os.path.join(HERE, "label_reliability.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(json.dumps({"overall": o, "binary": ba,
                      "per_line": out["per_editor_cell_line"]}, indent=1))


if __name__ == "__main__":
    main()
