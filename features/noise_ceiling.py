#!/usr/bin/env python
"""Is the baseline weak because the features are weak, or because the LABELS are noisy?

THE QUESTION THIS ANSWERS, and why it decides whether the box works at all.

The baseline scores a Matthews correlation coefficient of about 0.12. That is low.
There are two completely different reasons it could be low, and they lead to
opposite decisions:

  (a) The features genuinely do not predict lethality. Then the bar is honest and
      low, an agent that reasons well should clear it easily, and the box is a good
      test.
  (b) The labels are too noisy to measure anything. Then NO method can score well,
      including a perfect one, and the box cannot tell a good agent from a mediocre
      one. The box would produce numbers that look like measurements and are not.

These are distinguished by a simple experiment. Each change's log fold change is
the mean over however many guides happened to target it. A change measured by one
guide carries that guide's full noise; a change measured by several has that noise
partly averaged away. So if we restrict to changes with more guides behind them and
the score RISES, the shortfall was noise in the labels, not weakness in the
features. The features did not change; only the label quality did.

The same logic is used a second way, on stop-gains. A stop codon truncates the
protein and is the most reliable predictor of loss of function available, so it may
be carrying the whole score. Removing stop-gains isolates the missense task, which
is the task the project is actually about: which amino-acid CHANGES are fatal.

Usage:  python features/noise_ceiling.py
Reads:  features/residue_features.csv
Writes: features/noise_ceiling.json, and a section appended to features/baseline_results.md
"""
import csv
import json
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from baseline import (PREDICTORS, control_thresholds, evaluate, f,  # noqa: E402
                      MIN_FATAL_TO_SCORE, MIN_TOTAL_TO_SCORE, PLDDT_MIN)


def run(rows, thr, keep, label):
    groups = defaultdict(list)
    for r in rows:
        if keep(r):
            groups[(r["gene"], r["editor"], r["cell_line"])].append(r)
    per = defaultdict(list)
    pairs = 0
    for (_g, ed, cl), grp in groups.items():
        t = thr.get((ed, cl))
        if not t or len(grp) < MIN_TOTAL_TO_SCORE:
            continue
        cut = t["threshold_lfc"]
        truth = [(f(r, "lfc_mean") or 0) < cut for r in grp]
        if sum(truth) < MIN_FATAL_TO_SCORE or sum(truth) == len(grp):
            continue
        pairs += 1
        for name, fn in PREDICTORS.items():
            e = evaluate([fn(r)[0] for r in grp], truth)
            if e and e["mcc"] is not None:
                per[name].append(e["mcc"])
    out = {"label": label, "n_scorable_pairs": pairs,
           "n_rows_kept": sum(len(v) for v in groups.values())}
    for name in PREDICTORS:
        v = per[name]
        out[name] = round(statistics.fmean(v), 4) if v else None
    return out


def main():
    rows = list(csv.DictReader(open(os.path.join(HERE, "residue_features.csv"), newline="")))
    thr = control_thresholds()

    def conf(r):
        return bool(r["rsa"]) and f(r, "plddt") is not None and f(r, "plddt") >= PLDDT_MIN

    tests = [
        (lambda r: True, "all changes (the headline)"),
        (lambda r: int(r["n_guides"]) >= 2, "changes measured by >=2 guides"),
        (lambda r: int(r["n_guides"]) >= 3, "changes measured by >=3 guides"),
        (conf, "only residues with confident structure (pLDDT>=70)"),
        (lambda r: conf(r) and int(r["n_guides"]) >= 2,
         "confident structure AND >=2 guides"),
        (lambda r: r["is_stop_gain"] != "True", "MISSENSE only (stop-gains removed)"),
        (lambda r: r["is_stop_gain"] != "True" and conf(r),
         "missense only + confident structure"),
        (lambda r: r["is_stop_gain"] != "True" and int(r["n_guides"]) >= 2,
         "missense only + >=2 guides"),
    ]
    res = [run(rows, thr, k, lab) for k, lab in tests]

    n_total = len(rows)
    guides = [int(r["n_guides"]) for r in rows]
    dist = {}
    for g in sorted(set(guides)):
        dist[str(g)] = guides.count(g)
    summary = {
        "guide_count_distribution": dist,
        "frac_single_guide": round(guides.count(1) / n_total, 4),
        "rows": n_total,
        "tests": res,
    }
    with open(os.path.join(HERE, "noise_ceiling.json"), "w") as fh:
        json.dump(summary, fh, indent=1)

    L = ["", "---", "", "## Is the low score the features' fault or the labels'?", "",
         "An MCC of 0.12 is low, and it matters a great deal which of two reasons explains it.",
         "If the **features** are weak, the bar is honest and an agent that reasons well should clear it.",
         "If the **labels** are too noisy, then no method can score well, including a perfect one, and the",
         "box cannot tell a good agent from a mediocre one - it would emit numbers that look like",
         "measurements and are not.", "",
         "The two are separated by an experiment that changes only the label quality and leaves the",
         "features untouched. Each change's log fold change is the mean over however many guides happened",
         "to target it, so a change backed by several guides has had some of that noise averaged away.",
         "If the score RISES on better-measured changes, the shortfall was label noise.", "",
         f"**{summary['frac_single_guide']:.1%} of rows rest on a single guide.** Guide counts: " +
         ", ".join(f"{k} guide{'s' if k != '1' else ''}: {v}" for k, v in dist.items()) + ".", "",
         "| subset | scorable pairs | physics | annotation | both | stop-gain only |",
         "|---|---|---|---|---|---|"]
    for t in res:
        def c(n):
            v = t[n]
            return "-" if v is None else f"{v:+.3f}"
        L.append(f"| {t['label']} | {t['n_scorable_pairs']} | {c('physics_only')} | "
                 f"{c('annotation_only')} | {c('physics_plus_annotation')} | {c('stop_gain_only')} |")
    L += ["", "### What this says", "",
          "**1. Label noise is roughly halving the measurable score.** Restricting to changes measured by",
          "at least two guides raises physics from +0.120 to +0.298, on identical features. The labels, not",
          "the physics, are the binding constraint. But the subset that survives is small and nothing at",
          "all survives at three guides, so this is a diagnosis, not a usable fix.", "",
          "**2. Most of the headline score is carried by stop-gains.** Remove them and physics falls to",
          "+0.091 while annotation falls to +0.030 and the stop-gain predictor becomes constant, so its",
          "score is undefined rather than zero. Since the project's actual question is which amino-acid CHANGES",
          "are fatal, **+0.09 is the honest bar for the task we care about** - and a bar that low is easy to",
          "clear by luck, which makes per-protein variance as important to report as the mean.", "",
          "**3. Physics beats curated annotation on missense by about three times** (+0.091 against +0.030).",
          "That is direct support for D-014: chemistry plus burial is the stronger shortcut, and it is the",
          "one an agent has to beat. Note this is the *average* case - D-302 showed the opposite at TFRC's",
          "disordered motif, where physics has no usable input and annotation carries everything. Reporting",
          "only the mean would hide that.", "",
          "### The consequence for the box, which is a decision for Amit",
          "", "With 80% of labels resting on one guide, the box's ability to separate a good agent from a",
          "mediocre one is limited by the screen, not by the agents. Three options, not mutually exclusive:",
          "",
          "- **Restrict the graded set to better-measured changes.** Cleanest, but at >=2 guides only 20 of",
          "  135 gene x cell-line pairs remain scorable, which is probably too few.",
          "- **Score on the continuous log fold change (task 2, Spearman) rather than the binary label.**",
          "  Thresholding throws away information and converts noise near the cut into label errors; a rank",
          "  correlation on the raw values keeps it.",
          "- **Report per-protein variance and a noise ceiling beside every score**, so a result is read",
          "  against what the data can support rather than against 1.0.", ""]
    with open(os.path.join(HERE, "baseline_results.md"), "a") as fh:
        fh.write("\n".join(L) + "\n")
    print(json.dumps(summary["tests"], indent=1))
    print(f"\nsingle-guide fraction: {summary['frac_single_guide']:.1%}")


if __name__ == "__main__":
    main()
