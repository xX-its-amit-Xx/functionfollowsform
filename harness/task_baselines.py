"""What does CHANCE score on each of the box's three tasks? Measured, by simulation, per task.

    python -P harness/task_baselines.py [--box ffff-proto6]

WHY THIS HAS TO EXIST. No score on this box is interpretable without it. A reported
`mean_missense_mcc` of 0.18 means one thing if chance is 0.00 +/- 0.04 and nothing at all if chance is
0.00 +/- 0.25, and until this script ran nobody here knew which. Amit asked for exactly this on
2026-12-02, and the asking exposed two wrong premises - one of his and one of mine - which are recorded
below rather than quietly fixed, because each changes what the number means.

WHAT CHANCE MEANS DEPENDS ENTIRELY ON THE METRIC, so each task is handled on its own terms:

  TASK 1, labels, scored by `mean_missense_mcc` - the mean over the three target proteins of the
  Matthews correlation coefficient between called-fatal and truly-fatal, over missense changes whose
  truth is fatal or tolerated and whose answer commits to one of those. MCC is a correlation, so its
  expectation under random guessing is ZERO, not the fatal rate. A baseline near 0.18 would be the
  FATAL SHARE, which is what an accuracy-style baseline measures and is not what this box scores. The
  number that matters is therefore not the centre but the SPREAD: with so few decided changes per
  protein, chance scores far from zero often, and that spread is the bar any real score must clear.

  TASK 2, values, scored per protein by the correlation between predicted and measured log fold change.
  Here Amit's expectation - that guessing the mean log fold change performs best - is true for SQUARED
  ERROR and false for CORRELATION. A constant prediction has no variance, so it has no ranking, and the
  box's own code returns 0.0 for it by the `a.std() and b.std()` guard. Regression to the mean is the
  optimal strategy under one metric and worthless under the other, so both are reported here, with the
  mean itself, and the choice of metric is put back to him as a decision rather than settled quietly.

  TASK 3, mechanism, which is NOT scored by a judge, in this box or any earlier one. The scorer reads
  the agent's own consistency and the mix of classes it used, against no ground truth at all - its own
  docstring says "on nothing else". So a judge cannot be calibrated here because there is no judge. What
  the measurement below shows instead is the live defect behind the question: an agent that answers
  `unexplained` everywhere is not penalised, it is UNSCORED, which is cheaper than being wrong.

Every figure is computed from the box's own held-out answers, which is legitimate for the box's author
and is not skill tuning: chance level is a property of the task, not of any skill, and no skill is
touched or fitted here.
"""
import argparse
import collections
import json
import math
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FATAL, TOLERATED, UNDETERMINED = 1, 0, 2
TRIALS = 4000


def mcc(pred, true):
    tp = sum(1 for p, t in zip(pred, true) if p and t)
    tn = sum(1 for p, t in zip(pred, true) if not p and not t)
    fp = sum(1 for p, t in zip(pred, true) if p and not t)
    fn = sum(1 for p, t in zip(pred, true) if not p and t)
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return None if d == 0 else (tp * tn - fp * fn) / d


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if sx == 0 or sy == 0:
        return 0.0          # exactly what the box returns: `a.std() and b.std()` is falsy
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)


def spread(vals):
    v = sorted(x for x in vals if x is not None)
    if not v:
        return None
    return {"mean": sum(v) / len(v), "p2.5": v[int(0.025 * len(v))],
            "p50": v[len(v) // 2], "p97.5": v[min(len(v) - 1, int(0.975 * len(v)))],
            "n": len(v), "undefined": len(vals) - len(v)}


def show(name, s, note=""):
    if s is None:
        print(f"  {name:<40} undefined in every trial")
        return
    print(f"  {name:<40} {s['mean']:>+7.4f}   95% of trials [{s['p2.5']:+.4f}, {s['p97.5']:+.4f}]"
          f"   {s['undefined']} undefined{('   ' + note) if note else ''}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--box", default="ffff-proto6")
    a = ap.parse_args()
    box = os.path.join(ROOT, "starter", "sandboxes", a.box)
    meta = json.load(open(os.path.join(box, "private", "case_meta.json"), encoding="utf-8"))
    cases = meta["cases"]
    targets = sorted({c["gene"] for c in cases.values()})
    rng = random.Random(20261202)

    # Mirror the box's own selection: missense only, truth decided (not undetermined).
    per = {}
    for g in targets:
        rows = [c for c in cases.values() if c["gene"] == g and c.get("alt_aa") != "*"
                and c["outcome"] != UNDETERMINED]
        per[g] = rows
    fatal_share = {g: sum(1 for r in per[g] if r["outcome"] == FATAL) / len(per[g]) if per[g] else 0
                   for g in targets}

    print(f"BOX {a.box}: {len(cases)} held-out changes over {', '.join(targets)}")
    byo = collections.Counter(c["outcome"] for c in cases.values())
    print(f"held-out outcomes: {byo[FATAL]} fatal, {byo[TOLERATED]} tolerated, "
          f"{byo[UNDETERMINED]} undetermined")
    print("\nthe set TASK 1 is actually scored on - missense, truth decided:")
    for g in targets:
        nf = sum(1 for r in per[g] if r["outcome"] == FATAL)
        print(f"  {g:<9} {len(per[g]):>3} scorable  ({nf} fatal, {len(per[g]) - nf} tolerated, "
              f"fatal share {fatal_share[g]:.3f})")
    thin = [g for g in targets if len(per[g]) < 12]
    print(f"\nSo the whole of task 1 rests on {sum(len(per[g]) for g in targets)} changes, "
          f"{'with ' + ', '.join(thin) + ' thinnest' if thin else 'spread over three proteins'}.")
    print("That is the first thing to know about any score on it: the sample is small, so chance is")
    print("noisy, and a mean over three proteins inherits each protein's noise.\n")

    # ---------------- TASK 1 ----------------
    print("=" * 100)
    print("TASK 1  mean_missense_mcc.  MCC is a CORRELATION, so chance centres on ZERO, not on 0.18.")
    print("=" * 100)
    strategies = {
        "coin flip (50/50 fatal/tolerated)": lambda g: FATAL if rng.random() < 0.5 else TOLERATED,
        "prior-matched (this gene's fatal share)": lambda g: (FATAL if rng.random() < fatal_share[g]
                                                              else TOLERATED),
        "panel-prior (0.183 everywhere)": lambda g: FATAL if rng.random() < 0.183 else TOLERATED,
        "always fatal": lambda g: FATAL,
        "always tolerated": lambda g: TOLERATED,
        "always undetermined (total abstention)": lambda g: UNDETERMINED,
    }
    for label, pick in strategies.items():
        means, per_gene = [], collections.defaultdict(list)
        for _ in range(TRIALS):
            vals = []
            for g in targets:
                rows = per[g]
                pred = [pick(g) for _ in rows]
                dec = [i for i in range(len(rows)) if pred[i] != UNDETERMINED]
                if len(dec) < 6:
                    vals.append(None)
                    per_gene[g].append(None)
                    continue
                v = mcc([pred[i] == FATAL for i in dec], [rows[i]["outcome"] == FATAL for i in dec])
                vals.append(v)
                per_gene[g].append(v)
            means.append(sum(vals) / len(vals) if all(v is not None for v in vals) else None)
        show(label, spread(means))
    print("\n  READ THIS AS: chance is centred on zero and the 95% band is what a real score must clear.")
    print("  `always fatal` and `always tolerated` are UNDEFINED, not zero - one label for every change")
    print("  leaves the coefficient without a denominator, and the box says so rather than scoring it 0.")
    print("  Total abstention is withheld, which is the gate that stops abstaining from being a strategy.")

    # ---------------- TASK 2 ----------------
    print("\n" + "=" * 100)
    print("TASK 2  per-protein correlation of predicted against measured log fold change.")
    print("=" * 100)
    allv = [c["lfc"] for c in cases.values() if c.get("lfc") is not None]
    gmean = sum(allv) / len(allv)
    print(f"  mean held-out log fold change, all proteins pooled: {gmean:+.4f}  (n={len(allv)})")
    for g in targets:
        v = [c["lfc"] for c in cases.values() if c["gene"] == g and c.get("lfc") is not None]
        print(f"    {g:<9} mean {sum(v) / len(v):+.4f}   n={len(v)}")
    print()
    rows_by_gene = {g: [c for c in cases.values() if c["gene"] == g and c.get("lfc") is not None]
                    for g in targets}
    # the constant predictor, which is the thing Amit expected to win
    const_means = []
    for g in targets:
        rows = rows_by_gene[g]
        const_means.append(pearson([gmean] * len(rows), [r["lfc"] for r in rows]))
    cm = [x for x in const_means if x is not None]
    print(f"  guess the mean everywhere        -> correlation {sum(cm) / len(cm):+.4f} on every protein")
    print("     because a constant has no variance, so it has no ranking to correlate. The box's own")
    print("     `a.std() and b.std()` guard returns 0.0 for it. Under CORRELATION, regression to the")
    print("     mean is not the best baseline - it is the WORTHLESS one, scoring exactly chance.")
    rand = []
    for _ in range(TRIALS // 4):
        vals = []
        for g in targets:
            rows = rows_by_gene[g]
            vals.append(pearson([rng.gauss(0, 1) for _ in rows], [r["lfc"] for r in rows]))
        v = [x for x in vals if x is not None]
        rand.append(sum(v) / len(v) if v else None)
    show("random values", spread(rand))
    # and the same question under squared error, where his expectation IS right
    print("\n  AND UNDER SQUARED ERROR, where the expectation is right:")
    for g in targets:
        rows = rows_by_gene[g]
        ys = [r["lfc"] for r in rows]
        my = sum(ys) / len(ys)
        rmse_g = math.sqrt(sum((gmean - y) ** 2 for y in ys) / len(ys))
        rmse_o = math.sqrt(sum((my - y) ** 2 for y in ys) / len(ys))
        print(f"    {g:<9} RMSE guessing the pooled mean {rmse_g:.4f};  "
              f"guessing THIS protein's own mean {rmse_o:.4f} (the optimal constant)")
    print("  So the two metrics disagree about the same prediction, which is why the box has to pick one")
    print("  and say which. It currently scores correlation only. THIS IS A DECISION FOR AMIT.")

    # ---------------- TASK 3 ----------------
    print("\n" + "=" * 100)
    print("TASK 3  mechanism.  There is NO judge in this box, so there is no judge to calibrate.")
    print("=" * 100)
    print("  The scorer reads two things and no ground truth:")
    print("    mechanism_consistency  - of the changes NOT labelled fatal, the share answered")
    print("                             `unexplained`. Claiming a death route for a cell you do not say")
    print("                             died is the inconsistency it catches.")
    print("    share_* / class_mix    - descriptive shares of the classes used on fatal-labelled changes.")
    print("  Its own docstring: scored on the agent's own consistency and the mix of classes, and on")
    print("  nothing else. So `vague terms scoring well` cannot be calibrated against a judge here.")
    print()
    print("  WHAT THE REAL DEFECT IS, and it is worse than scoring vagueness well:")
    n_fatal_held = byo[FATAL]
    print(f"    An agent that answers `unexplained` for all {len(cases)} held-out changes gets")
    print("    mechanism_consistency = 1.000 (perfect), share_unexplained = 1.000, and")
    print("    mechanism_class_mix = NOT COMPARABLE - withheld, because fewer than 4 changes carry a")
    print("    named class. It is not penalised for vagueness. It is UNSCORED, which costs less than")
    print("    being wrong. Vagueness is currently the dominant strategy on task 3.")
    print(f"    And the ceiling is thin anyway: only {n_fatal_held} held-out changes are truly fatal, so")
    print("    at most that many mechanism claims can even be made.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
