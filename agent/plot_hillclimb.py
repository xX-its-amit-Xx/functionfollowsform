"""Figure for the nested harness search: per-repetition nested MCC and per-protein held-out MCC.

Usage: uv run --with numpy --with matplotlib python -I agent/plot_hillclimb.py NESTED.json NULL.json OUT.png
NESTED.json is `nested_eval.py nested` output, NULL.json is `nested_eval.py null` output.
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys
NESTED, NULLF, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
R = json.load(open(NESTED))["records"]
NULL = json.load(open(NULLF))["summary"]
GENES = ["HNRNPU", "KPNB1", "SF3B1"]

def rep_score(r, m):
    if m in ("v3", "v4"):
        return float(np.mean([r[m]["primary"][g] for g in GENES]))
    return float(np.mean([r["folds"][g][m]["primary"] for g in GENES]))

methods = ["hill", "grid", "v3", "v4"]
labels = {"hill": "12-feature\nhillclimb", "grid": "v3/v4\ngrid", "v3": "v3\n(fixed)", "v4": "v4\n(fixed)"}
scores = {m: np.array([rep_score(r, m) for r in R]) for m in methods}
for m in methods:
    print(m, round(scores[m].mean(), 3), round(scores[m].std(ddof=1), 3), len(scores[m]))

fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={"width_ratios": [1.1, 1]})
rng = np.random.default_rng(0)
colors = {"hill": "#1f77b4", "grid": "#2ca02c", "v3": "#7f7f7f", "v4": "#d62728"}
for i, m in enumerate(methods):
    v = scores[m]
    ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=22, alpha=0.6, color=colors[m])
    lo, hi = np.percentile(v, [2.5, 97.5])
    ax.plot([i, i], [lo, hi], color="black", lw=2)
    ax.plot([i - 0.2, i + 0.2], [v.mean()] * 2, color="black", lw=2.5)
ax.axhline(NULL["hill"]["p95"], ls="--", color="#1f77b4", lw=1, label=f"shuffled-label p95, hillclimb ({NULL['hill']['p95']:+.2f})")
ax.axhline(NULL["grid"]["p95"], ls=":", color="#2ca02c", lw=1, label=f"shuffled-label p95, grid ({NULL['grid']['p95']:+.2f})")
ax.axhline(0.184, ls="-.", color="gray", lw=1, label="box random 95th percentile (+0.184)")
ax.set_xticks(range(len(methods)))
ax.set_xticklabels([labels[m] for m in methods])
ax.set_ylabel("nested MCC (mean over 3 held-out proteins)")
ax.set_title("A. Each dot = one nested repetition (12 total)\nbar = mean, whiskers = 95% range over repetitions")
ax.legend(fontsize=7, loc="lower right")
ax.set_ylim(-0.05, 0.5)

proteins = GENES
x = np.arange(len(proteins))
w = 0.2
for j, (m, lab) in enumerate([("hill", "hillclimb"), ("grid", "grid"), ("v4", "v4 fixed"), ("v3", "v3 fixed")]):
    if m in ("v3", "v4"):
        means = [np.mean([r[m]["primary"][g] for r in R]) for g in proteins]
        sds = [np.std([r[m]["primary"][g] for r in R], ddof=1) for g in proteins]
    else:
        means = [np.mean([r["folds"][g][m]["primary"] for r in R]) for g in proteins]
        sds = [np.std([r["folds"][g][m]["primary"] for r in R], ddof=1) for g in proteins]
    bx.bar(x + (j - 1.5) * w, means, w, yerr=sds, capsize=3, label=lab,
           color={"hill": "#1f77b4", "grid": "#2ca02c", "v4": "#d62728", "v3": "#7f7f7f"}[m])
bx.set_xticks(x)
bx.set_xticklabels(proteins)
bx.axhline(0, color="black", lw=0.8)
bx.set_ylabel("held-out MCC (mean ± sd over 12 repetitions)")
bx.set_title("B. Per protein: each learned on the other two")
bx.legend(fontsize=8)

fig.suptitle("ffff-proto2 harness: nested leave-one-protein-out, primary regime (3000 iters)", fontsize=11)
fig.tight_layout()
fig.savefig(OUT, dpi=150)
print("saved")
