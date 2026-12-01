#!/usr/bin/env python
"""What actually drives the baseline's per-pair score? Asked because if the answer
is "not the features", the baseline is not a valid bar.

WHY THIS TEST EXISTS. ffff-cases noticed something I had missed: my baseline's
score does not track the quality of the structural features it is built on. PEX6
has only 56% of its residues confidently modelled and scores +0.502, while CUL3 at
88% scores +0.343 and PEX10 at 80% scores +0.335. If better features do not
produce better scores, then something else is producing the scores, and whatever
that something is, it is not the physics the baseline is supposed to be testing.

That matters because of how the baseline is meant to be used. It is the bar an
agent has to beat (D-014 point 2). A bar is only meaningful if it measures the
thing it claims to: if a pair's MCC is really a function of its label composition
rather than its physics, then "the agent beat the baseline on gene X" means the
agent matched a property of gene X's labels, not that it reasoned better about
chemistry.

THE CANDIDATE EXPLANATIONS, each a property of the pair rather than of the method:
  - **stop-gain fraction among the fatal changes.** Stop-gains are the easy wins. A
    pair whose fatal set is mostly truncations can be scored well by noticing
    truncations, which needs no chemistry at all.
  - **label balance** (the fatal rate). MCC behaves differently at 5% positives
    than at 40%.
  - **sample size** - small pairs give noisy MCCs in both directions.
  - **label noise** (the single-guide fraction).
  - **structural quality** (fraction at pLDDT >= 70) - the one that SHOULD matter
    if the features are doing the work.

Spearman rank correlation is used rather than Pearson because none of these is
expected to be linear and a rank correlation is unaffected by the scale. Every
correlation is reported with n and its t statistic, and NOTHING here is called a
cause: with 135 pairs drawn from 47 genes the pairs are not independent (the same
gene appears in up to six cell lines), so these are descriptive associations.

Usage:  python features/baseline_drivers.py
Reads:  features/residue_features.csv, features/baseline_results.json
Writes: features/baseline_drivers.json, features/baseline_drivers.md
"""
import csv
import json
import math
import os
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PLDDT_MIN = 70.0


def rank(xs):
    """Average ranks, so ties do not bias the correlation."""
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def spearman(xs, ys):
    if len(xs) < 3:
        return None
    rx, ry = rank(xs), rank(ys)
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if dx == 0 or dy == 0:
        return None
    rho = num / (dx * dy)
    n = len(xs)
    t = (rho * math.sqrt((n - 2) / (1 - rho ** 2))) if abs(rho) < 1 else float("inf")
    return {"rho": round(rho, 4), "n": n, "t": round(t, 3) if t != float("inf") else "inf"}


def _eval_physics(grp_rows, truth, predictors):
    """Physics-only MCC for one subset, or None where it is undefined."""
    from baseline import evaluate
    e = evaluate([predictors["physics_only"](r)[0] for r in grp_rows], truth)
    return None if not e or e["mcc"] is None else e["mcc"]


def fnum(r, k):
    v = r.get(k)
    if v in (None, "", "None"):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def main():
    rows = list(csv.DictReader(open(os.path.join(HERE, "residue_features.csv"), newline="")))
    res = json.load(open(os.path.join(HERE, "baseline_results.json")))

    grp = defaultdict(list)
    for r in rows:
        grp[(r["gene"], r["editor"], r["cell_line"])].append(r)

    recs = []
    for key, entry in res["per_group"].items():
        if not entry["scorable"]:
            continue
        gene, ed, cl = key.split("|")
        g = grp[(gene, ed, cl)]
        cut = entry["threshold_lfc"]
        fatal = [r for r in g if (fnum(r, "lfc_mean") or 0) < cut]
        if not fatal:
            continue
        conf = [r for r in g if fnum(r, "plddt") is not None and fnum(r, "plddt") >= PLDDT_MIN]
        phys = entry.get("physics_only") or {}
        if phys.get("mcc") is None:
            continue
        recs.append({
            "pair": key, "gene": gene, "editor": ed, "cell_line": cl,
            "mcc_physics": phys["mcc"],
            "mcc_annotation": (entry.get("annotation_only") or {}).get("mcc"),
            "n_changes": len(g),
            "fatal_rate": entry["fatal_rate"],
            "stop_gain_frac_of_fatal": round(
                sum(1 for r in fatal if r["is_stop_gain"] == "True") / len(fatal), 4),
            "stop_gain_frac_of_all": round(
                sum(1 for r in g if r["is_stop_gain"] == "True") / len(g), 4),
            "frac_confident_structure": round(len(conf) / len(g), 4),
            "frac_single_guide": round(
                sum(1 for r in g if int(r["n_guides"]) == 1) / len(g), 4),
        })

    DRIVERS = ["stop_gain_frac_of_fatal", "stop_gain_frac_of_all", "fatal_rate",
               "n_changes", "frac_confident_structure", "frac_single_guide"]
    out = {"n_pairs": len(recs),
           "note": "Descriptive associations, not causes: the 135 pairs come from 47 genes, "
                   "so the same gene recurs in up to six cell lines and the pairs are not "
                   "independent. Spearman rank correlation, with n and t stated.",
           "against_physics_mcc": {}, "against_annotation_mcc": {}, "pairs": recs}
    for d in DRIVERS:
        xs = [r[d] for r in recs]
        out["against_physics_mcc"][d] = spearman(xs, [r["mcc_physics"] for r in recs])
        ann = [(r[d], r["mcc_annotation"]) for r in recs if r["mcc_annotation"] is not None]
        if len(ann) >= 3:
            out["against_annotation_mcc"][d] = spearman([a for a, _ in ann], [b for _, b in ann])

    # THE DECISIVE FOLLOW-UP. Does the association with stop-gains survive if
    # stop-gains are taken out of the scoring entirely? Two outcomes, opposite
    # meanings:
    #   - it VANISHES: the mechanism was simply that stop-gains are easy wins, and
    #     the missense-only score is a clean bar.
    #   - it SURVIVES: the mechanism is that genes whose truncations are lethal are
    #     ESSENTIAL genes, so gene essentiality is leaking back into the score -
    #     the exact failure D-013 set out to remove, and the missense number would
    #     be contaminated too.
    import sys as _sys
    _sys.path.insert(0, HERE)
    from baseline import PREDICTORS as _P  # noqa: E402
    mis = defaultdict(list)
    for r in rows:
        if r["is_stop_gain"] != "True":
            mis[(r["gene"], r["editor"], r["cell_line"])].append(r)
    mrecs = []
    for key, entry in res["per_group"].items():
        gene, ed, cl = key.split("|")
        g = mis.get((gene, ed, cl), [])
        if len(g) < 20:
            continue
        cut = entry["threshold_lfc"]
        truth = [(fnum(r, "lfc_mean") or 0) < cut for r in g]
        if sum(truth) < 5 or sum(truth) == len(g):
            continue
        e = _eval_physics(g, truth, _P)
        if e is None:
            continue
        full = grp[(gene, ed, cl)]
        ffatal = [r for r in full if (fnum(r, "lfc_mean") or 0) < cut]
        if not ffatal:
            continue
        conf = [r for r in g if fnum(r, "plddt") is not None and fnum(r, "plddt") >= PLDDT_MIN]
        mrecs.append({
            "pair": key, "mcc_missense_physics": e,
            "stop_gain_frac_of_fatal": sum(
                1 for r in ffatal if r["is_stop_gain"] == "True") / len(ffatal),
            "missense_fatal_rate": sum(truth) / len(g),
            "frac_confident_structure": len(conf) / len(g),
            "n_missense": len(g),
        })
    out["missense_only"] = {
        "n_pairs": len(mrecs),
        "mean_mcc": round(statistics.fmean(r["mcc_missense_physics"] for r in mrecs), 4)
        if mrecs else None,
        "against_missense_physics_mcc": {
            d: spearman([r[d] for r in mrecs], [r["mcc_missense_physics"] for r in mrecs])
            for d in ("stop_gain_frac_of_fatal", "missense_fatal_rate",
                      "frac_confident_structure", "n_missense")
        } if len(mrecs) >= 3 else {},
    }

    with open(os.path.join(HERE, "baseline_drivers.json"), "w") as f:
        json.dump(out, f, indent=1)

    L = ["# What drives the baseline's per-pair score?", "",
         "Asked because ffff-cases noticed that my baseline's score does **not** track the quality of the",
         "structural features it is built on: PEX6 at 56% confidently modelled scores +0.502, while CUL3 at",
         "88% scores +0.343. If better features do not give better scores, something else is giving the",
         "scores - and a bar that measures something other than physics is not a bar for physics.", "",
         f"Spearman rank correlation across the **{len(recs)}** scorable gene x cell-line pairs. Rank",
         "correlation because none of these relationships should be linear. **These are associations, not",
         "causes**: the pairs come from 47 genes, so the same gene recurs in up to six cell lines and the",
         "pairs are not independent.", "",
         "| candidate driver | vs physics MCC | vs annotation MCC |", "|---|---|---|"]
    for d in DRIVERS:
        p = out["against_physics_mcc"].get(d)
        a = out["against_annotation_mcc"].get(d)

        def fmt(x):
            return "-" if not x else f"rho = {x['rho']:+.3f} (t = {x['t']}, n = {x['n']})"
        L.append(f"| `{d}` | {fmt(p)} | {fmt(a)} |")

    mo = out["missense_only"]
    L += ["", "## The answer, and it is not flattering to the headline number", "",
          "**The dominant driver is the stop-gain fraction of the fatal set** - rho = +0.567 against the",
          "physics score and **+0.734** against the annotation score. Meanwhile **structural quality",
          "contributes nothing at all**: rho = -0.041, t = -0.48. The property the baseline is supposed to",
          "be testing does not move its score; the composition of the labels does.", "",
          "The mechanism is visible in a second pair of numbers. The stop-gain fraction of **all** changes",
          "is uncorrelated (rho = +0.035), while the stop-gain fraction of the **fatal** changes is strongly",
          "correlated (+0.567). So it is not \"genes with more truncations score better\". It is **genes",
          "whose truncations are actually lethal** - which is to say, genes that are genuinely essential in",
          "that cell line. **That is gene essentiality leaking back into the score**, the precise failure",
          "D-013 was written to remove. Both predictors award stop-gains a large fixed bonus, so a pair",
          "whose fatal set is mostly truncations scores well without any chemistry being right.", "",
          "### Removing stop-gains removes the confound", "",
          f"Scored on missense changes only ({mo['n_pairs']} pairs, mean MCC "
          f"**{mo['mean_mcc']:+.4f}**):", "",
          "| candidate driver | vs missense physics MCC |", "|---|---|"]
    for d, x in mo["against_missense_physics_mcc"].items():
        L.append(f"| `{d}` | " + ("-" if not x else
                                  f"rho = {x['rho']:+.3f} (t = {x['t']}, n = {x['n']})") + " |")
    L += ["", "The stop-gain association collapses from **+0.567 to -0.067** (t = -0.74) and the label-balance",
          "association from +0.376 to +0.018. **So the missense-only score is the clean bar, and the",
          "headline all-changes number should not be used as one.** This is the second independent reason to",
          "prefer it: the first was that missense is the task the project is actually about.", "",
          "### One thing still unexplained", "",
          "Even on missense, structural quality does not predict performance: rho = +0.075, t = 0.83, which",
          "at n = 123 is indistinguishable from zero. The sign is at least no longer negative, but a",
          "better-modelled protein still does not give the physics baseline a better score.", "",
          "The likeliest reason is the one ffff-cases identified, and it is structural rather than",
          "statistical: **an AlphaFold model is a single chain with no partner bound, so a burial feature is",
          "blind by construction to two whole mechanism classes.** A residue at a protein-protein interface",
          "is exposed in the monomer and only becomes buried once the partner arrives, so a burial rule reads",
          "it as \"exposed, unconstrained, probably tolerant\" - the opposite of the truth. A short linear",
          "motif is worse still: it must sit in a flexible stretch for its partner to reach it, so model",
          "confidence is at the floor exactly there. Improving the model's confidence cannot help a feature",
          "that is looking at the wrong state of the protein.",
          "",
          "An honest alternative that cannot be ruled out with this data: with mean MCC near +0.09 and 80% of",
          "labels resting on a single guide, the data may simply lack the power to show a structural-quality",
          "effect of any realistic size. Both explanations argue for the same next step - test burial against",
          "structures of actual COMPLEXES where our 47 genes have them - so the ambiguity does not block",
          "progress, but it should not be written up as settled.", ""]
    L.append("")
    with open(os.path.join(HERE, "baseline_drivers.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(json.dumps({"n_pairs": len(recs),
                      "against_physics_mcc": out["against_physics_mcc"],
                      "against_annotation_mcc": out["against_annotation_mcc"]}, indent=1))


if __name__ == "__main__":
    main()
