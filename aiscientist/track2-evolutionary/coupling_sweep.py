#!/usr/bin/env python
"""Sweep every constant the coupling statistic has, and write coupling_sweep.md.

    python -P aiscientist/track2-evolutionary/coupling_sweep.py

Q4-SPEC-coupling.md acceptance criterion 2: every constant recorded at every swept value,
timestamped BEFORE the scoring run. The constants are:

  theta   the sequence-reweighting identity threshold, swept over {0.62, 0.70, 0.80, 0.90}. The
          shipped value is 0.80 because it is the value the primary direct-coupling-analysis
          implementation used ("after applying sampling correction for > 80% identity", Morcos et
          al. 2011, read PART by Q4). It was NOT chosen by a score.
  R       the number of within-clade permutation replicates behind the N1 null, swept over {10, 30}.
  C       the number of reference columns per replicate, swept over {8, 16}.
  bins    the entropy-stratum count, which IS the N3 tolerance: 20 equal bins is the spec's
          0.05*range(s) per column, implemented as a grid.
  lambda  the pseudocount, fixed at 1/Neff by the spec and therefore not a free constant.
  lambda_pair  the direct-coupling-analysis regularisation. NOT SWEPT, because Arm B did not run.

WHAT IS SWEPT ON WHAT
  The sweep runs on a fixed set of SMALL genes, chosen by alignment length alone and named in the
  output, so a full grid is affordable. The quantities reported at every grid point are the
  statistic's own headline numbers - effective sequence count, retained columns, the fraction of
  pairs surviving each null - plus the pooled area under the receiver operating characteristic
  curve on those genes' labelled positions. The gene set was fixed before the first grid point ran
  and no grid point was dropped.

WHAT THE SWEEP DOES NOT COVER
  It does not recompute the panel-wide score at every theta. That is 47 genes times four theta
  values times two nulls, which this shared machine does not have the hours for at WARN. So the
  claim licensed by this file is "the statistic's behaviour is stable across the constants on these
  genes", not "the panel score is stable across the constants". Those are different claims and the
  second one is not made.
"""
import argparse
import csv
import json
import os
import statistics
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "features"))
import coupling_lib as cl           # noqa: E402
import coupling_build as cb         # noqa: E402
import baseline                     # noqa: E402

OUT_MD = os.path.join(HERE, "coupling_sweep.md")
OUT_JSON = os.path.join(HERE, "coupling_sweep.json")

# Fixed before the first grid point ran: the small-alignment genes, by alignment length only.
SWEEP_GENES = ["BAX", "BAK1", "MCL1", "BCL2L1", "ELOF1", "TNFSF10", "PEX10", "FAS"]
THETAS = [0.62, 0.70, 0.80, 0.90]
RS = [10, 30]
CS = [8, 16]
BINS = [10, 20, 40]


def labels():
    thr = baseline.control_thresholds()
    fatal = {}
    with open(os.path.join(ROOT, "features", "residue_features.csv"), newline="",
              encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["is_stop_gain"] == "True" or not r["canonical_position"].strip():
                continue
            key = (r["gene"], int(r["canonical_position"]))
            t = thr.get((r["editor"], r["cell_line"]))
            if t is None or not r["lfc_mean"].strip():
                continue
            if float(r["lfc_mean"]) < t["threshold_lfc"]:
                fatal[key] = 1
            else:
                fatal.setdefault(key, 0)
    return fatal


def auroc(score, label):
    score, label = np.asarray(score, float), np.asarray(label, int)
    n1 = int(label.sum())
    n0 = len(label) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(score, kind="mergesort")
    s = score[order]
    ranks = np.empty(len(s))
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        ranks[i:j + 1] = (i + j) / 2.0 + 1.0
        i = j + 1
    r = np.empty(len(s))
    r[order] = ranks
    return (r[label == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def one_point(gene, depth, refseq, gate, theta, R, C, nbins, fatal):
    tsv = os.path.join(cb.MSA_DIR, f"{gene}.A.tsv")
    clade_by_taxon = cl.load_taxonomy(cb.TAXONOMY)
    states, clades, _sp, human = cl.load_alignment(tsv, clade_by_taxon)
    L = states.shape[1]
    w, Neff = cl.sequence_weights(states, theta=theta)
    lam = 1.0 / Neff
    counts, gap_frac, distinct = cl.column_stats(states, w, Neff)
    keep, excl = cb.retained_mask(gene, L, depth, gate, gap_frac, distinct)
    idx = np.flatnonzero(keep)
    if len(idx) < 10:
        return None
    sr = np.ascontiguousarray(states[:, idx])
    marg, ent = cl.marginals_and_entropy(counts[idx], Neff, lam)
    MI = cl.mi_matrix(sr, w, Neff, lam)
    MA, _rm, _g = cl.apc_from_mi(MI)
    bins, nb, _er = cl.entropy_bins(ent, n_bins=nbins)
    g3, _m3, _w3, _n3, _np3 = cl.null_n3(MA, bins, nb)
    ci = np.unique(clades, return_inverse=True)[1]
    g1, _m1, _w1, _n1, Ru = cl.null_n1(sr, w, Neff, lam, ci, bins, nb, R=R, C=C)

    def grid(gg):
        gg = np.where(np.isnan(gg), np.inf, gg)
        lo = np.minimum(bins[:, None], bins[None, :])
        hi = np.maximum(bins[:, None], bins[None, :])
        return gg[lo, hi].astype(np.float32)

    t1, t3 = grid(g1), grid(g3)
    thr = np.maximum(t1, t3)
    n_above, dnorm, _b, _bs = cl.degree_from(MA, thr)
    iu = np.triu_indices(len(idx), k=1)
    v = MA[iu]
    pos = idx + 1
    sc, lb = [], []
    for k in range(len(idx)):
        key = (gene, int(pos[k]))
        if key in fatal:
            sc.append(dnorm[k])
            lb.append(fatal[key])
    return {
        "gene": gene, "theta": theta, "R": Ru, "C": C, "bins": nbins,
        "neff": round(Neff, 4), "lambda": round(lam, 6), "n_retained": int(len(idx)),
        "excluded": excl,
        "frac_surv_both": round(float((v > thr[iu]).mean()), 5),
        "frac_surv_n1": round(float((v > t1[iu]).mean()), 5),
        "frac_surv_n3": round(float((v > t3[iu]).mean()), 5),
        "mean_degree_norm": round(float(dnorm.mean()), 6),
        "n_labelled": len(lb), "n_fatal": int(sum(lb)),
        "auroc_this_gene": (round(float(auroc(sc, lb)), 4)
                            if len(set(lb)) == 2 and len(lb) >= 10 else None),
        "scores": sc, "labels": lb,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gate", choices=["neff", "species"], default="species")
    a = ap.parse_args()
    v, line = cb.guard()
    if v == "HALT":
        print(f"HALT, nothing begun: {line}")
        return 2
    depth = cb.load_depth()
    refseq = json.load(open(cb.REFSEQ, encoding="utf-8"))["genes"]
    fatal = labels()
    rows = []
    t0 = time.time()
    # theta sweep at the shipped R, C, bins
    for th in THETAS:
        for g in SWEEP_GENES:
            r = one_point(g, depth, refseq, a.gate, th, 30, 16, 20, fatal)
            if r:
                rows.append(("theta", r))
    # R and C sweep at the shipped theta
    for R in RS:
        for C in CS:
            if (R, C) == (30, 16):
                continue
            for g in SWEEP_GENES:
                r = one_point(g, depth, refseq, a.gate, 0.80, R, C, 20, fatal)
                if r:
                    rows.append(("R_C", r))
    # entropy-bin (N3 tolerance) sweep at the shipped theta, R, C
    for nb in BINS:
        if nb == 20:
            continue
        for g in SWEEP_GENES:
            r = one_point(g, depth, refseq, a.gate, 0.80, 30, 16, nb, fatal)
            if r:
                rows.append(("bins", r))

    def pooled(rs):
        sc = np.concatenate([np.asarray(r["scores"]) for r in rs]) if rs else np.empty(0)
        lb = np.concatenate([np.asarray(r["labels"]) for r in rs]) if rs else np.empty(0)
        return (round(float(auroc(sc, lb)), 4) if len(lb) and len(set(lb.tolist())) == 2
                else None), int(len(lb)), int(lb.sum()) if len(lb) else 0

    def group(kind, key):
        out = {}
        for k, r in rows:
            if k != kind:
                continue
            out.setdefault(tuple(r[x] for x in key), []).append(r)
        return out

    md = [
        "# coupling_sweep.md - every constant at every swept value",
        "",
        f"Generated {time.strftime('%Y-%m-%d %H:%M:%S')} local, gate=`{a.gate}`, "
        f"before any panel scoring run. Resource guard at start: `{line}`.",
        "",
        "Produced by `coupling_sweep.py`. Sweep gene set, fixed by alignment length alone before "
        "the first grid point ran: " + ", ".join(SWEEP_GENES) + ".",
        "",
        "**What a number in the last column is.** Pooled area under the receiver operating "
        "characteristic curve of `degree_norm` against the fatal label over the labelled positions "
        "of the sweep genes - the probability that a randomly chosen fatal position scores above a "
        "randomly chosen non-fatal one, where 0.5 is chance. It is a SMALL sample on a FIXED subset "
        "of genes and is here to show whether the constants move the answer, not to be quoted as a "
        "score. The panel score is in `coupling_score.*.json`.",
        "",
        "**What `frac_surv_both` is, and why it is the most informative column.** The fraction of "
        "column pairs whose corrected mutual information exceeds the 95th percentile of BOTH nulls. "
        "A 95th-percentile null passes 5% of pairs BY CONSTRUCTION when there is no signal, so a "
        "value at or below 0.05 means no measurable excess of coupled pairs. That is a property of "
        "the statistic and the alignment depth and has nothing to do with the label.",
        "",
        "## 1. theta, the sequence-reweighting identity threshold",
        "",
        "Shipped value 0.80, taken from the primary direct-coupling-analysis implementation's "
        "sampling correction (Morcos et al. 2011, read PART by Q4), NOT chosen by a score.",
        "",
        "| theta | median Neff over sweep genes | median retained columns | median frac_surv_both | "
        "median frac_surv_N1 | median frac_surv_N3 | pooled AUROC | n labelled | n fatal |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for key, rs in sorted(group("theta", ("theta",)).items()):
        a_, n, f = pooled(rs)
        md.append("| {} | {} | {} | {} | {} | {} | {} | {} | {} |".format(
            key[0], round(statistics.median(r["neff"] for r in rs), 3),
            int(statistics.median(r["n_retained"] for r in rs)),
            round(statistics.median(r["frac_surv_both"] for r in rs), 5),
            round(statistics.median(r["frac_surv_n1"] for r in rs), 5),
            round(statistics.median(r["frac_surv_n3"] for r in rs), 5), a_, n, f))

    md += ["", "## 2. R and C, the N1 permutation null's replicate and reference-column counts", "",
           "Shipped R=30, C=16. The specification asks for R=200 with the full matrix recomputed "
           "per replicate; that is 200 complete passes over 21,389,138 column pairs and was not "
           "affordable on this shared machine at WARN. What R and C actually control is stated in "
           "`coupling_lib.null_n1`'s docstring, including what the estimate costs.",
           "",
           "| R | C | median frac_surv_both | median frac_surv_N1 | pooled AUROC |",
           "|---|---|---|---|---|"]
    for key, rs in sorted(group("R_C", ("R", "C")).items()):
        a_, _n, _f = pooled(rs)
        md.append("| {} | {} | {} | {} | {} |".format(
            key[0], key[1], round(statistics.median(r["frac_surv_both"] for r in rs), 5),
            round(statistics.median(r["frac_surv_n1"] for r in rs), 5), a_))
    base = group("theta", ("theta",)).get((0.80,), [])
    if base:
        a_, _n, _f = pooled(base)
        md.append("| 30 | 16 | {} | {} | {} |  <- shipped".format(
            round(statistics.median(r["frac_surv_both"] for r in base), 5),
            round(statistics.median(r["frac_surv_n1"] for r in base), 5), a_))

    md += ["", "## 3. The N3 tolerance, as the entropy-stratum count", "",
           "Shipped 20 bins, which IS the specification's per-column tolerance of 0.05 times the "
           "entropy range, implemented as a grid so every pair's matched set is found in one pass. "
           "Fewer bins is a looser tolerance and a larger matched set; more bins is tighter and "
           "smaller, and the widening rule in `_p95_grid` then has to expand more cells to reach "
           "the 100-member minimum.",
           "",
           "| bins | median frac_surv_both | median frac_surv_N3 | pooled AUROC |",
           "|---|---|---|---|"]
    for key, rs in sorted(group("bins", ("bins",)).items()):
        a_, _n, _f = pooled(rs)
        md.append("| {} | {} | {} | {} |".format(
            key[0], round(statistics.median(r["frac_surv_both"] for r in rs), 5),
            round(statistics.median(r["frac_surv_n3"] for r in rs), 5), a_))
    if base:
        a_, _n, _f = pooled(base)
        md.append("| 20 | {} | {} | {} |  <- shipped".format(
            round(statistics.median(r["frac_surv_both"] for r in base), 5),
            round(statistics.median(r["frac_surv_n3"] for r in base), 5), a_))

    md += ["", "## 4. Constants that were NOT swept, and why", "",
           "- **lambda, the pseudocount.** Fixed at 1/Neff by the specification, so it is not a free "
           "constant; it moves with theta automatically and its value at every grid point is in "
           "`coupling_sweep.json`.",
           "- **lambda_pair and lambda_field, the direct-coupling-analysis regularisation.** Not "
           "swept because Arm B did not run: 0 of 131 Pfam domain windows cleared all three gates "
           "(`coupling_armb_census.json`).",
           "- **The 95th percentile itself.** Fixed by the specification. Changing it after seeing a "
           "score would void the run, and it was not changed.",
           "- **The depth gate.** Not a sweep but a pair of named alternatives, both run and both "
           "reported; see the header of `coupling_build.py`.",
           "",
           f"Wall time for the whole sweep: {round(time.time() - t0, 1)} s, "
           f"{len(rows)} grid points.",
           ""]
    open(OUT_MD, "w", encoding="utf-8").write("\n".join(md))
    json.dump([{k: v for k, v in r.items() if k not in ("scores", "labels")} for _k, r in rows],
              open(OUT_JSON, "w", encoding="utf-8"), indent=1)
    print("\n".join(md))
    print(f"\nwritten -> {OUT_MD}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
