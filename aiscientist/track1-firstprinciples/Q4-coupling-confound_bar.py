#!/usr/bin/env python
"""Q4 (Track 2, Queen 4): the BAR that coupling degree has to clear, and the two confounds it will
be accused of, measured now so that the accusation can be answered with a number later.

Two published results make this script necessary rather than nice to have.

(1) Talavera, Lovell and Whelan 2015 (Mol Biol Evol 32:2456-68, FULL) measured that for CONTACT
    prediction a single-position statistic - the mean evolutionary rate of the two sites - performs
    "as well as, and even can outperform, the best covariation-based approaches". If that transfers
    to our task, then a pair statistic buys nothing over a single-position conservation statistic,
    and Track 2's Queen 3 and Queen 4 would be ONE witness wearing two coats. This project already
    has a rule for that (DECISIONS.md D-034: two agreeing estimates built the same way are one
    estimate), so the test has to be pre-specified.

(2) DECISIONS.md D-038 measured that every per-gene criterion this project built turned out to be
    downstream of PROTEIN LENGTH, rho +0.844. Coupling degree is a count of partners, and the
    number of candidate partners is L-1, so degree is mechanically length-dependent. Unless degree
    is normalised and the comparison is made WITHIN gene, a degree-versus-lethality correlation is
    a length-versus-lethality correlation with extra steps.

So this script measures, from files that already exist and with no alignment:
  a. the per-gene relationship between protein length and the position-level fatal rate, which is
     the size of confound (2);
  b. the pooled and WITHIN-GENE discriminative power of burial - one minus relative solvent
     accessibility - for the fatal label at position level. Burial is Track 1's input, consumed
     here as a DECLARED INPUT and not recomputed; it is the bar, not a Track 2 quantity;
  c. the same for a crude length-only predictor, which is the floor any per-gene claim must beat.

AUROC is reported, not accuracy, because the fatal rate is 20% and accuracy at 20% prevalence is
dominated by the majority class. AUROC is the probability that a randomly chosen fatal position
scores above a randomly chosen non-fatal one; 0.5 is chance. The WITHIN-GENE figure is a weighted
mean of the per-gene AUROCs, which removes the between-gene (length) component entirely - that
contrast, pooled minus within-gene, is the measurement of how much of a pooled score is gene
identity rather than residue biology.

Inputs:  features/residue_features.csv (rsa, protein_length, lfc_mean, n_guides, is_stop_gain)
         C:\\Temp\\ffff\\curated\\guide_lfc.csv (control percentile only)
Outputs: Q4-coupling-confound_bar.csv, Q4-coupling-confound_bar.json
"""

import csv
import json
import math
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FEATURES = os.path.join(REPO, "features", "residue_features.csv")
SCREEN = r"C:\Temp\ffff\curated\guide_lfc.csv"
CONTROL_PERCENTILE = 5.0


def thresholds():
    ctl = defaultdict(list)
    with open(SCREEN, newline="") as fh:
        for r in csv.DictReader(fh):
            if r.get("category") != "No Mutation":
                continue
            try:
                ctl[(r["editor"], r["cell_line"])].append(float(r["LFC"]))
            except (ValueError, KeyError):
                continue
    out = {}
    for k, v in ctl.items():
        v.sort()
        i = max(0, min(len(v) - 1, int(round(CONTROL_PERCENTILE / 100.0 * len(v))) - 1))
        out[k] = v[i]
    return out


def auroc(scores, labels):
    """Mann-Whitney AUROC with mid-ranks for ties. labels are 0/1."""
    pairs = sorted(zip(scores, labels))
    n1 = sum(labels)
    n0 = len(labels) - n1
    if n1 == 0 or n0 == 0:
        return None
    # mid-ranks
    ranks = [0.0] * len(pairs)
    i = 0
    while i < len(pairs):
        j = i
        while j + 1 < len(pairs) and pairs[j + 1][0] == pairs[i][0]:
            j += 1
        mid = (i + j) / 2.0 + 1.0
        for t in range(i, j + 1):
            ranks[t] = mid
        i = j + 1
    r1 = sum(rk for rk, (_, lab) in zip(ranks, pairs) if lab == 1)
    return (r1 - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def spearman(x, y):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            mid = (i + j) / 2.0 + 1.0
            for t in range(i, j + 1):
                rk[order[t]] = mid
            i = j + 1
        return rk
    rx, ry = rank(x), rank(y)
    n = len(x)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else None


def main():
    thr = thresholds()
    pos = {}
    plen = {}
    with open(FEATURES, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["is_stop_gain"] == "True" or not r["canonical_position"]:
                continue
            g = r["gene"]
            try:
                plen[g] = int(r["protein_length"])
            except ValueError:
                pass
            t = thr.get((r["editor"], r["cell_line"]))
            if t is None:
                continue
            k = (g, int(r["canonical_position"]))
            d = pos.setdefault(k, {"fatal": 0, "rsa": None, "plddt": None, "ng": 0})
            try:
                if float(r["lfc_mean"]) < t:
                    d["fatal"] = 1
            except ValueError:
                pass
            try:
                d["ng"] = max(d["ng"], int(float(r["n_guides"])))
            except ValueError:
                pass
            if d["rsa"] is None and r["rsa"]:
                try:
                    d["rsa"] = float(r["rsa"])
                except ValueError:
                    pass
            if d["plddt"] is None and r["plddt"]:
                try:
                    d["plddt"] = float(r["plddt"])
                except ValueError:
                    pass

    # ---- (a) per-gene fatal rate against protein length ----------------------------------
    by_gene = defaultdict(list)
    for (g, p), d in pos.items():
        by_gene[g].append(d)
    genes = sorted(by_gene)
    lens = [plen[g] for g in genes]
    rates = [sum(d["fatal"] for d in by_gene[g]) / len(by_gene[g]) for g in genes]
    counts = [len(by_gene[g]) for g in genes]
    rho_len_rate = spearman(lens, rates)
    rho_len_count = spearman(lens, counts)

    # ---- (b) burial as the bar, pooled and within gene ------------------------------------
    sc, lb, gn = [], [], []
    for (g, p), d in pos.items():
        if d["rsa"] is None:
            continue
        sc.append(1.0 - d["rsa"])          # burial = 1 - relative solvent accessibility
        lb.append(d["fatal"])
        gn.append(g)
    auc_pooled = auroc(sc, lb)

    per_gene_auc, rows = {}, []
    for g in genes:
        s = [x for x, gg in zip(sc, gn) if gg == g]
        l = [x for x, gg in zip(lb, gn) if gg == g]
        a = auroc(s, l) if s else None
        per_gene_auc[g] = a
        rows.append({
            "gene": g,
            "protein_length": plen[g],
            "n_positions_with_rsa": len(s),
            "n_fatal": sum(l),
            "fatal_rate": round(sum(l) / len(l), 4) if l else "",
            "auroc_burial_within_gene": round(a, 4) if a is not None else "",
        })
    usable = [(g, a) for g, a in per_gene_auc.items() if a is not None]
    w = {g: sum(1 for gg in gn if gg == g) for g, _ in usable}
    tot_w = sum(w.values())
    auc_within = sum(a * w[g] for g, a in usable) / tot_w if tot_w else None

    # ---- (c) length-only predictor at position level --------------------------------------
    auc_length = auroc([float(plen[g]) for g, _ in pos.keys()],
                       [d["fatal"] for d in pos.values()])

    # ---- (d) plDDT, because a predicted structure's confidence tracks disorder ------------
    sc2 = [(d["plddt"], d["fatal"]) for d in pos.values() if d["plddt"] is not None]
    auc_plddt = auroc([a for a, _ in sc2], [b for _, b in sc2]) if sc2 else None

    with open(os.path.join(HERE, "Q4-coupling-confound_bar.csv"), "w", newline="") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wtr.writeheader()
        wtr.writerows(rows)

    out = {
        "generated": "2026-12-02",
        "unit_of_analysis": "gene x canonical position, missense only, label = any fatal change at "
                           "that position (lfc_mean below the 5th percentile of non-targeting "
                           "controls for that editor and cell line)",
        "n_positions": len(pos),
        "n_positions_fatal": sum(d["fatal"] for d in pos.values()),
        "confound_protein_length": {
            "spearman_protein_length_vs_per_gene_position_fatal_rate": round(rho_len_rate, 4),
            "spearman_protein_length_vs_positions_measured_per_gene": round(rho_len_count, 4),
            "n_genes": len(genes),
            "reading": "A positive rho here means a statistic that merely grows with protein "
                       "length will appear to predict lethality. Coupling degree grows with L "
                       "mechanically, because a position has L-1 candidate partners.",
        },
        "the_bar_coupling_degree_must_clear": {
            "auroc_burial_pooled": round(auc_pooled, 4),
            "auroc_burial_within_gene_weighted": round(auc_within, 4),
            "pooled_minus_within_gene": round(auc_pooled - auc_within, 4),
            "auroc_protein_length_alone_pooled": round(auc_length, 4),
            "auroc_plddt_pooled": round(auc_plddt, 4) if auc_plddt else "",
            "n_positions_with_rsa": len(sc),
            "reading": "Burial is Track 1's input, consumed here as a DECLARED INPUT and not "
                       "recomputed. The pooled-minus-within-gene gap is the part of a pooled "
                       "score that is gene identity rather than residue biology.",
        },
        "what_this_does_not_cover": [
            "No coupling statistic has been computed. This file measures the bar and the "
            "confound, not the candidate.",
            "Burial here is relative solvent accessibility on a PREDICTED AlphaFold model. It is "
            "a computed label, not an observed one.",
            "The label is one-sided (D-045): a position with no fatal change may be tolerated or "
            "may never have been edited, at an editing-failure rate of roughly a third. Every "
            "AUROC in this file is therefore an AUROC against a contaminated negative class, and "
            "is biased towards 0.5 by an unknown amount.",
            "AUROC is computed on positions, but the same change recurs in up to six cell lines; "
            "the position-level aggregation hides that replication rather than modelling it.",
        ],
    }
    json.dump(out, open(os.path.join(HERE, "Q4-coupling-confound_bar.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
