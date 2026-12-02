#!/usr/bin/env python
"""Q4 (Track 2, Queen 4): the REALISED sample size, which is the number that decides whether the
coupling deliverable can be anything but a documented negative.

Q4-coupling-power.py counted the positions that carry a lethality label. Q4-coupling-fetch_pfam.py counted the
positions that sit inside a Pfam domain window. Neither alone is the sample size. A position
contributes to a coupling-degree-versus-lethality test only if it has BOTH:
  (a) a usable label from the screen - a measured missense row with a control threshold, and
  (b) a coupling degree, which requires it to sit in a window where the statistic can be computed.

This script intersects the two and reports the intersection per gene, then applies the same
clustered power calculation to the intersection rather than to the optimistic pooled count. It also
splits the intersection by family depth, because a window whose family is shallow yields a degree
value that is mostly regularisation, and counting it inflates n without adding information.

DEPTH BANDS, and why these cut points. The feasibility ratio for a pseudolikelihood direct coupling
analysis is the effective sequence count divided by the number of columns fitted, Neff/L. We do not
have Neff here - that is Q2's measurement on the realised alignment - so the bands use the RAW
UniProt match count over L, which is an UPPER bound on Neff/L, typically by a factor of 3 to 10
once near-duplicate sequences are down-weighted. The bands are therefore labelled as upper bounds
and a window that fails even the upper-bound test certainly fails the real one. That asymmetry is
the only direction in which an upper bound is safe to use.

Inputs:  features/residue_features.csv, Q4-coupling-pfam_domains.csv, C:\\Temp\\ffff\\curated\\guide_lfc.csv
Outputs: Q4-coupling-realised_n.csv (per gene), Q4-coupling-realised_n.json (pooled + power), printed summary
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
DOMAINS = os.path.join(HERE, "Q4-coupling-pfam_domains.csv")
CONTROL_PERCENTILE = 5.0
ZSUM = 1.959964 + 0.841621

# upper-bound bands on raw_seqs / L
BANDS = [("upper_bound_ratio_ge_100", 100.0), ("upper_bound_ratio_ge_10", 10.0),
         ("upper_bound_ratio_ge_1", 1.0), ("upper_bound_ratio_lt_1", 0.0)]


def norm_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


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


def main():
    thr = thresholds()

    # labelled missense positions
    pos = {}
    plen = {}
    with open(FEATURES, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["is_stop_gain"] == "True" or not r["canonical_position"]:
                continue
            try:
                plen[r["gene"]] = int(r["protein_length"])
            except ValueError:
                pass
            t = thr.get((r["editor"], r["cell_line"]))
            if t is None:
                continue
            k = (r["gene"], int(r["canonical_position"]))
            try:
                lfc = float(r["lfc_mean"])
            except ValueError:
                lfc = None
            d = pos.setdefault(k, {"fatal": False, "ng": 0})
            try:
                d["ng"] = max(d["ng"], int(float(r["n_guides"])))
            except ValueError:
                pass
            if lfc is not None and lfc < t:
                d["fatal"] = True

    # domain windows, best (deepest) window per position
    best = {}                   # (gene, pos) -> (ratio, pfam_accession, L)
    dom_by_gene = defaultdict(list)
    with open(DOMAINS, newline="") as fh:
        for r in csv.DictReader(fh):
            g = r["gene"]
            s, e = int(r["canonical_start"]), int(r["canonical_end"])
            L = int(r["window_length_L"])
            try:
                ratio = float(r["raw_seqs_over_L_upper_bound"])
            except ValueError:
                ratio = 0.0
            dom_by_gene[g].append((s, e, ratio, r["pfam_accession"], L,
                                   r["coords_need_remap"] == "True"))
            for p in range(s, e + 1):
                cur = best.get((g, p))
                if cur is None or ratio > cur[0]:
                    best[(g, p)] = (ratio, r["pfam_accession"], L)

    genes = sorted(plen)
    rows = []
    band_counts = {b: {"n": 0, "fatal": 0} for b, _ in BANDS}
    tot = {"labelled": 0, "in_domain": 0, "fatal": 0, "in_domain_fatal": 0,
           "remap": 0, "remap_in_domain": 0}

    for g in genes:
        lab = [(p, d) for (gg, p), d in pos.items() if gg == g]
        n_lab = len(lab)
        n_fat = sum(1 for _, d in lab if d["fatal"])
        ind = [(p, d) for p, d in lab if (g, p) in best]
        n_ind = len(ind)
        n_ind_fat = sum(1 for _, d in ind if d["fatal"])
        remap = any(x[5] for x in dom_by_gene[g])
        tot["labelled"] += n_lab
        tot["fatal"] += n_fat
        tot["in_domain"] += n_ind
        tot["in_domain_fatal"] += n_ind_fat
        if remap:
            tot["remap"] += n_lab
            tot["remap_in_domain"] += n_ind
        for p, d in ind:
            ratio = best[(g, p)][0]
            for name, cut in BANDS:
                if ratio >= cut:
                    band_counts[name]["n"] += 1
                    band_counts[name]["fatal"] += 1 if d["fatal"] else 0
                    break
        rows.append({
            "gene": g,
            "protein_length": plen[g],
            "n_pfam_windows": len(dom_by_gene[g]),
            "coords_need_remap": remap,
            "n_labelled_missense_positions": n_lab,
            "n_labelled_fatal": n_fat,
            "n_labelled_in_pfam_window": n_ind,
            "n_labelled_in_pfam_window_fatal": n_ind_fat,
            "frac_labelled_in_pfam_window": round(n_ind / n_lab, 4) if n_lab else "",
            "deepest_window_upper_bound_ratio": (round(max((x[2] for x in dom_by_gene[g]),
                                                           default=0.0), 1)),
        })

    with open(os.path.join(HERE, "Q4-coupling-realised_n.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # clustered power on the realised intersection
    ns = [r["n_labelled_in_pfam_window"] for r in rows if r["n_labelled_in_pfam_window"] > 0]
    ps = [r["n_labelled_in_pfam_window_fatal"] / r["n_labelled_in_pfam_window"]
          for r in rows if r["n_labelled_in_pfam_window"] > 0]
    k, N = len(ns), sum(ns)
    pbar = tot["in_domain_fatal"] / N
    ssb = sum(n * (p - pbar) ** 2 for n, p in zip(ns, ps))
    ssw = sum(n * p * (1 - p) for n, p in zip(ns, ps))
    msb = ssb / (k - 1)
    msw = ssw / (N - k)
    n0 = (N - sum(n * n for n in ns) / N) / (k - 1)
    icc = max(0.0, (msb - msw) / (msb + (n0 - 1) * msw))
    mbar = N / k
    deff = 1.0 + (mbar - 1.0) * icc
    neff = N / deff

    def mdes(n1, n2):
        return ZSUM * math.sqrt(1.0 / n1 + 1.0 / n2) if min(n1, n2) >= 2 else None

    out = {
        "generated": "2026-12-02",
        "labelled_missense_positions": tot["labelled"],
        "labelled_fatal": tot["fatal"],
        "labelled_positions_inside_a_pfam_window": tot["in_domain"],
        "labelled_positions_inside_a_pfam_window_fatal": tot["in_domain_fatal"],
        "frac_labelled_positions_inside_a_pfam_window": round(tot["in_domain"] / tot["labelled"], 4),
        "labelled_positions_in_a_gene_needing_coordinate_remap": tot["remap"],
        "of_those_inside_a_pfam_window": tot["remap_in_domain"],
        "depth_bands_upper_bound_raw_seqs_over_L": {
            b: {"n_positions": v["n"], "n_fatal": v["fatal"],
                "fatal_rate": round(v["fatal"] / v["n"], 4) if v["n"] else None}
            for b, v in band_counts.items()},
        "clustered_power_on_the_realised_intersection": {
            "n_genes_contributing": k,
            "n_positions": N,
            "icc_fatal_by_gene": round(icc, 4),
            "mean_positions_per_gene": round(mbar, 2),
            "design_effect": round(deff, 3),
            "effective_n_positions": round(neff, 1),
            "min_detectable_cohens_d_naive": round(mdes(tot["in_domain_fatal"],
                                                        N - tot["in_domain_fatal"]), 4),
            "min_detectable_auroc_naive": round(norm_cdf(mdes(tot["in_domain_fatal"],
                                                              N - tot["in_domain_fatal"])
                                                         / math.sqrt(2)), 4),
            "min_detectable_cohens_d_clustered": round(
                mdes(max(2, int(round(tot["in_domain_fatal"] / deff))),
                     max(2, int(round((N - tot["in_domain_fatal"]) / deff)))), 4),
            "min_detectable_auroc_clustered": round(norm_cdf(
                mdes(max(2, int(round(tot["in_domain_fatal"] / deff))),
                     max(2, int(round((N - tot["in_domain_fatal"]) / deff)))) / math.sqrt(2)), 4),
            "min_detectable_spearman_rho_clustered": round(math.tanh(ZSUM / math.sqrt(neff - 3)), 4),
        },
        "what_this_does_not_cover": [
            "The depth bands use the RAW UniProt match count over the window length. That is an "
            "upper bound on Neff/L, not Neff/L. A window that fails the band certainly fails the "
            "real ratio; a window that passes may still fail it.",
            "A mutual-information statistic does not need the Neff/L ratio a pseudolikelihood fit "
            "needs, so the in-window restriction applies to the DCA column, not to mutual "
            "information, which can be computed on an orthologue alignment over the whole protein.",
            "The intersection assumes a Pfam window is the only place a coupling degree can be "
            "computed. A whole-protein orthologue alignment (Q2's Alignment A) gives a degree at "
            "every aligned position, so the mutual-information arm has a LARGER n than this file "
            "reports; this file bounds the DCA arm.",
            "No coupling has been computed. Nothing here says whether the signal exists.",
        ],
    }
    json.dump(out, open(os.path.join(HERE, "Q4-coupling-realised_n.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
