#!/usr/bin/env python
"""Q4 (Track 2, Queen 4 - coevolution): the POWER and FEASIBILITY calculation, computed before
any coupling statistic is computed, so that a null result arrives with its denominator attached.

What this script answers, with the measure stated for every number:

1. FEASIBILITY. For each of the 47 panel genes, how many ordered column pairs a mutual-information
   (MI) calculation must visit, and how many of those pairs have BOTH positions actually measured
   by the screen. "Mutual information" here is the standard information-theoretic quantity: how
   much knowing the amino acid in column i tells you about the amino acid in column j, measured in
   bits. Computing it for every pair is an O(L^2) problem in the protein length L, and the 20x20
   joint count table per pair is what sets the memory.

2. POWER. Coupling degree is a PER-POSITION quantity (how many partners a position has above the
   null), so the unit of analysis is a position, not a screen row. This script counts the positions
   that carry a usable label at all, then states the smallest effect such a sample could detect.

3. CLUSTERING. Positions inside one gene are not independent observations: the fatal rate is a
   property of the gene (and, per DECISIONS.md D-038, largely of its protein length). So the script
   measures the intraclass correlation (ICC) of the fatal label by gene and converts the raw
   position count into an EFFECTIVE position count. A power calculation that ignores this overstates
   the sample by roughly the design effect, which is the single most common way a negative result
   gets reported as "no signal" when it was never powered to see one.

Label definition, taken unchanged from features/baseline.py so that this power calculation and the
project's scoring use the same cut: a (gene, position, ref->alt, editor, cell line) row is FATAL if
its mean log fold change is below the 5th percentile of the non-targeting control guides for that
same editor and cell line. Stop-gains are excluded throughout (D-023, D-304: a pooled score that
includes them is largely a stop-gain detector).

Inputs (read-only):
  features/residue_features.csv           one row per gene x position x ref->alt x editor x cell line
  C:\\Temp\\ffff\\curated\\guide_lfc.csv  the guide-level screen, for the control percentile only

Outputs (written beside this script):
  Q4-coupling_feasibility.csv
  Q4-coupling_power.csv
  Q4-coupling-power.json

No network, no alignment, no model. Pure standard library, streams the CSV, so it is safe to run
under a HALT reading of the resource guard.
"""

import csv
import json
import math
import os
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FEATURES = os.path.join(REPO, "features", "residue_features.csv")
SCREEN = r"C:\Temp\ffff\curated\guide_lfc.csv"
CONTROL_PERCENTILE = 5.0

# Two-sided alpha 0.05, 80% power. z(0.975) = 1.95996, z(0.80) = 0.84162.
Z_ALPHA_2 = 1.959964
Z_BETA = 0.841621
ZSUM = Z_ALPHA_2 + Z_BETA          # 2.8016


def norm_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def control_thresholds(path=SCREEN):
    """5th percentile of non-targeting ('No Mutation') control guides, per (editor, cell line).

    Identical rule to features/baseline.py control_thresholds(); re-implemented here only so this
    script has no import dependency on that module's path assumptions.
    """
    ctl = defaultdict(list)
    with open(path, newline="") as fh:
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
        idx = max(0, min(len(v) - 1, int(round(CONTROL_PERCENTILE / 100.0 * len(v))) - 1))
        out[k] = {"threshold_lfc": v[idx], "n_control_guides": len(v)}
    return out


def fnum(row, key):
    try:
        return float(row[key])
    except (ValueError, KeyError, TypeError):
        return None


def main():
    thr = control_thresholds()

    # ---- pass over the feature table ------------------------------------------------------
    gene_len = {}
    # (gene, canonical_position) -> dict of counters
    pos = defaultdict(lambda: {"n_rows": 0, "n_fatal_rows": 0, "n_guides_max": 0,
                               "any_fatal": False, "rsa": None, "usable": False})
    gene_rows = defaultdict(int)
    gene_missense_rows = defaultdict(int)
    n_rows_total = 0
    n_missense = 0
    n_no_threshold = 0

    with open(FEATURES, newline="") as fh:
        for r in csv.DictReader(fh):
            n_rows_total += 1
            g = r["gene"]
            gene_rows[g] += 1
            try:
                gene_len[g] = int(r["protein_length"])
            except (ValueError, KeyError):
                pass
            if r["is_stop_gain"] == "True":
                continue
            n_missense += 1
            gene_missense_rows[g] += 1
            cp = r["canonical_position"]
            if not cp:
                continue
            key = (g, int(cp))
            t = thr.get((r["editor"], r["cell_line"]))
            if t is None:
                n_no_threshold += 1
                continue
            lfc = fnum(r, "lfc_mean")
            d = pos[key]
            d["n_rows"] += 1
            ng = fnum(r, "n_guides") or 0
            d["n_guides_max"] = max(d["n_guides_max"], int(ng))
            if r.get("annotation_usable") == "True":
                d["usable"] = True
            if d["rsa"] is None:
                d["rsa"] = fnum(r, "rsa")
            if lfc is not None and lfc < t["threshold_lfc"]:
                d["n_fatal_rows"] += 1
                d["any_fatal"] = True

    # ---- per-position label, per gene -----------------------------------------------------
    per_gene = defaultdict(lambda: {"n_pos_measured": 0, "n_pos_fatal": 0, "n_pos_nonfatal": 0,
                                    "n_pos_multiguide": 0, "n_pos_multiguide_fatal": 0})
    for (g, p), d in pos.items():
        pg = per_gene[g]
        pg["n_pos_measured"] += 1
        if d["any_fatal"]:
            pg["n_pos_fatal"] += 1
        else:
            pg["n_pos_nonfatal"] += 1
        if d["n_guides_max"] >= 2:
            pg["n_pos_multiguide"] += 1
            if d["any_fatal"]:
                pg["n_pos_multiguide_fatal"] += 1

    genes = sorted(per_gene)

    # ---- feasibility: pair counts ---------------------------------------------------------
    feas_rows = []
    tot_pairs_full = 0
    tot_pairs_measured = 0
    for g in genes:
        L = gene_len.get(g, 0)
        m = per_gene[g]["n_pos_measured"]
        pairs_full = L * (L - 1) // 2
        pairs_meas = m * (m - 1) // 2
        tot_pairs_full += pairs_full
        tot_pairs_measured += pairs_meas
        # 20x20 float64 joint table per pair, if every pair's table were held at once:
        mem_gb_all_pairs = pairs_full * 400 * 8 / 1e9
        feas_rows.append({
            "gene": g,
            "protein_length": L,
            "n_positions_measured_missense": m,
            "frac_protein_measured": round(m / L, 4) if L else "",
            "n_column_pairs_full_length": pairs_full,
            "n_column_pairs_both_measured": pairs_meas,
            "joint_table_GB_if_all_pairs_held": round(mem_gb_all_pairs, 3),
        })

    # ---- power ----------------------------------------------------------------------------
    n_pos = len(pos)
    n_fatal = sum(1 for d in pos.values() if d["any_fatal"])
    n_nonfatal = n_pos - n_fatal
    fatal_rate = n_fatal / n_pos if n_pos else 0.0

    # Intraclass correlation of the fatal label by gene, one-way random-effects ANOVA estimator.
    # p_g is the gene's fatal rate, n_g its measured positions.
    ns = [per_gene[g]["n_pos_measured"] for g in genes]
    ps = [per_gene[g]["n_pos_fatal"] / per_gene[g]["n_pos_measured"] for g in genes]
    k = len(genes)
    N = sum(ns)
    pbar = n_fatal / N
    # between-group and within-group sums of squares for a 0/1 outcome
    ssb = sum(n * (p - pbar) ** 2 for n, p in zip(ns, ps))
    ssw = sum(n * p * (1 - p) for n, p in zip(ns, ps))
    msb = ssb / (k - 1) if k > 1 else 0.0
    msw = ssw / (N - k) if N > k else 0.0
    n0 = (N - sum(n * n for n in ns) / N) / (k - 1) if k > 1 else 1.0
    icc = (msb - msw) / (msb + (n0 - 1) * msw) if (msb + (n0 - 1) * msw) > 0 else 0.0
    icc = max(0.0, icc)
    mbar = N / k
    design_effect = 1.0 + (mbar - 1.0) * icc
    n_eff_positions = N / design_effect

    def mdes(n1, n2):
        """Minimum detectable standardised mean difference (Cohen's d), 80% power, alpha .05 2-sided."""
        if n1 < 2 or n2 < 2:
            return None
        return ZSUM * math.sqrt(1.0 / n1 + 1.0 / n2)

    def d_to_auc(d):
        return None if d is None else norm_cdf(d / math.sqrt(2.0))

    def d_to_rpb(d, n1, n2):
        """Point-biserial correlation equivalent of d, for the given group sizes."""
        if d is None:
            return None
        n = n1 + n2
        p, q = n1 / n, n2 / n
        return d * math.sqrt(p * q) / math.sqrt(d * d * p * q + 1.0)

    def mdes_rho(n):
        """Minimum detectable Spearman/Pearson correlation, Fisher z, 80% power, alpha .05."""
        if n < 5:
            return None
        return math.tanh(ZSUM / math.sqrt(n - 3.0))

    power_rows = []

    def add_power(label, n1, n2, n_total, note):
        d = mdes(n1, n2)
        power_rows.append({
            "stratum": label,
            "n_positions_total": n_total,
            "n_positions_fatal": n1,
            "n_positions_nonfatal": n2,
            "fatal_rate": round(n1 / n_total, 4) if n_total else "",
            "min_detectable_cohens_d": round(d, 4) if d else "",
            "min_detectable_auroc": round(d_to_auc(d), 4) if d else "",
            "min_detectable_point_biserial_r": round(d_to_rpb(d, n1, n2), 4) if d else "",
            "min_detectable_spearman_rho": round(mdes_rho(n_total), 4) if n_total else "",
            "note": note,
        })

    add_power("all measured missense positions, pooled, treated as independent",
              n_fatal, n_nonfatal, n_pos,
              "OPTIMISTIC: ignores that positions cluster by gene")
    add_power("all measured missense positions, effective n after gene clustering",
              int(round(n_fatal / design_effect)), int(round(n_nonfatal / design_effect)),
              int(round(n_eff_positions)),
              f"ICC(fatal|gene)={icc:.4f}, mean positions per gene={mbar:.1f}, "
              f"design effect={design_effect:.2f}")
    mg = sum(per_gene[g]["n_pos_multiguide"] for g in genes)
    mgf = sum(per_gene[g]["n_pos_multiguide_fatal"] for g in genes)
    add_power("positions with >=2 guides on at least one change (cleaner labels)",
              mgf, mg - mgf, mg, "guide-count restriction; D-051 notes this introduces its own dependency")
    add_power("per-gene unit of analysis (47 genes, degree averaged per gene)",
              0, 0, k, "between-gene test only; see min_detectable_spearman_rho column")

    # Per-gene power, because a per-gene claim is the one most likely to be made and least powered
    gene_power = []
    for g in genes:
        pg = per_gene[g]
        d = mdes(pg["n_pos_fatal"], pg["n_pos_nonfatal"])
        gene_power.append({
            "gene": g,
            "protein_length": gene_len.get(g, ""),
            "n_positions_measured": pg["n_pos_measured"],
            "n_positions_fatal": pg["n_pos_fatal"],
            "n_positions_nonfatal": pg["n_pos_nonfatal"],
            "min_detectable_cohens_d": round(d, 3) if d else "",
            "min_detectable_auroc": round(d_to_auc(d), 4) if d else "",
            "powered_for_auroc_0p60": ("yes" if d and d_to_auc(d) <= 0.60 else "no"),
        })

    # ---- write ----------------------------------------------------------------------------
    with open(os.path.join(HERE, "Q4-coupling_feasibility.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(feas_rows[0]))
        w.writeheader()
        w.writerows(feas_rows)

    with open(os.path.join(HERE, "Q4-coupling_power.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(power_rows[0]))
        w.writeheader()
        w.writerows(power_rows)

    with open(os.path.join(HERE, "Q4-coupling_power_by_gene.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(gene_power[0]))
        w.writeheader()
        w.writerows(gene_power)

    meta = {
        "generated": "2026-12-02",
        "label_rule": "lfc_mean < 5th percentile of non-targeting control guides for the same "
                      "(editor, cell line); stop-gains excluded",
        "n_feature_rows": n_rows_total,
        "n_missense_rows": n_missense,
        "n_rows_dropped_no_control_threshold": n_no_threshold,
        "n_genes": k,
        "n_positions_measured_missense": n_pos,
        "n_positions_fatal": n_fatal,
        "n_positions_nonfatal": n_nonfatal,
        "position_fatal_rate": round(fatal_rate, 4),
        "icc_fatal_by_gene": round(icc, 4),
        "mean_positions_per_gene": round(mbar, 2),
        "design_effect": round(design_effect, 3),
        "effective_n_positions": round(n_eff_positions, 1),
        "total_column_pairs_full_length_all_genes": tot_pairs_full,
        "total_column_pairs_both_positions_measured": tot_pairs_measured,
        "genes_powered_for_auroc_0p60": sum(1 for r in gene_power
                                           if r["powered_for_auroc_0p60"] == "yes"),
        "what_this_does_not_cover": [
            "It does not measure whether coupling degree has any relationship to lethality; it "
            "measures only what size of relationship this sample could see.",
            "The ICC is computed on the LABEL, not on coupling degree. Coupling degree will have "
            "its own, probably larger, within-gene autocorrelation, so the effective n for a "
            "degree-vs-label test is an UPPER bound on what is written here.",
            "It assumes the alignment side will deliver a degree value for every measured "
            "position. It will not: Pfam domain coverage is partial, so the realised n is smaller.",
            "It says nothing about the three causes of a column correlation. That is the separate "
            "null-distribution deliverable.",
        ],
    }
    with open(os.path.join(HERE, "Q4-coupling-power.json"), "w") as fh:
        json.dump({"_meta": meta, "pooled_power": power_rows}, fh, indent=2)

    print(json.dumps(meta, indent=2))
    print()
    for r in power_rows:
        print(r["stratum"], "->", r["n_positions_total"], "pos,",
              "d_min", r["min_detectable_cohens_d"], "AUROC_min", r["min_detectable_auroc"],
              "rho_min", r["min_detectable_spearman_rho"])


if __name__ == "__main__":
    main()
