#!/usr/bin/env python
"""Score coupling degree against the screen's fatal label. Section 7 of Q4-SPEC-coupling.md.

    python -P aiscientist/track2-evolutionary/coupling_score.py --gate species

THIS IS THE ONLY FILE IN THE SET THAT TOUCHES THE SCREEN'S LABELS. The statistic, the nulls and
the thresholds were all computed in `coupling_build.py` with no label in scope, so nothing in the
coupling table can have been chosen to make this number better. Every constant (theta, R, C, the
number of entropy bins, the 95th percentile) was fixed in `coupling_sweep.md` before this ran.

WORDS, spelled out because a file is read alone
  Fatal label: a (gene, canonical position) is fatal if ANY missense change measured at it has a
    mean log fold change below the 5th percentile of the non-targeting control guides for the same
    base editor and cell line. Log fold change is how much the edited cell population grew or
    shrank relative to the starting pool, on a logarithmic scale, so a strong negative number means
    those cells died out. Stop-gains are excluded, because a premature stop removes the whole rest
    of the protein and is a different experiment (D-023). The threshold comes from
    `features/baseline.py control_thresholds()` and is re-used, not re-derived.
  AUROC (area under the receiver operating characteristic curve): the probability that a randomly
    chosen fatal position scores above a randomly chosen non-fatal one. 0.5 is chance.
  MCC (Matthews correlation coefficient): a correlation between predicted and true binary labels;
    0 is chance, 1 is perfect. Unlike accuracy it is not flattered by a rare positive class.
  Clustered bootstrap: resample GENES, not positions. Positions inside one gene share the gene's
    biology, its cell lines and its guide library, so they are not independent draws; resampling
    positions understates the interval by roughly the square root of the design effect, which Q4
    measured at 8.49, so about three-fold.
  Partial association: the score's AUROC after the score has been rank-regressed on a control
    quantity and only the residual kept. If the association dies here, the honest headline is that
    the score adds nothing beyond that control.

PRE-REGISTERED BARS, copied from Q4-SPEC-coupling.md section 7 before this script was run
  minimum detectable pooled AUROC on the clustered effective sample ... 0.611
  protein length alone, pooled AUROC ................................. 0.585
  burial (1 - relative solvent accessibility), pooled AUROC .......... 0.599
  burial, within-gene AUROC .......................................... 0.568
A pooled AUROC below 0.611 is NOT a finding and is reported as "below the detection floor". A
pooled AUROC between 0.585 and 0.611 is NOT distinguishable from protein length.
"""
import argparse
import csv
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "features"))
import baseline  # noqa: E402

COUPLING_DIR = r"C:\Temp\ffff-track2\coupling"
FEATURES = os.path.join(ROOT, "features", "residue_features.csv")
DOMAINS = os.path.join(ROOT, "aiscientist", "track1-firstprinciples",
                       "Q4-coupling-pfam_domains.csv")
TEST_BOX_GENES = ("BRCA1", "HNRNPU", "MED12")
BARS = {"min_detectable_pooled_auroc": 0.611, "protein_length_pooled_auroc": 0.585,
        "burial_pooled_auroc": 0.599, "burial_within_gene_auroc": 0.568,
        "physics_baseline_missense_mcc": 0.091, "pooled_label_noise_ceiling_mcc": 0.441,
        "replicate_measured_ceiling_mcc": 0.7578}


# ------------------------------------------------------------------- labels --
def load_labels():
    thr = baseline.control_thresholds()
    fatal, measured, length, rsa = {}, set(), {}, {}
    with open(FEATURES, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["is_stop_gain"] == "True":
                continue
            if not r["canonical_position"].strip():
                continue
            key = (r["gene"], int(r["canonical_position"]))
            measured.add(key)
            length[r["gene"]] = int(r["protein_length"])
            if r["rsa"].strip():
                rsa[key] = float(r["rsa"])
            t = thr.get((r["editor"], r["cell_line"]))
            if t is None or not r["lfc_mean"].strip():
                continue
            if float(r["lfc_mean"]) < t["threshold_lfc"]:
                fatal[key] = 1
            else:
                fatal.setdefault(key, 0)
    return fatal, measured, length, rsa, thr


def deep_window_positions(ratio_floor=100.0):
    """Positions inside a Pfam window whose raw-sequence-count-over-length upper bound >= floor."""
    out = set()
    with open(DOMAINS, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            try:
                if float(r["raw_seqs_over_L_upper_bound"]) < ratio_floor:
                    continue
            except ValueError:
                continue
            for p in range(int(r["canonical_start"]), int(r["canonical_end"]) + 1):
                out.add((r["gene"], p))
    return out


# -------------------------------------------------------------- statistics --
def auroc(score, label):
    """Mann-Whitney AUROC with mid-ranks for ties. Returns nan if either class is empty."""
    score = np.asarray(score, dtype=np.float64)
    label = np.asarray(label, dtype=np.int64)
    n1 = int(label.sum())
    n0 = len(label) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(score, kind="mergesort")
    s = score[order]
    ranks = np.empty(len(s), dtype=np.float64)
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


def rankdata(x):
    x = np.asarray(x, dtype=np.float64)
    order = np.argsort(x, kind="mergesort")
    s = x[order]
    ranks = np.empty(len(s), dtype=np.float64)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        ranks[i:j + 1] = (i + j) / 2.0 + 1.0
        i = j + 1
    out = np.empty(len(s))
    out[order] = ranks
    return out


def spearman(a, b):
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def partial_auroc(score, control, label):
    """AUROC of score after rank-regressing it on control and keeping the residual."""
    ok = np.isfinite(control)
    if ok.sum() < 20 or len(np.unique(label[ok])) < 2:
        return float("nan"), int(ok.sum())
    rs, rc = rankdata(score[ok]), rankdata(control[ok])
    if rc.std() == 0:
        return auroc(score[ok], label[ok]), int(ok.sum())
    beta = np.cov(rs, rc)[0, 1] / np.var(rc)
    resid = rs - beta * (rc - rc.mean())
    return auroc(resid, label[ok]), int(ok.sum())


def cluster_bootstrap_auroc(score, label, gene, B=2000, seed=20261202):
    rng = np.random.default_rng(seed)
    genes = np.unique(gene)
    idx_by = {g: np.flatnonzero(gene == g) for g in genes}
    vals = []
    for _ in range(B):
        pick = rng.choice(genes, size=len(genes), replace=True)
        sel = np.concatenate([idx_by[g] for g in pick])
        v = auroc(score[sel], label[sel])
        if np.isfinite(v):
            vals.append(v)
    if not vals:
        return float("nan"), float("nan"), 0
    return (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5)), len(vals))


def within_gene_auroc(score, label, gene):
    """Count-weighted mean of per-gene AUROCs. Genes with one class contribute nothing and are
    counted, because a mean over an unstated denominator is how this project got nine retractions."""
    tot_w = 0.0
    acc = 0.0
    used, skipped = [], []
    for g in np.unique(gene):
        m = gene == g
        v = auroc(score[m], label[m])
        if np.isfinite(v):
            acc += v * m.sum()
            tot_w += m.sum()
            used.append(g)
        else:
            skipped.append((str(g), int(m.sum()), int(label[m].sum())))
    return (acc / tot_w if tot_w else float("nan")), used, skipped


def mcc_at_budget(score, label):
    """MCC with the predicted-positive count set equal to the actual fatal count (project standard).

    Every predictor in this project gets the same budget, so the number is comparable to the
    physics baseline's +0.091 without a threshold having been tuned.
    """
    n1 = int(label.sum())
    if n1 == 0 or n1 == len(label):
        return float("nan")
    order = np.argsort(-score, kind="mergesort")
    pred = np.zeros(len(label), dtype=np.int64)
    pred[order[:n1]] = 1
    tp = int(((pred == 1) & (label == 1)).sum())
    fp = int(((pred == 1) & (label == 0)).sum())
    fn = int(((pred == 0) & (label == 1)).sum())
    tn = int(((pred == 0) & (label == 0)).sum())
    den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return float((tp * tn - fp * fn) / den) if den > 0 else float("nan")


# ----------------------------------------------------------------- the run --
def report_block(name, score, label, gene, entropy, burial, extra=None):
    out = {"name": name, "n_positions": int(len(label)), "n_fatal": int(label.sum()),
           "n_genes": int(len(np.unique(gene)))}
    if len(label) < 20 or len(np.unique(label)) < 2:
        out["skipped"] = "fewer than 20 positions or only one label class"
        return out
    out["fatal_rate"] = round(float(label.mean()), 4)
    a = auroc(score, label)
    lo, hi, nb = cluster_bootstrap_auroc(score, label, gene)
    out["pooled_auroc"] = round(float(a), 4)
    out["pooled_auroc_ci95_clustered_by_gene"] = [round(lo, 4), round(hi, 4)]
    out["bootstrap_replicates_used"] = nb
    wg, used, skipped = within_gene_auroc(score, label, gene)
    out["within_gene_auroc_count_weighted"] = round(float(wg), 4) if np.isfinite(wg) else None
    out["within_gene_n_genes_scored"] = len(used)
    out["within_gene_genes_not_scorable_one_class"] = skipped
    out["pooled_minus_within_gene"] = (round(float(a - wg), 4) if np.isfinite(wg) else None)
    pe, ne = partial_auroc(score, entropy, label)
    out["partial_auroc_controlling_column_entropy"] = round(float(pe), 4) if np.isfinite(pe) else None
    out["n_positions_for_entropy_control"] = ne
    pb, nbu = partial_auroc(score, burial, label)
    out["partial_auroc_controlling_burial"] = round(float(pb), 4) if np.isfinite(pb) else None
    out["n_positions_for_burial_control"] = nbu
    out["missense_mcc_at_equal_budget_pooled"] = round(float(mcc_at_budget(score, label)), 4)
    out["verdict_against_bars"] = verdict(a)
    # Two ways this cell can be uninterpretable, each stated rather than left for a reader to spot.
    warn = []
    ng = out["n_genes"]
    if ng < 3:
        warn.append(f"the 95% interval is DEGENERATE: it is a bootstrap over genes and this cell "
                    f"has only {ng}, so resampling genes returns the same positions every time and "
                    f"the interval collapses onto the point estimate. It is not an interval.")
    if int(label.sum()) < 30:
        warn.append(f"only {int(label.sum())} fatal positions. The pre-registered floor of 0.611 "
                    f"was computed for an effective sample of 298 to 372 positions; this cell is "
                    f"far below that, so its AUROC is noise whichever direction it points. It is "
                    f"reported because the specification asks for it, not because it means "
                    f"anything.")
    if len(label) - int(label.sum()) < 30:
        warn.append(f"only {len(label) - int(label.sum())} non-fatal positions, same problem in "
                    f"the other class.")
    if warn:
        out["DO_NOT_INTERPRET"] = warn
    if extra:
        out.update(extra)
    return out


def verdict(a):
    if not np.isfinite(a):
        return "not scorable"
    if a <= BARS["protein_length_pooled_auroc"]:
        return (f"pooled AUROC {a:.4f} is BELOW the detection floor of 0.611 AND at or below the "
                f"0.585 that protein length alone reaches. Not a finding. This design could not "
                f"have detected an AUROC below 0.611, so a result in that range is an absence of "
                f"power, not an absence of effect.")
    if a < BARS["min_detectable_pooled_auroc"]:
        return (f"pooled AUROC {a:.4f} is below the detection floor of 0.611 and NOT "
                f"distinguishable from protein length (0.585). Not a finding.")
    return (f"pooled AUROC {a:.4f} clears the 0.611 detection floor and the 0.585 protein-length "
            f"bar; check the within-gene number and both partials before believing it.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gate", choices=["neff", "species"], default="species")
    ap.add_argument("--tag", default="")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    tag = a.tag or f"{a.gate}.t0.8.R30.C16"

    files = sorted(glob.glob(os.path.join(COUPLING_DIR, f"*.{tag}.json")))
    files = [f for f in files if not os.path.basename(f).startswith("_")]
    if not files:
        print(f"no shards for tag {tag} in {COUPLING_DIR}", file=sys.stderr)
        return 1

    rows, metas = [], {}
    for f in files:
        d = json.load(open(f, encoding="utf-8"))
        metas[d["_meta"]["gene"]] = d["_meta"]
        rows.extend(d["degree"])

    fatal, measured, plen, rsa, thr = load_labels()
    deep = deep_window_positions()

    rec = []
    for r in rows:
        key = (r["gene"], r["canonical_position"])
        if key not in fatal:
            continue
        rec.append((r["gene"], r["canonical_position"], float(r["degree_norm"]),
                    int(r["n_partners_above_null"]), float(r["column_entropy_nats"]),
                    fatal[key], plen.get(r["gene"], 0),
                    (1.0 - rsa[key]) if key in rsa else float("nan"), key in deep,
                    float(r["strongest_score"])))
    if not rec:
        print("no labelled position intersects the coupling table", file=sys.stderr)
        return 1

    gene = np.array([x[0] for x in rec])
    dnorm = np.array([x[2] for x in rec], dtype=np.float64)
    draw = np.array([x[3] for x in rec], dtype=np.float64)
    ent = np.array([x[4] for x in rec], dtype=np.float64)
    lab = np.array([x[5] for x in rec], dtype=np.int64)
    length = np.array([x[6] for x in rec], dtype=np.float64)
    burial = np.array([x[7] for x in rec], dtype=np.float64)
    isdeep = np.array([x[8] for x in rec], dtype=bool)
    is_test = np.isin(gene, TEST_BOX_GENES)

    surv = [m["frac_pairs_surviving"] for m in metas.values()]
    surv1 = [m["frac_surviving_n1_only"] for m in metas.values()]
    surv3 = [m["frac_surviving_n3_only"] for m in metas.values()]

    res = {
        "_meta": {
            "gate": a.gate, "tag": tag, "generated": "2026-12-02",
            "n_genes_with_a_coupling_table": len(metas),
            "n_labelled_positions_intersecting": len(rec),
            "box_used_for_development": "NONE of the sandboxes. Development used the curated panel "
                                        "in features/residue_features.csv. The validation box "
                                        "ffff-val does not exist yet (aiscientist/BACKLOG.md), so "
                                        "'validation' here means the 44 panel genes that are NOT "
                                        "the test box's three target proteins, and 'test' means "
                                        "those three. ffff-proto5/private/ was never read.",
            "test_box_target_genes": list(TEST_BOX_GENES),
            "label": "fatal if any missense change at the position has lfc_mean below the 5th "
                     "percentile of non-targeting control guides for the same editor and cell "
                     "line; stop-gains excluded. Thresholds re-used from features/baseline.py "
                     "control_thresholds(), not re-derived.",
            "control_thresholds": {f"{e}/{c}": v["threshold_lfc"] for (e, c), v in sorted(thr.items())},
            "pre_registered_bars": BARS,
            "nulls_applied": "N1 (within-clade column permutation, estimated) + N3 "
                             "(entropy-matched pair null, analytic). N2 and N4 NOT run.",
            "pair_survival_fraction": {
                "both_nulls_median_over_genes": round(float(np.median(surv)), 5),
                "n1_only_median_over_genes": round(float(np.median(surv1)), 5),
                "n3_only_median_over_genes": round(float(np.median(surv3)), 5),
                "nominal_rate_of_a_95th_percentile_null": 0.05,
                "reading": "a 95th-percentile null passes 5% of pairs BY CONSTRUCTION when there "
                           "is no signal. A survival fraction at or below 0.05 therefore means no "
                           "measurable excess of coupled pairs over the matched null, which is a "
                           "property of the statistic and the alignment depth, not of the label.",
            },
        },
        "degree_versus_protein_length": {
            "spearman_degree_raw_vs_length": round(spearman(draw, length), 4),
            "spearman_degree_norm_vs_length": round(spearman(dnorm, length), 4),
            "spearman_degree_norm_vs_column_entropy": round(spearman(dnorm, ent), 4),
            "why": "every per-gene criterion this project built turned out to be downstream of "
                   "protein length at rho +0.844 (D-038), and nine conclusions were retracted as "
                   "selection or composition artefacts. If degree_norm still tracks length, the "
                   "finding is a length finding.",
        },
        "blocks": {},
    }

    val = ~is_test
    res["blocks"]["validation_44_genes"] = report_block(
        "validation (panel minus the test box's three target proteins)",
        dnorm[val], lab[val], gene[val], ent[val], burial[val])
    res["blocks"]["validation_44_genes_deepest_windows"] = report_block(
        "validation, positions inside a Pfam window with raw-seqs-over-length upper bound >= 100",
        dnorm[val & isdeep], lab[val & isdeep], gene[val & isdeep], ent[val & isdeep],
        burial[val & isdeep])
    res["blocks"]["test_box_3_genes_SINGLE_LOOK"] = report_block(
        "test box target proteins BRCA1, HNRNPU, MED12 - scored ONCE, nothing tuned on them",
        dnorm[is_test], lab[is_test], gene[is_test], ent[is_test], burial[is_test])
    res["blocks"]["all_genes_pooled"] = report_block(
        "all genes with a coupling table, pooled (reported for completeness, not as the headline)",
        dnorm, lab, gene, ent, burial)

    # A SECOND MEASURE OF THE SAME QUESTION. The standing rule is that one metric's zero is not an
    # absence: before reporting that coupling carries no signal, ask what `degree_norm` would miss
    # and test the claim a second way that could find it. Three alternatives are scored on the same
    # validation positions. `strongest_score` would find a position with ONE strong partner that
    # degree's counting misses. Negated column entropy is the conservation statistic this table
    # already contains, and it is here as a POSITIVE CONTROL: if it separates the label and degree
    # does not, the honest headline is that coupling adds nothing beyond conservation, measured
    # rather than asserted. Burial is Track 1's declared input, with its published bar.
    res["second_measures_on_validation"] = {
        "why": ("one metric's zero is not an absence. If degree_norm shows nothing, the claim needs "
                "a measure that COULD have found a signal. These are scored on the same positions, "
                "with the same label and the same clustered interval."),
        "strongest_single_partner_score": report_block(
            "max corrected score over partners (finds a position with one strong partner that "
            "degree's counting would miss)",
            np.array([x[9] for x in rec], dtype=np.float64)[val], lab[val], gene[val], ent[val],
            burial[val]),
        "negated_column_entropy_positive_control": report_block(
            "minus reweighted column entropy - i.e. conservation, the statistic this table already "
            "contains. A POSITIVE CONTROL for the pipeline, not a new finding.",
            -ent[val], lab[val], gene[val], ent[val], burial[val]),
        "protein_length_alone_reference_bar": report_block(
            "the gene's protein length, identical for every position in the gene - a score with NO "
            "residue-level information in it at all. Published bar on the full labelled set: "
            "pooled 0.585. Recomputing it HERE is the point: if it does not reproduce, the "
            "published pooled bars are not comparable on this subset.",
            length[val], lab[val], gene[val], ent[val], burial[val]),
        "burial_reference_bar": report_block(
            "burial = 1 - relative solvent accessibility, a COMPUTED label from a PREDICTED "
            "AlphaFold model. Published bar: pooled 0.599, within-gene 0.568.",
            np.where(np.isfinite(burial), burial, 0.0)[val], lab[val], gene[val], ent[val],
            burial[val]),
    }

    vb = res["blocks"]["validation_44_genes"]
    tb = res["blocks"]["test_box_3_genes_SINGLE_LOOK"]
    res["validation_minus_test_gap"] = (
        round(vb.get("pooled_auroc", float("nan")) - tb.get("pooled_auroc", float("nan")), 4)
        if isinstance(vb.get("pooled_auroc"), float) and isinstance(tb.get("pooled_auroc"), float)
        else None)

    res["per_gene"] = sorted(
        [{"gene": g, "n_positions": int((gene == g).sum()),
          "n_fatal": int(lab[gene == g].sum()),
          "n_retained_columns": metas[g]["n_retained_columns"],
          "neff": metas[g]["neff"], "n_sequences": metas[g]["n_sequences"],
          "frac_pairs_surviving": metas[g]["frac_pairs_surviving"],
          "auroc": (round(float(auroc(dnorm[gene == g], lab[gene == g])), 4)
                    if len(np.unique(lab[gene == g])) == 2 else None),
          "is_test_box_gene": bool(g in TEST_BOX_GENES)}
         for g in np.unique(gene)], key=lambda x: -x["n_positions"])

    out = a.out or os.path.join(HERE, f"coupling_score.{a.gate}.json")
    json.dump(res, open(out, "w", encoding="utf-8"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "per_gene"}, indent=1))
    print(f"\nwritten -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
