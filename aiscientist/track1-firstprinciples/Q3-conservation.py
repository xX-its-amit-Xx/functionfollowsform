#!/usr/bin/env python
"""Q3: the conservation statistic itself. Three estimators, every constant swept,
nothing fitted to the screen's labels, scored with the project's own evaluator.

------------------------------------------------------------------------------
WHAT THIS COMPUTES, in plain words before any mathematics

An orthologue is the same gene in another species, inherited from a shared
ancestor. If we line up the human protein against the same protein in 170 other
vertebrates, each residue position becomes a COLUMN: the human letter plus the
letter each other species carries there. A column where every species has
tryptophan has survived several hundred million years of mutation without ever
changing, which is evidence - not proof - that changing it is costly. A column
where species disagree freely has been changing all along without apparent harm.

"Conservation" is any statistic that turns such a column into one number. Three
are computed here, because each fails in a different way and a single one would
hide its own failure mode:

1. ENTROPY (`entropy_rw`). Shannon entropy is the expected surprise of the
   column's letter distribution, measured in bits: zero when one letter is always
   present, log2(20) = 4.32 bits when all twenty are equally likely. LOW entropy
   means conserved. Its failure: it counts sequences, and the sequences we have
   are not a random sample of life. 100 near-identical mammals plus 2 fish report
   almost no entropy everywhere, so the statistic would be measuring who got
   sequenced. The fix is REWEIGHTING: each sequence's vote is divided by the
   number of sequences that resemble it above an identity threshold, so a block of
   100 near-duplicates casts roughly one vote between them. The effective number
   of sequences, Neff, is the sum of those weights, and it is the honest sample
   size of the column.

2. JENSEN-SHANNON DIVERGENCE from a background (`jsd`). Entropy treats all
   letters alike, but the letters are not alike in abundance: a column made
   entirely of leucine is far less surprising than one made entirely of
   tryptophan, because leucine is roughly four times commoner in proteins to begin
   with. JSD asks how far the column's distribution sits from the background
   composition instead, so a rare letter held fixed scores higher than a common
   one held fixed. HIGH JSD means conserved. Its failure: it inherits whatever
   background you choose, which is why the background is a swept constant here
   and not a default.

3. POSITION-SPECIFIC SUBSTITUTION LOG-ODDS (`subst_logodds`). The first two
   describe the POSITION. The screen measures a SUBSTITUTION: this reference amino
   acid becoming this particular alternative one. So the third estimator asks,
   for the actual ref->alt pair, how much rarer `alt` is in this column than the
   background would predict: log2(p_alt_here / q_alt_background). A strongly
   negative value says "this change is one the family never makes HERE", which is
   the question the task actually asks. It is also the only one of the three that
   can be evaluated for a substitution the base editor can never create, which is
   why Q5's 354 unreachable substitutions need it. Its failure: it needs the
   column to have enough weight behind it to make a statement about a single rare
   letter at all, so it is the estimator most damaged by shallow alignments, and
   it depends on a pseudocount to stay finite.

Sign convention, stated once because getting it backwards is the easiest possible
error: the SCORE handed to the evaluator must INCREASE with predicted damage. So
the predictors are -entropy_rw, +jsd and -subst_logodds. The CSV stores the raw
estimator values, not the sign-flipped ones.

------------------------------------------------------------------------------
WHAT IS FITTED TO THE LABELS: nothing. Every constant is an external choice,
published as a grid, and the headline is read at a grid point registered in
DEFAULTS below by argument from the alignment's own properties, not by which
setting scored best. The whole grid is printed so the reader can see how much the
answer moves - because in this project the most load-bearing constant was never
varied until it collapsed, and the physics baseline's mean missense MCC moves
across 0.057 / 0.091 / 0.097 / 0.075 on the scoring gate alone (DECISIONS.md
D-038). A number from one grid point is not a result.

Usage:  python -P Q3-conservation.py [--grid full|axis] [--out DIR]
Reads:  C:\\Temp\\ffff-track2\\msa\\<gene>.A.tsv   (Q3-fetch_orthologs.py)
        features/residue_features.csv              (the screen, annotated)
        features/reference_sequences.json           (authoritative numbering, D-300)
        C:\\Temp\\ffff\\curated\\guide_lfc.csv       (controls, via baseline.py)
Writes: Q3-conservation_score.csv, Q3-sweep.md, Q3-scoring.md, Q3-scoring.json
"""
import argparse
import csv
import json
import math
import os
import statistics
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "features"))
from baseline import (PREDICTORS, control_thresholds, evaluate,  # noqa: E402
                      f as fnum, b as fbool, mcc, confusion)

MSA = r"C:\Temp\ffff-track2\msa"
FEATURES = os.path.join(REPO, "features", "residue_features.csv")
REFSEQ = os.path.join(REPO, "features", "reference_sequences.json")

AA = "ACDEFGHIKLMNPQRSTVWY"
AAI = {a: i for i, a in enumerate(AA)}
GAP = -1

# The gate that produced +0.091 (D-038). Quoted with every number, never alone.
MIN_FATAL, MIN_TOTAL = 5, 20

# Genes that are TARGETS OF THE TEST BOX ffff-proto5. Their identity is known from
# the file NAMES in its private/ directory (BRCA1_cases.json, HNRNPU_cases.json,
# MED12_cases.json); no file in private/ was opened. Nothing here is tuned per
# gene, but the headline is ALSO reported with these three removed, because a grid
# point chosen while looking at a score computed partly on them would be tuning on
# the test box's gene set, which HIERARCHY.md forbids.
PROTO5_TARGETS = {"BRCA1", "HNRNPU", "MED12"}

# ---------------------------------------------------------------- the grid
# Registered BEFORE any score was computed, each by an argument from the data's own
# properties. The reasons are in Q3-sweep.md so that a reader can disagree with the
# reason rather than only with the number.
DEFAULTS = {
    "identity_threshold": 0.80,
    "gap_cut": 0.50,
    "pseudocount": 1.0,
    "background": "panel_composition",
    "neff_floor": 3.0,
}
SWEEP = {
    "identity_threshold": [0.62, 0.70, 0.80, 0.90, 1.01],   # 1.01 = no reweighting
    "gap_cut": [0.20, 0.50, 0.80, 1.01],                    # 1.01 = no column dropped
    "pseudocount": [0.0, 0.5, 1.0, 5.0],
    "background": ["panel_composition", "alignment_pooled", "uniform", "blosum62"],
    "neff_floor": [1.0, 3.0, 5.0, 10.0],
}

# Background amino-acid frequencies as published in the NCBI BLAST BLOSUM62 matrix
# file's companion documentation. Read FULL from
# https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM62 (header only; that file
# carries the SCORES). These frequencies are Robinson & Robinson-style background
# values as distributed with BLAST; they are a SECONDHAND copy of a published
# composition, tagged as such in Q3-sources.md, and they are present only as one
# arm of the background sweep so that the panel's own composition can be compared
# against an external one.
BLOSUM62_BG = {
    "A": 0.07422, "C": 0.02469, "D": 0.05363, "E": 0.05431, "F": 0.04742,
    "G": 0.07415, "H": 0.02621, "I": 0.06792, "K": 0.05816, "L": 0.09891,
    "M": 0.02499, "N": 0.04465, "P": 0.03854, "Q": 0.03426, "R": 0.05161,
    "S": 0.05723, "T": 0.05089, "V": 0.07292, "W": 0.01303, "Y": 0.03228,
}


# ---------------------------------------------------------------- alignments

def load_alignment(gene):
    """Returns (matrix int8 [n_seq, L], species list). Row 0 is human.
    Any character outside the twenty standard amino acids is treated as a gap:
    an X or a selenocysteine carries no information about which letter is there,
    and counting it as a 21st letter would inflate entropy."""
    path = os.path.join(MSA, f"{gene}.A.tsv")
    if not os.path.exists(path):
        return None, None
    species, seqs = [], []
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            species.append(r["species"])
            seqs.append(r["projected"])
    if not seqs:
        return None, None
    L = len(seqs[0])
    M = np.full((len(seqs), L), GAP, dtype=np.int8)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s):
            k = AAI.get(ch)
            if k is not None:
                M[i, j] = k
    return M, species


def identity_matrix(M):
    """Pairwise fractional identity over columns where BOTH sequences have a
    residue. Gaps are not counted as agreement or disagreement: a missing residue
    is missing evidence, and scoring it either way would make alignment length
    drive the weights."""
    n = M.shape[0]
    present = M >= 0
    ident = np.zeros((n, n), dtype=np.float32)
    for i in range(n):
        both = present[i] & present
        same = both & (M[i] == M)
        denom = both.sum(axis=1)
        num = same.sum(axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            ident[i] = np.where(denom > 0, num / np.maximum(denom, 1), 0.0)
    return ident


def weights_for(ident, t):
    """w_i = 1 / (number of sequences within identity >= t of i, counting itself).
    A block of near-duplicates therefore casts about one vote between them. Neff,
    the sum of the weights, is the column's honest sample size.

    WHY THIS RULE AND NOT THE ALTERNATIVES. Position-specific weighting
    (Henikoff & Henikoff 1994) reweights per column, which couples the weight to
    the very column being scored and so cannot be swept as one constant. A
    phylogenetic weighting needs a tree with branch lengths, which introduces a
    model we have not validated. The identity-threshold rule has exactly ONE
    constant, which is what makes the sweep meaningful."""
    if t > 1.0:
        return np.ones(ident.shape[0], dtype=np.float64)
    close = (ident >= t).sum(axis=1).astype(np.float64)
    return 1.0 / np.maximum(close, 1.0)


def column_counts(M, w, positions):
    """Weighted letter counts for the requested 0-based columns.
    Returns counts [n_pos, 20], gap_weight [n_pos], neff [n_pos]."""
    sub = M[:, positions]                                  # [n_seq, n_pos]
    counts = np.zeros((len(positions), 20), dtype=np.float64)
    for a in range(20):
        counts[:, a] = w @ (sub == a)
    present = (sub >= 0)
    neff = w @ present
    gapw = w.sum() - neff
    return counts, gapw, neff


# ---------------------------------------------------------------- estimators

def estimators(counts, neff, bg, alpha):
    """counts [n,20] weighted letter counts; neff [n]; bg [20]; alpha pseudocount.

    p = (counts + alpha*bg) / (neff + alpha) is the pseudocounted column
    distribution. The pseudocount is a prior of alpha effective observations drawn
    from the background: with alpha = 0 a letter never seen gets probability zero
    and its log-odds is minus infinity, which is a statement no column with 50
    sequences is entitled to make about a letter that appears in 1% of proteins."""
    p = (counts + alpha * bg[None, :]) / (neff[:, None] + alpha)
    rs = p.sum(axis=1, keepdims=True)
    p = np.divide(p, rs, out=np.zeros_like(p), where=rs > 0)

    with np.errstate(divide="ignore", invalid="ignore"):
        ent = -np.sum(np.where(p > 0, p * np.log2(p), 0.0), axis=1)
        m = 0.5 * (p + bg[None, :])
        kl_pm = np.sum(np.where(p > 0, p * np.log2(np.divide(
            p, m, out=np.ones_like(p), where=m > 0)), 0.0), axis=1)
        q = np.broadcast_to(bg[None, :], p.shape)
        kl_qm = np.sum(np.where(q > 0, q * np.log2(np.divide(
            q, m, out=np.ones_like(m), where=m > 0)), 0.0), axis=1)
    jsd = 0.5 * (kl_pm + kl_qm)
    return ent, jsd, p


# ---------------------------------------------------------------- data joins

def load_rows():
    rows = list(csv.DictReader(open(FEATURES, newline="")))
    return rows


def panel_background(ref):
    """Amino-acid composition of the 47 human reference sequences themselves.
    Chosen as the default background because 'rarer than expected' should mean
    rarer than in THESE proteins, not rarer than in some other database whose
    composition reflects which organisms people sequence."""
    cnt = np.zeros(20)
    for g, v in ref.items():
        for ch in v["sequence"]:
            k = AAI.get(ch)
            if k is not None:
                cnt[k] += 1
    return cnt / cnt.sum()


def spearman(x, y):
    """Spearman rank correlation with average ranks for ties. Written out rather
    than imported so the number does not depend on a library version, and because
    scipy is not guaranteed on every machine this runs on."""
    n = len(x)
    if n < 3:
        return None
    def rank(v):
        order = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = rank(list(x)), rank(list(y))
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if dx == 0 or dy == 0:
        return None
    return num / (dx * dy)


# ---------------------------------------------------------------- the build

def build(rows, ref, verbose=True):
    """One pass over the alignments producing, for every identity threshold in the
    sweep, the weighted letter counts of every column the screen actually measures.
    Everything downstream (gap cut, pseudocount, background, Neff floor) is cheap
    arithmetic on these counts, which is what makes a 1,280-point grid affordable."""
    # 7 rows in the panel sit ONE PAST the last residue: the natural stop codon,
    # recorded with ref_aa '*' and alt_aa '*' (ARNT 790, BCL2L2 194, BRCA1 1885,
    # EEF2 859, FAS 336, PAX8 451, PEX10 327). These are the same 7 pairs D-300
    # skipped for carrying a non-standard reference letter. They have no alignment
    # column by construction, are stop-gain rows, and never enter the missense
    # headline; they are dropped here rather than silently clamped to the last
    # residue, which would attach a real column to a change that is not a change.
    needed = defaultdict(set)
    for r in rows:
        p = int(r["position"])
        if p < 1 or p > len(ref[r["gene"]]["sequence"]):
            continue
        needed[r["gene"]].add(p)

    index = {}                       # (gene, position) -> flat row in the arrays
    keys = []
    per_t = {t: [] for t in SWEEP["identity_threshold"]}
    gap_t = {t: [] for t in SWEEP["identity_threshold"]}
    neff_t = {t: [] for t in SWEEP["identity_threshold"]}
    nseq = {}
    align_meta = {}

    for gene in sorted(needed):
        M, species = load_alignment(gene)
        pos = sorted(needed[gene])
        if M is None:
            align_meta[gene] = {"n_seqs": 0, "status": "no_alignment"}
            continue
        L = M.shape[1]
        ref_seq = ref[gene]["sequence"]
        if L != len(ref_seq):
            align_meta[gene] = {"n_seqs": M.shape[0], "status": "length_mismatch",
                                "alignment_cols": L, "ref_len": len(ref_seq)}
            continue
        # The human row must BE the screen's reference sequence. This is the
        # authentication that caught two wrong genes at fetch time; it is asserted
        # again here because a file can be replaced between steps.
        human = "".join(AA[c] if c >= 0 else "-" for c in M[0])
        n_mismatch = sum(1 for a, c in zip(human, ref_seq)
                         if a != "-" and a != c)
        if n_mismatch:
            raise SystemExit(f"{gene}: human alignment row disagrees with "
                             f"reference_sequences.json at {n_mismatch} positions")
        ident = identity_matrix(M)
        cols = [p - 1 for p in pos]
        for t in SWEEP["identity_threshold"]:
            w = weights_for(ident, t)
            counts, gapw, neff = column_counts(M, w, cols)
            per_t[t].append(counts)
            gap_t[t].append(gapw)        # absolute gap weight; divided below
            neff_t[t].append(neff)
        for p in pos:
            index[(gene, p)] = len(keys)
            keys.append((gene, p))
        nseq[gene] = M.shape[0]
        align_meta[gene] = {"n_seqs": M.shape[0], "status": "ok",
                            "n_positions_needed": len(pos),
                            "sequence_id": ref[gene]["sequence_id"]}
        if verbose:
            print(f"  {gene}: {M.shape[0]} seqs, {len(pos)} measured positions",
                  flush=True)

    out = {}
    for t in SWEEP["identity_threshold"]:
        counts = np.concatenate(per_t[t], axis=0)
        neff = np.concatenate(neff_t[t], axis=0)
        total_w = neff + np.concatenate(gap_t[t], axis=0)
        gapfrac = np.divide(total_w - neff, np.maximum(total_w, 1e-12))
        out[t] = {"counts": counts, "neff": neff, "gapfrac": gapfrac}
    return out, index, keys, align_meta, nseq


def backgrounds(built, ref):
    bg = {}
    pc = panel_background(ref)
    bg["panel_composition"] = pc
    bg["uniform"] = np.full(20, 1.0 / 20)
    bg["blosum62"] = np.array([BLOSUM62_BG[a] for a in AA])
    pooled = built[DEFAULTS["identity_threshold"]]["counts"].sum(axis=0)
    bg["alignment_pooled"] = pooled / pooled.sum()
    return bg


# ---------------------------------------------------------------- scoring

def row_scores(built, index, bg_arr, gp, rows):
    """Score every feature row at one grid point. Returns three float arrays
    aligned with `rows`, NaN where the column is not usable at this grid point."""
    t = gp["identity_threshold"]
    B = built[t]
    ent, jsd, p = estimators(B["counts"], B["neff"], bg_arr, gp["pseudocount"])
    usable = (B["neff"] >= gp["neff_floor"]) & (B["gapfrac"] <= gp["gap_cut"])

    n = len(rows)
    e_out = np.full(n, np.nan)
    j_out = np.full(n, np.nan)
    s_out = np.full(n, np.nan)
    for i, r in enumerate(rows):
        k = index.get((r["gene"], int(r["position"])))
        if k is None or not usable[k]:
            continue
        e_out[i] = ent[k]
        j_out[i] = jsd[k]
        a = AAI.get(r["alt_aa"])
        if a is not None:
            q = bg_arr[a]
            s_out[i] = math.log2(max(p[k, a], 1e-12) / q) if q > 0 else np.nan
    return e_out, j_out, s_out


def pair_table(rows, thr, scores, missense_only=True,
               min_fatal=MIN_FATAL, min_total=MIN_TOTAL, impute="pair_median",
               exclude_genes=()):
    """Per gene x editor x cell-line pair, reusing baseline.evaluate() unchanged.

    The row set is built EXACTLY as features/constant_sweep.py builds it for the
    +0.091 figure, including its treatment of a missing lfc_mean as 0.0, so the
    numbers are commensurable with +0.091 by construction rather than by argument.
    """
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        if missense_only and r["is_stop_gain"] == "True":
            continue
        if (not missense_only) and r["is_stop_gain"] != "True":
            continue
        if r["gene"] in exclude_genes:
            continue
        groups[(r["gene"], r["editor"], r["cell_line"])].append(i)

    out = []
    for (gene, ed, cl), idx in sorted(groups.items()):
        t = thr.get((ed, cl))
        if not t or len(idx) < min_total:
            continue
        cut = t["threshold_lfc"]
        truth = [(fnum(rows[i], "lfc_mean") or 0) < cut for i in idx]
        n_fatal = sum(truth)
        if n_fatal < min_fatal or n_fatal == len(truth):
            continue
        entry = {"gene": gene, "editor": ed, "cell_line": cl,
                 "n_changes": len(idx), "n_fatal": n_fatal,
                 "protein_length": int(fnum(rows[idx[0]], "protein_length") or 0),
                 "stopgain_frac_of_fatal": round(
                     sum(1 for i, tr in zip(idx, truth)
                         if tr and rows[i]["is_stop_gain"] == "True") / n_fatal, 4),
                 "scores": {}}
        for name, vec in scores.items():
            v = [vec[i] for i in idx]
            finite = [x for x in v if not (x is None or math.isnan(x))]
            entry[f"{name}_coverage"] = round(len(finite) / len(v), 4)
            if len(finite) < 2:
                entry["scores"][name] = None
                continue
            fill = statistics.median(finite) if impute == "pair_median" else None
            if fill is None:
                keep = [k for k, x in enumerate(v)
                        if not (x is None or math.isnan(x))]
                if len(keep) < min_total:
                    entry["scores"][name] = None
                    continue
                sub_truth = [truth[k] for k in keep]
                if sum(sub_truth) < min_fatal or sum(sub_truth) == len(sub_truth):
                    entry["scores"][name] = None
                    continue
                entry["scores"][name] = evaluate([v[k] for k in keep], sub_truth)
            else:
                filled = [fill if (x is None or math.isnan(x)) else x for x in v]
                entry["scores"][name] = evaluate(filled, truth)
        out.append(entry)
    return out


def mean_mcc(pairs, name):
    v = [p["scores"][name]["mcc"] for p in pairs
         if p["scores"].get(name) and p["scores"][name]["mcc"] is not None]
    if not v:
        return {"mean_mcc": None, "n_pairs": 0}
    return {"mean_mcc": round(statistics.fmean(v), 4), "n_pairs": len(v),
            "median_mcc": round(statistics.median(v), 4),
            "min": round(min(v), 4), "max": round(max(v), 4)}


def make_scores(built, index, bg, gp, rows):
    e, j, s = row_scores(built, index, bg[gp["background"]], gp, rows)
    phys = np.array([PREDICTORS["physics_only"](r)[0] for r in rows])
    return {
        # sign flipped so that HIGHER means MORE LIKELY FATAL, for every predictor
        "cons_entropy": -e,
        "cons_jsd": j,
        "cons_substlogodds": -s,
        "physics_only": phys,
    }, (e, j, s, phys)


# ---------------------------------------------------------------- confound checks

def check_variant_type(built, index, bg, gp, rows, thr):
    """CHECK 1. D-023: per-pair physics MCC tracks the stop-gain fraction of the
    FATAL set at rho +0.567 while the stop-gain fraction of ALL changes tracks it
    at only +0.035, so the confound is invisible unless you split. Conservation is
    specifically exposed: it is highest inside structured domains, and stop codons
    are not spread evenly along a protein, so a conservation score could pick up
    'this pair's fatal calls are mostly truncations' and look like biology."""
    scores, _ = make_scores(built, index, bg, gp, rows)
    allpairs = pair_table(rows, thr, scores, missense_only=False,
                          min_fatal=MIN_FATAL, min_total=MIN_TOTAL)
    # all changes, not split: build a combined group table
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[(r["gene"], r["editor"], r["cell_line"])].append(i)
    both = []
    for (gene, ed, cl), idx in sorted(groups.items()):
        t = thr.get((ed, cl))
        if not t or len(idx) < MIN_TOTAL:
            continue
        cut = t["threshold_lfc"]
        truth = [(fnum(rows[i], "lfc_mean") or 0) < cut for i in idx]
        nf = sum(truth)
        if nf < MIN_FATAL or nf == len(truth):
            continue
        sg_fatal = sum(1 for i, tr in zip(idx, truth)
                       if tr and rows[i]["is_stop_gain"] == "True") / nf
        sg_all = sum(1 for i in idx if rows[i]["is_stop_gain"] == "True") / len(idx)
        e = {}
        for name, vec in scores.items():
            v = [vec[i] for i in idx]
            fin = [x for x in v if not math.isnan(x)]
            if len(fin) < 2:
                e[name] = None
                continue
            fill = statistics.median(fin)
            e[name] = evaluate([fill if math.isnan(x) else x for x in v], truth)
        both.append({"sg_fatal": sg_fatal, "sg_all": sg_all, "scores": e,
                     "n_fatal": nf, "n": len(idx)})

    miss = pair_table(rows, thr, scores, missense_only=True)
    stop = pair_table(rows, thr, scores, missense_only=False)
    out = {"n_pairs_all_changes": len(both),
           "n_pairs_missense": len(miss), "n_pairs_stopgain": len(stop),
           "per_predictor": {}}
    for name in scores:
        def rho(key, pool):
            xy = [(p[key], p["scores"][name]["mcc"]) for p in pool
                  if p["scores"].get(name) and p["scores"][name]["mcc"] is not None]
            if len(xy) < 3:
                return None
            r = spearman([a for a, _ in xy], [b for _, b in xy])
            return None if r is None else round(r, 4)
        out["per_predictor"][name] = {
            "all_changes_rho_mcc_vs_stopgain_frac_of_fatal": rho("sg_fatal", both),
            "all_changes_rho_mcc_vs_stopgain_frac_of_all": rho("sg_all", both),
            "mean_mcc_all_changes": mean_mcc(both, name)["mean_mcc"],
            "mean_mcc_missense_only": mean_mcc(miss, name)["mean_mcc"],
            "mean_mcc_stopgain_only": mean_mcc(stop, name)["mean_mcc"],
            "missense_rho_mcc_vs_stopgain_frac_of_fatal": None,
        }
    return out, miss, stop


def check_length(pairs, name):
    """CHECK 2. D-038: fatal-pair count correlates +0.844 with protein length and
    every per-gene criterion this project built turned out to be downstream of
    length. Long multi-domain proteins also have deeper, better-curated alignments
    and more annotated domains, so a conservation score has an extra reason to
    track length. Reported as the raw correlation, the correlation of the residual
    after regressing MCC on log length, and the mean within length terciles."""
    pool = [p for p in pairs
            if p["scores"].get(name) and p["scores"][name]["mcc"] is not None
            and p["protein_length"] > 0]
    if len(pool) < 6:
        return None
    y = [p["scores"][name]["mcc"] for p in pool]
    x = [math.log10(p["protein_length"]) for p in pool]
    rho_raw = spearman(x, y)
    mx, my = statistics.fmean(x), statistics.fmean(y)
    sxx = sum((a - mx) ** 2 for a in x)
    beta = (sum((a - mx) * (b - my) for a, b in zip(x, y)) / sxx) if sxx else 0.0
    resid = [b - (my + beta * (a - mx)) for a, b in zip(x, y)]
    lens = sorted(p["protein_length"] for p in pool)
    q1, q2 = lens[len(lens) // 3], lens[2 * len(lens) // 3]
    terc = {"short": [], "mid": [], "long": []}
    for p, b in zip(pool, y):
        k = "short" if p["protein_length"] <= q1 else (
            "mid" if p["protein_length"] <= q2 else "long")
        terc[k].append(b)
    return {
        "n_pairs": len(pool),
        "rho_mcc_vs_log_length": None if rho_raw is None else round(rho_raw, 4),
        "slope_mcc_per_log10_length": round(beta, 4),
        "mean_mcc_raw": round(my, 4),
        "mean_residual_after_length_adjustment": round(statistics.fmean(resid), 4),
        "sd_residual": round(statistics.stdev(resid), 4) if len(resid) > 1 else None,
        "tercile_boundaries_aa": [q1, q2],
        "mean_mcc_by_length_tercile": {
            k: (round(statistics.fmean(v), 4) if v else None) for k, v in terc.items()},
        "n_by_tercile": {k: len(v) for k, v in terc.items()},
    }


def check_burial(built, index, bg, gp, rows, thr):
    """CHECK 3, the one that could retire this whole track. If conservation is
    simply a restatement of burial - buried residues are conserved because they
    are packed, which is Track 1's input - then Track 2 is not a second witness
    and the two tracks' agreement would be one estimate counted twice (the D-034
    rule). Two measurements: the row-level correlation between the conservation
    score and relative solvent accessibility on confidently modelled residues, and
    the conservation MCC computed WITHIN a burial band, where burial can no longer
    vary. If the within-band MCC is at or below zero, we say so."""
    scores, raw = make_scores(built, index, bg, gp, rows)
    ent, jsd, slo, phys = raw
    PL = 70.0
    ok = [i for i, r in enumerate(rows)
          if r["is_stop_gain"] != "True"
          and fnum(r, "rsa") is not None and fnum(r, "plddt") is not None
          and fnum(r, "plddt") >= PL]
    res = {"n_rows_confident_structure_missense": len(ok),
           "plddt_min": PL, "rsa_buried_threshold": 0.25,
           "row_level_correlations": {}}
    rsa = [fnum(rows[i], "rsa") for i in ok]
    for name, vec in (("entropy_rw", ent), ("jsd", jsd), ("subst_logodds", slo)):
        xy = [(rsa[k], vec[i]) for k, i in enumerate(ok) if not math.isnan(vec[i])]
        if len(xy) > 10:
            r = spearman([a for a, _ in xy], [b for _, b in xy])
            res["row_level_correlations"][f"rho_{name}_vs_rsa"] = (
                None if r is None else round(r, 4))
            res["row_level_correlations"][f"n_{name}"] = len(xy)

    bands = {"buried_rsa_lt_0.25": lambda r: fnum(r, "rsa") < 0.25,
             "exposed_rsa_ge_0.25": lambda r: fnum(r, "rsa") >= 0.25}
    res["within_band"] = {}
    for bname, pred in bands.items():
        sub = [r for r in rows
               if r["is_stop_gain"] != "True"
               and fnum(r, "rsa") is not None and fnum(r, "plddt") is not None
               and fnum(r, "plddt") >= PL and pred(r)]
        idxmap = {id(r): i for i, r in enumerate(rows)}
        band_scores = {k: np.array([v[idxmap[id(r)]] for r in sub])
                       for k, v in scores.items()}
        pairs = pair_table(sub, thr, band_scores, missense_only=True)
        sh = common_pairs(pairs, list(scores))
        res["within_band"][bname] = {
            "n_rows": len(sub), "n_scorable_pairs": len(pairs),
            **{k: mean_mcc(pairs, k) for k in scores},
            "on_the_same_pairs": {"n_pairs": len(sh),
                                  **{k: mean_mcc(sh, k)["mean_mcc"] for k in scores}},
        }
    return res


_PHYS_CACHE = {}


def physics_vector(rows):
    k = id(rows)
    if k not in _PHYS_CACHE:
        _PHYS_CACHE[k] = np.array([PREDICTORS["physics_only"](r)[0] for r in rows])
    return _PHYS_CACHE[k]


# ---------------------------------------------------------------- main

def grid_points(mode):
    """`full` is the complete cross of all five constants (1,280 points). `axis`
    varies one constant at a time around the registered default (18 points). The
    full cross is the honest publication; the axis view is what a reader can read."""
    if mode == "axis":
        pts = [dict(DEFAULTS)]
        for k, vals in SWEEP.items():
            for v in vals:
                if v == DEFAULTS[k]:
                    continue
                gp = dict(DEFAULTS)
                gp[k] = v
                pts.append(gp)
        return pts
    pts = []
    for a in SWEEP["identity_threshold"]:
        for b_ in SWEEP["gap_cut"]:
            for c in SWEEP["pseudocount"]:
                for d in SWEEP["background"]:
                    for e in SWEEP["neff_floor"]:
                        pts.append({"identity_threshold": a, "gap_cut": b_,
                                    "pseudocount": c, "background": d,
                                    "neff_floor": e})
    return pts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid", default="full", choices=["full", "axis"])
    ap.add_argument("--out", default=HERE)
    a = ap.parse_args()

    ref = json.load(open(REFSEQ))["genes"]
    rows = load_rows()
    thr = control_thresholds()
    print(f"rows={len(rows)} genes={len({r['gene'] for r in rows})} "
          f"editor_cellline_thresholds={len(thr)}", flush=True)

    print("building column counts from the alignments...", flush=True)
    built, index, keys, align_meta, nseq = build(rows, ref)
    bg = backgrounds(built, ref)
    phys = physics_vector(rows)

    # ---------------- the headline, at the REGISTERED default grid point
    gp = dict(DEFAULTS)
    scores, raw = make_scores(built, index, bg, gp, rows)
    scores["physics_only"] = phys
    ent, jsd, slo, _ = raw
    miss = pair_table(rows, thr, scores, missense_only=True)
    stop = pair_table(rows, thr, scores, missense_only=False)
    miss_noleak = pair_table(rows, thr, scores, missense_only=True,
                             exclude_genes=PROTO5_TARGETS)
    miss_strict = pair_table(rows, thr, scores, missense_only=True, impute=None)

    PREDS = ["cons_entropy", "cons_jsd", "cons_substlogodds", "physics_only"]
    shared = common_pairs(miss, PREDS)
    headline = {
        "ON_THE_SAME_PAIRS_only_comparison_that_is_valid": {
            "n_pairs": len(shared),
            "why": "a mean over 105 pairs and a mean over 123 pairs are different "
                   "quantities; the pairs that drop out are those where a "
                   "predictor was CONSTANT, which is not a random subset",
            **{k: mean_mcc(shared, k) for k in PREDS}},
        "grid_point": gp,
        "gate": f"fatal>={MIN_FATAL}, total>={MIN_TOTAL} (the +0.091 setting, D-038)",
        "pooled_ceiling_reference": 0.441,
        "ceiling_label": "POOLED over the whole panel (D-030); not a per-pair ceiling",
        "missense_only": {k: mean_mcc(miss, k) for k in PREDS},
        "stopgain_only_NOT_THE_HEADLINE": {k: mean_mcc(stop, k) for k in PREDS},
        "missense_excluding_proto5_target_genes": {
            "genes_excluded": sorted(PROTO5_TARGETS),
            **{k: mean_mcc(miss_noleak, k) for k in PREDS}},
        "missense_no_imputation_rows_without_alignment_dropped": {
            k: mean_mcc(miss_strict, k) for k in PREDS},
    }

    # ---------------- confound checks, run BEFORE the sweep is reported
    print("confound check 1: variant type...", flush=True)
    c1, _m, _s = check_variant_type(built, index, bg, gp, rows, thr)
    sg_all = {}
    g_all = defaultdict(lambda: [0, 0])
    for r in rows:
        k = (r["gene"], r["editor"], r["cell_line"])
        g_all[k][1] += 1
        if r["is_stop_gain"] == "True":
            g_all[k][0] += 1
    for k, (s_, n_) in g_all.items():
        sg_all[k] = s_ / n_ if n_ else 0.0
    for name in PREDS:
        xy = [(sg_all[(p["gene"], p["editor"], p["cell_line"])],
               p["scores"][name]["mcc"]) for p in miss
              if p["scores"].get(name) and p["scores"][name]["mcc"] is not None]
        r_ = spearman([x for x, _ in xy], [y for _, y in xy]) if len(xy) > 2 else None
        if name in c1["per_predictor"]:
            c1["per_predictor"][name]["missense_rho_mcc_vs_stopgain_frac_of_all"] = (
                None if r_ is None else round(r_, 4))
            c1["per_predictor"][name].pop(
                "missense_rho_mcc_vs_stopgain_frac_of_fatal", None)

    print("confound check 2: protein length...", flush=True)
    c2 = {k: check_length(miss, k) for k in PREDS}

    print("confound check 3: is this just burial...", flush=True)
    c3 = check_burial(built, index, bg, gp, rows, thr)

    # ---------------- the sweep
    pts = grid_points(a.grid)
    print(f"sweeping {len(pts)} grid points...", flush=True)
    sweep_rows = []
    for n, p in enumerate(pts, 1):
        sc, _ = make_scores(built, index, bg, p, rows)
        sc["physics_only"] = phys
        pr = pair_table(rows, thr, sc, missense_only=True)
        rec = {**p, "n_pairs": len(pr)}
        for k in ("cons_entropy", "cons_jsd", "cons_substlogodds"):
            m = mean_mcc(pr, k)
            rec[k] = m["mean_mcc"]
            rec[f"{k}_n"] = m["n_pairs"]
            # Physics on EXACTLY the pairs where this estimator is defined. Without
            # this column a grid point can be quoted against +0.091 while being
            # computed on a different, better-powered subset of pairs - which is the
            # YAP1 trap (D-308) with the constants moved instead of the gene.
            same = common_pairs(pr, [k, "physics_only"])
            rec[f"physics_on_{k}_pairs"] = mean_mcc(same, "physics_only")["mean_mcc"]
            rec[f"{k}_on_same"] = mean_mcc(same, k)["mean_mcc"]
            rec[f"{k}_n_same"] = len(same)
        cov = [p_["cons_substlogodds_coverage"] for p_ in pr
               if "cons_substlogodds_coverage" in p_]
        rec["mean_coverage_substlogodds"] = (
            round(statistics.fmean(cov), 4) if cov else None)
        sweep_rows.append(rec)
        if n % 100 == 0 or n == len(pts):
            print(f"  {n}/{len(pts)}", flush=True)

    # ---------------- gate sweep, because the gate is itself a constant (D-038)
    gate_sweep = []
    for mf, mt in ((2, 10), (3, 15), (5, 20), (8, 30), (10, 40), (15, 60)):
        pr = pair_table(rows, thr, scores, missense_only=True,
                        min_fatal=mf, min_total=mt)
        gate_sweep.append({"gate": f"fatal>={mf},total>={mt}", "n_pairs": len(pr),
                           **{k: mean_mcc(pr, k)["mean_mcc"] for k in PREDS}})

    print("does it add anything, and the continuous second measure...", flush=True)
    c4 = combo_and_continuous(rows, thr, scores)

    out = {"headline": headline, "second_measures": c4,
           "confound_1_variant_type": c1,
           "confound_2_protein_length": c2, "confound_3_burial": c3,
           "gate_sweep": gate_sweep, "sweep": sweep_rows,
           "per_pair_missense": miss,
           "alignment_meta": align_meta,
           "defaults_registered_before_scoring": DEFAULTS,
           "sweep_axes": SWEEP}
    with open(os.path.join(a.out, "Q3-scoring.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    # ---------------- the per-row CSV
    # the whole grid as a table, because 1,280 rows belong in a CSV not in prose
    if sweep_rows:
        gcsv = os.path.join(a.out, "Q3-sweep_grid.csv")
        cols = list(sweep_rows[0].keys())
        with open(gcsv, "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=cols)
            wr.writeheader()
            for r in sweep_rows:
                wr.writerow(r)
        print(f"wrote {gcsv} ({len(sweep_rows)} grid points)", flush=True)

    csvpath = os.path.join(a.out, "Q3-conservation_score.csv")
    B = built[gp["identity_threshold"]]
    NS = built[1.01]        # every sequence one vote: neff == species count
    seen = set()
    with open(csvpath, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["gene", "position", "canonical_position", "ref_aa", "alt_aa",
                     "entropy_rw", "jsd", "subst_logodds", "n_eff", "gap_frac",
                     "depth_ok", "n_species_in_column", "depth_ok_species",
                     "n_seqs_in_alignment", "is_stop_gain"])
        for i, r in enumerate(rows):
            key = (r["gene"], r["position"], r["ref_aa"], r["alt_aa"])
            if key in seen:
                continue
            seen.add(key)
            k = index.get((r["gene"], int(r["position"])))
            ne = round(float(B["neff"][k]), 3) if k is not None else ""
            gf = round(float(B["gapfrac"][k]), 4) if k is not None else ""
            ok = (k is not None and B["neff"][k] >= gp["neff_floor"]
                  and B["gapfrac"][k] <= gp["gap_cut"])
            def q(v):
                return "" if v is None or (isinstance(v, float) and math.isnan(v)) \
                    else round(float(v), 5)
            # n_species_in_column is the UNWEIGHTED count of orthologues carrying a
            # residue here (one-to-one orthologues, so one row per species). It is
            # the depth measure the sweep showed is nearly free of the column's own
            # conservation: rho with unweighted entropy is -0.170 across 47 genes,
            # against +0.885 for the reweighted Neff. depth_ok_species uses it.
            nsp = (round(float(NS["neff"][k]), 1) if k is not None else "")
            ok_sp = (k is not None and NS["neff"][k] >= 20)
            wr.writerow([r["gene"], r["position"], r["canonical_position"],
                         r["ref_aa"], r["alt_aa"], q(ent[i]), q(jsd[i]), q(slo[i]),
                         ne, gf, ok, nsp, ok_sp,
                         nseq.get(r["gene"], 0), r["is_stop_gain"]])
    print(f"wrote {csvpath} ({len(seen)} distinct changes)", flush=True)
    print(json.dumps({"headline_missense": headline["missense_only"],
                      "n_pairs": len(miss)}, indent=1))
    return out


# ------------------------------------------------- comparisons added after the
# first run, because the first run compared means over DIFFERENT pair sets

def common_pairs(pairs, names):
    """A mean MCC over 105 pairs and a mean over 123 pairs are not comparable:
    the pairs that drop out are the ones where a predictor was constant, which is
    not a random subset. Restricts every predictor to the pairs where ALL of them
    are defined, and reports that set's size."""
    keep = []
    for p in pairs:
        if all(p["scores"].get(n) and p["scores"][n]["mcc"] is not None
               for n in names):
            keep.append(p)
    return keep


def ranks(v):
    n = len(v)
    order = sorted(range(n), key=lambda i: v[i])
    r = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def combo_and_continuous(rows, thr, scores, base="physics_only",
                         min_fatal=MIN_FATAL, min_total=MIN_TOTAL):
    """Two questions the binary headline cannot answer.

    (1) DOES CONSERVATION ADD ANYTHING TO PHYSICS? Scoring each separately only
    says which is stronger. The within-pair RANK SUM of the two is scale-free, so
    it needs no fitted weight and nothing is learned from the labels; if the sum
    beats physics alone on the same pairs, the two carry different information.

    (2) THE CONTINUOUS TASK. D-045 measured that a near-zero log fold change is
    ambiguous between 'tolerated' and 'never edited', at an editing-failure rate
    of roughly a third, and D-030 measured that two guides disagree on the BINARY
    label 11.5% of the time against a 15% fatal base rate, so near the cut the
    binary label is close to a coin flip. A binary MCC near zero is therefore the
    measure most damaged by the assay's known defect. Spearman correlation against
    the continuous log fold change uses the strong negatives, which D-045 says are
    the informative half. Sign is flipped so that POSITIVE means agreement: the
    score rises as the fold change falls."""
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        if r["is_stop_gain"] == "True":
            continue
        groups[(r["gene"], r["editor"], r["cell_line"])].append(i)
    cons_names = [k for k in scores if k != base]
    combo = {k: [] for k in cons_names}
    base_on_same = {k: [] for k in cons_names}
    cont = {k: [] for k in list(scores)}
    n_pairs_cont = 0
    for (gene, ed, cl), idx in sorted(groups.items()):
        t = thr.get((ed, cl))
        if not t or len(idx) < min_total:
            continue
        cut = t["threshold_lfc"]
        truth = [(fnum(rows[i], "lfc_mean") or 0) < cut for i in idx]
        if sum(truth) < min_fatal or sum(truth) == len(truth):
            continue
        lfc = [fnum(rows[i], "lfc_mean") for i in idx]
        if all(x is not None for x in lfc):
            n_pairs_cont += 1
            # Collected for ALL predictors or for none, so that the continuous
            # means are over one pair set. Mixing pair sets is the error the
            # binary comparison already made once.
            this = {}
            for k, vec in scores.items():
                v = [vec[i] for i in idx]
                fin = [x for x in v if not math.isnan(x)]
                if len(fin) < 3 or len(set(fin)) < 2:
                    this = None
                    break
                fill = statistics.median(fin)
                v = [fill if math.isnan(x) else x for x in v]
                r_ = spearman(v, lfc)
                if r_ is None:
                    this = None
                    break
                this[k] = -r_
            if this:
                for k, val in this.items():
                    cont[k].append(val)
        bvec = [scores[base][i] for i in idx]
        if len(set(bvec)) < 2:
            continue
        rb = ranks(bvec)
        eb = evaluate(bvec, truth)
        for k in cons_names:
            v = [scores[k][i] for i in idx]
            fin = [x for x in v if not math.isnan(x)]
            if len(fin) < 3 or len(set(fin)) < 2:
                continue
            fill = statistics.median(fin)
            v = [fill if math.isnan(x) else x for x in v]
            rc = ranks(v)
            ec = evaluate([x + y for x, y in zip(rb, rc)], truth)
            if ec and ec["mcc"] is not None and eb and eb["mcc"] is not None:
                combo[k].append(ec["mcc"])
                base_on_same[k].append(eb["mcc"])
    out = {"combination_rank_sum_with_physics": {}, "continuous_spearman": {}}
    for k in cons_names:
        if not combo[k]:
            out["combination_rank_sum_with_physics"][k] = None
            continue
        out["combination_rank_sum_with_physics"][k] = {
            "n_pairs": len(combo[k]),
            "mean_mcc_physics_plus_this": round(statistics.fmean(combo[k]), 4),
            "mean_mcc_physics_alone_same_pairs": round(
                statistics.fmean(base_on_same[k]), 4),
            "delta": round(statistics.fmean(combo[k])
                           - statistics.fmean(base_on_same[k]), 4),
            "n_pairs_improved": sum(1 for x, y in zip(combo[k], base_on_same[k])
                                    if x > y),
            "n_pairs_worsened": sum(1 for x, y in zip(combo[k], base_on_same[k])
                                    if x < y),
        }
    for k, v in cont.items():
        out["continuous_spearman"][k] = ({
            "mean_rho_sign_corrected": round(statistics.fmean(v), 4),
            "median": round(statistics.median(v), 4), "n_pairs": len(v),
            "n_pairs_positive": sum(1 for x in v if x > 0)} if v else None)
    out["continuous_spearman"]["_n_pairs_considered"] = n_pairs_cont
    out["continuous_spearman"]["_ceiling_note"] = (
        "D-030 implies a continuous ceiling of about 0.797 pooled from a "
        "single-guide reliability of +0.636; that is a DIFFERENT QUANTITY from the "
        "binary +0.441 and the two must never be set side by side")
    return out


if __name__ == "__main__":
    main()
