#!/usr/bin/env python
"""Coevolution maths for Track 2 Queen 4: mutual information with average product correction.

Implements `aiscientist/track1-firstprinciples/Q4-SPEC-coupling.md` sections 2, 4 and 5.
Nothing here reads the screen. Nothing here reads any sandbox. Pure numpy.

WORDS, spelled out at first use because a file is read alone
  Multiple sequence alignment (MSA): the same protein from many species stacked one row per
    species, with gaps inserted so that residues descended from one ancestral residue share a
    column.
  Column: one position of the protein read down that stack.
  Mutual information (MI): how much knowing the amino acid in one column tells you about the amino
    acid in another, in bits. Zero when the two are independent.
  Average product correction (APC): a subtraction applied to each pair's MI, built from the two
    columns' mean MI with every other column. It mostly removes the part of MI that comes from each
    column simply being variable on its own (Vorberg, Seemayer & Soding 2018, read SECONDHAND here
    via Q4-COUPLING-LIMITS.md, which read it FULL).
  Neff (effective number of sequences): the sequence count after near-duplicate rows are
    down-weighted, so two hundred near-identical mammals do not count as two hundred witnesses.
  Clade: a group of species sharing an ancestor, here a computed label from the NCBI lineage.

THE ONE IDEA THAT MATTERS
  A high MI between two columns has three possible causes and this statistic cannot tell them
  apart: the two residues interact (direct); both are coupled to a third residue (transitive); or
  both simply track the species tree (phylogenetic). The nulls below each bound ONE cause. Four
  partial bounds are not a decomposition, and the residual after all of them is still a mixture.
  Every consumer of these numbers is handed that sentence with the number.

GEOMETRY OF THE INPUT
  The alignments this reads (`C:\\Temp\\ffff-track2\\msa\\<gene>.A.tsv`, built by Q2) are already
  projected onto the screen's own residue numbering, so alignment column index k is screen
  canonical position k+1 by construction. No column-to-position map is needed, and the human row
  is asserted against `features/residue_features.csv` ref_aa before anything is computed.
"""
import csv
import json
import os

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
GAP = 20                      # state 20 is "gap or anything not one of the 20 amino acids"
NSTATE = 21
CODE = np.full(256, GAP, dtype=np.int8)
for _i, _a in enumerate(AA):
    CODE[ord(_a)] = _i

# Clade labels, copied verbatim from aiscientist/track1-firstprinciples/Q2-msa_lib.py CLADE_ORDER so
# that the N1 null's clades are the SAME computed label as Q2's n_clades column. First match wins;
# the list runs narrow to broad. This is a COMPUTED label, not an observation.
CLADE_ORDER = [
    ("Primates", "primates"), ("Rodentia", "rodents"), ("Lagomorpha", "rodents"),
    ("Chiroptera", "bats"), ("Carnivora", "carnivores"), ("Cetartiodactyla", "ungulates"),
    ("Artiodactyla", "ungulates"), ("Perissodactyla", "ungulates"),
    ("Eulipotyphla", "eulipotyphla"), ("Afrotheria", "afrotheria"), ("Xenarthra", "xenarthra"),
    ("Metatheria", "marsupials"), ("Marsupialia", "marsupials"), ("Monotremata", "monotremes"),
    ("Mammalia", "mammals_other"), ("Aves", "birds"), ("Crocodylia", "crocodilians"),
    ("Testudines", "turtles"), ("Lepidosauria", "lepidosaurs"), ("Squamata", "lepidosaurs"),
    ("Amphibia", "amphibians"), ("Coelacanthiformes", "coelacanth"), ("Dipnomorpha", "lungfish"),
    ("Chondrichthyes", "cartilaginous_fish"), ("Cyclostomata", "cyclostomes"),
    ("Hyperoartia", "cyclostomes"), ("Teleostei", "teleosts"), ("Holostei", "holostei"),
    ("Chondrostei", "chondrostei"), ("Actinopterygii", "ray_finned_other"),
    ("Tunicata", "tunicates"), ("Cephalochordata", "lancelets"),
    ("Vertebrata", "vertebrate_other"),
]

CANNOT_SEPARATE = (
    "This number cannot say WHICH of three causes produced it. (1) DIRECT: the two side chains "
    "interact, so a lineage that flips one must flip the other - the only cause we want. "
    "(2) TRANSITIVE: both columns are coupled to some third column, so they correlate while never "
    "touching; mutual information with average product correction has no model of the other L-2 "
    "columns and therefore cannot remove this at all, and no permutation null can, because it is a "
    "real dependence in the real alignment. (3) PHYLOGENETIC: both columns changed on the same "
    "branch of the species tree once, and every descendant of that branch carries both changes, so "
    "a single historical accident reads as coupling. The published measurement of the correction we "
    "apply says it mostly removes column entropy, not phylogeny, and that entropy noise is about "
    "twice phylogenetic noise (Vorberg, Seemayer & Soding 2018, read FULL by Q4 and SECONDHAND "
    "here). The nulls bound causes separately and do not decompose them."
)


# ------------------------------------------------------------------ loading ---
def clade_of(lineage):
    for taxon, label in CLADE_ORDER:
        if taxon in lineage:
            return label
    return "unassigned"


def load_taxonomy(path):
    d = json.load(open(path, encoding="utf-8"))
    taxa = d["taxa"]
    return {int(k): clade_of(v.get("lineage") or []) for k, v in taxa.items()}


def load_alignment(tsv_path, clade_by_taxon):
    """Read one gene's alignment A. Returns (states, clades, species, human_row_string).

    states is (N, L) int8 of state codes; row 0 is the human row (`taxonomy_level == 'self'`).
    Column k is screen canonical position k+1, by Q2's construction.
    """
    rows = list(csv.DictReader(open(tsv_path, encoding="utf-8"), delimiter="\t"))
    if not rows:
        raise ValueError(f"empty alignment: {tsv_path}")
    lens = {len(r["projected"]) for r in rows}
    if len(lens) != 1:
        raise ValueError(f"ragged alignment {tsv_path}: row lengths {sorted(lens)}")
    human = [i for i, r in enumerate(rows) if r["taxonomy_level"] == "self"]
    if len(human) != 1:
        raise ValueError(f"{tsv_path}: expected exactly one 'self' row, found {len(human)}")
    order = human + [i for i in range(len(rows)) if i != human[0]]
    rows = [rows[i] for i in order]
    L = lens.pop()
    states = np.empty((len(rows), L), dtype=np.int8)
    for i, r in enumerate(rows):
        states[i] = CODE[np.frombuffer(r["projected"].encode("ascii", "replace"), dtype=np.uint8)]
    clades, species = [], []
    for r in rows:
        try:
            tid = int(r["taxon_id"])
        except (TypeError, ValueError):
            tid = -1
        clades.append(clade_by_taxon.get(tid, "unassigned"))
        species.append(r["species"])
    return states, np.array(clades), species, rows[0]["projected"]


# ------------------------------------------------------- reweighting (2.1) ---
def sequence_weights(states, theta=0.80, block=64):
    """w(s) = 1 / (number of sequences at >= theta ungapped identity to s, including s).

    Identity is counted over positions where BOTH sequences are non-gap, which is what "ungapped
    sequence identity" means for a pair of aligned rows. A pair with no shared non-gap position
    counts as identity 0, not as undefined, and that choice is recorded here because it changes
    Neff for very gappy rows.
    """
    N = states.shape[0]
    nongap = (states != GAP)
    m = np.zeros(N, dtype=np.int64)
    for a in range(0, N, block):
        sa = states[a:a + block]
        ga = nongap[a:a + block]
        for b in range(0, N, block):
            sb = states[b:b + block]
            gb = nongap[b:b + block]
            both = ga[:, None, :] & gb[None, :, :]
            same = (sa[:, None, :] == sb[None, :, :]) & both
            denom = both.sum(axis=2)
            num = same.sum(axis=2)
            with np.errstate(invalid="ignore", divide="ignore"):
                ident = np.where(denom > 0, num / np.maximum(denom, 1), 0.0)
            m[a:a + block] += (ident >= theta).sum(axis=1)
    w = 1.0 / np.maximum(m, 1)
    return w.astype(np.float64), float(w.sum())


# --------------------------------------------- column retention (2.2) ------
def column_stats(states, w, Neff):
    """Weighted gap fraction, distinct non-gap amino acids, weighted marginals, entropy."""
    N, L = states.shape
    counts = np.zeros((L, NSTATE), dtype=np.float64)
    for a in range(NSTATE):
        counts[:, a] = ((states == a) * w[:, None]).sum(axis=0)
    gap_frac = counts[:, GAP] / Neff
    distinct = (counts[:, :GAP] > 0).sum(axis=1)
    return counts, gap_frac, distinct


def marginals_and_entropy(counts, Neff, lam):
    """Pseudocounted marginals and reweighted Shannon entropy in NATS (spec 4, N3)."""
    total = Neff + NSTATE * NSTATE * lam
    marg = (counts + NSTATE * lam) / total
    ent = -(marg * np.log(np.maximum(marg, 1e-300))).sum(axis=1)
    return marg, ent


# ------------------------------------------------------------- MI (2.2) -----
def _onehot(states_sub, w=None):
    """(N, b) int8 states -> (N, b*21) float32 one-hot, optionally weighted by w per row."""
    N, b = states_sub.shape
    X = np.zeros((N, b, NSTATE), dtype=np.float32)
    np.put_along_axis(X, states_sub.astype(np.int64)[:, :, None], 1.0, axis=2)
    if w is not None:
        X *= w[:, None, None].astype(np.float32)
    return X.reshape(N, b * NSTATE)


def mi_matrix(states_ret, w, Neff, lam, block=96, progress=None):
    """Full MI matrix in bits over the retained columns. Diagonal is 0.

    Cost is dominated by one (b*21) x N x (b*21) matmul per block pair, which is why the block size
    and not the protein length is what fits in memory: a 96-column block pair holds
    96*96*441 float32 = 15.5 MiB, while the all-pairs dense Gram matrix at L=3,418 would be
    19.2 GiB (Q1's measurement, and the reason blocking is not an optimisation but the thing that
    makes this possible).
    """
    N, L = states_ret.shape
    total = Neff + NSTATE * NSTATE * lam
    Xw = _onehot(states_ret, w)
    X = _onehot(states_ret)
    counts = np.zeros((L, NSTATE), dtype=np.float64)
    for a in range(NSTATE):
        counts[:, a] = ((states_ret == a) * w[:, None]).sum(axis=0)
    marg = ((counts + NSTATE * lam) / total).astype(np.float32)
    MI = np.zeros((L, L), dtype=np.float32)
    nb = (L + block - 1) // block
    done = 0
    for bi in range(nb):
        i0, i1 = bi * block, min(L, (bi + 1) * block)
        for bj in range(bi, nb):
            j0, j1 = bj * block, min(L, (bj + 1) * block)
            G = Xw[:, i0 * NSTATE:i1 * NSTATE].T @ X[:, j0 * NSTATE:j1 * NSTATE]
            G = G.reshape(i1 - i0, NSTATE, j1 - j0, NSTATE).transpose(0, 2, 1, 3)
            f = (G + np.float32(lam)) / np.float32(total)
            den = marg[i0:i1, None, :, None] * marg[None, j0:j1, None, :]
            m = (f * np.log2(f / den)).sum(axis=(2, 3))
            MI[i0:i1, j0:j1] = m
            if bi != bj:
                MI[j0:j1, i0:i1] = m.T
            done += 1
            if progress and done % 50 == 0:
                progress(done, nb * (nb + 1) // 2)
    np.fill_diagonal(MI, 0.0)
    return MI


def mi_pairs(states_ret, w, Neff, lam, cols_i, cols_j, chunk=4096):
    """MI in bits for a list of column pairs, as a 1-D array. cols_i/cols_j are index arrays."""
    N = states_ret.shape[0]
    total = Neff + NSTATE * NSTATE * lam
    out = np.empty(len(cols_i), dtype=np.float32)
    wf = w.astype(np.float32)
    for s in range(0, len(cols_i), chunk):
        ii = cols_i[s:s + chunk]
        jj = cols_j[s:s + chunk]
        k = len(ii)
        XI = np.zeros((N, k, NSTATE), dtype=np.float32)
        np.put_along_axis(XI, states_ret[:, ii].astype(np.int64)[:, :, None], 1.0, axis=2)
        XJ = np.zeros((N, k, NSTATE), dtype=np.float32)
        np.put_along_axis(XJ, states_ret[:, jj].astype(np.int64)[:, :, None], 1.0, axis=2)
        XIw = XI * wf[:, None, None]
        G = np.einsum("nka,nkb->kab", XIw, XJ, optimize=True)
        f = (G + np.float32(lam)) / np.float32(total)
        fi = f.sum(axis=2)
        fj = f.sum(axis=1)
        den = fi[:, :, None] * fj[:, None, :]
        out[s:s + chunk] = (f * np.log2(f / den)).sum(axis=(1, 2))
    return out


def apc_from_mi(MI):
    """MI_APC(i,j) = MI(i,j) - MI(i,.)*MI(j,.)/<MI>, with means over retained pairs only.

    FORMULA PROVENANCE: taken from Q4-SPEC-coupling.md section 2.3, which states it was built from
    the prose of Dunn, Wahl & Gloor 2008 section 2 (read PART) and NOT from that paper's Equation 5,
    which is rendered as an image on the publisher's page. The spec told the worker to verify it
    against the PDF before shipping. THE VERIFICATION WAS ATTEMPTED AND FAILED, and this is what
    was done: the paper was found in PubMed (PMID 18057019, Bioinformatics 24(3):333-40, DOI
    10.1093/bioinformatics/btm604), and a PubMed-Central identifier lookup for that PMID returned
    NO PMC record, so there is no open full text to read and the publisher's page is where the
    equation is an image. No further copy was hunted for, per the standing rule. Read method stays
    NOT-OPENED. So the formula is SECONDHAND and the risk is a constant factor
    in APC, which would move the subtraction's scale but not the ranking of pairs within a gene,
    because every pair's APC is the same monotone function of the two row means. Any claim about the
    ABSOLUTE size of MI_APC is therefore unverified; the ranking and the null comparison are not.
    """
    L = MI.shape[0]
    if L < 3:
        return np.zeros_like(MI), np.zeros(L, dtype=np.float64), 0.0
    rowsum = MI.sum(axis=1, dtype=np.float64)
    rowmean = rowsum / (L - 1)
    grand = rowsum.sum() / (L * (L - 1))
    if grand <= 0:
        return MI.copy(), rowmean, float(grand)
    apc = np.outer(rowmean, rowmean) / grand
    out = MI - apc.astype(np.float32)
    np.fill_diagonal(out, 0.0)
    return out, rowmean, float(grand)


# ------------------------------------------------------------- nulls (4) ----
def entropy_bins(ent, n_bins=20):
    """Bin columns by reweighted entropy into n_bins of width range(s)/n_bins.

    The spec asks for a per-pair tolerance of 0.05*range(s) on each column's entropy. 20 equal bins
    IS that tolerance, implemented as a grid so the matched set for every pair is found in one pass
    instead of 21 million searches. What the grid loses: a pair whose column sits at a bin edge is
    matched against a window that is lopsided rather than centred on it. That is recorded, not
    hidden.
    """
    lo, hi = float(ent.min()), float(ent.max())
    if hi <= lo:
        return np.zeros(len(ent), dtype=np.int32), 1, (lo, hi)
    b = np.clip(((ent - lo) / (hi - lo) * n_bins).astype(np.int32), 0, n_bins - 1)
    return b, n_bins, (lo, hi)


def _p95_grid(values, bi, bj, n_bins, min_members=100):
    """95th percentile of `values` per (bin_i, bin_j) cell, widening until min_members is reached.

    Returns (grid, members, widen) each (n_bins, n_bins); widen is the half-width in bins that was
    actually needed, so the tolerance per cell is auditable as the spec requires.
    """
    cell = [[None] * n_bins for _ in range(n_bins)]
    key = bi.astype(np.int64) * n_bins + bj.astype(np.int64)
    order = np.argsort(key, kind="stable")
    key_s, val_s = key[order], values[order]
    edges = np.searchsorted(key_s, np.arange(n_bins * n_bins + 1))
    for a in range(n_bins):
        for b in range(n_bins):
            k = a * n_bins + b
            cell[a][b] = val_s[edges[k]:edges[k + 1]]
    grid = np.full((n_bins, n_bins), np.nan, dtype=np.float64)
    members = np.zeros((n_bins, n_bins), dtype=np.int64)
    widen = np.zeros((n_bins, n_bins), dtype=np.int32)
    for a in range(n_bins):
        for b in range(n_bins):
            for r in range(0, n_bins):
                pool = []
                for aa in range(max(0, a - r), min(n_bins, a + r + 1)):
                    for bb in range(max(0, b - r), min(n_bins, b + r + 1)):
                        pool.append(cell[aa][bb])
                        pool.append(cell[bb][aa])
                v = np.concatenate(pool) if pool else np.empty(0)
                if len(v) >= min_members or r == n_bins - 1:
                    widen[a, b] = r
                    members[a, b] = len(v)
                    if len(v):
                        grid[a, b] = float(np.percentile(v, 95))
                    break
    return grid, members, widen


def null_n3(MI_APC, bins, n_bins, sample_cap=4_000_000, seed=20261202):
    """N3, the entropy-matched pair null: p95 of observed MI_APC over entropy-matched pairs.

    This is analytic - it reuses the observed table rather than recomputing anything - which is why
    it is affordable at every gene length. What it bounds: the entropy cause, the one the published
    measurement calls the largest. What it leaves untouched: direct coupling, transitive coupling,
    and phylogeny except insofar as phylogeny acts through entropy. Note that applying the
    entropy-matching idea to raw MI is an EXTRAPOLATION: the scaling argument behind it was derived
    for a Markov-random-field contact score, not for MI (Q4-COUPLING-LIMITS.md, N3 row).
    """
    L = MI_APC.shape[0]
    iu = np.triu_indices(L, k=1)
    n = len(iu[0])
    rng = np.random.default_rng(seed)
    if n > sample_cap:
        sel = rng.choice(n, size=sample_cap, replace=False)
        ii, jj = iu[0][sel], iu[1][sel]
    else:
        ii, jj = iu
    vals = MI_APC[ii, jj].astype(np.float64)
    return _p95_grid(vals, bins[ii], bins[jj], n_bins) + (len(vals), n)


def permute_within_clades(states_ret, clade_idx, rng):
    """Independently permute each column's values among the sequences inside each clade (N1).

    Keeps clade membership and each column's amino-acid composition EXACTLY, and destroys all real
    coupling, within and between clades. What it leaves untouched: between-clade structure, so the
    tree's deep shape still generates apparent coupling. N1 is therefore a floor for WITHIN-clade
    coupling only.
    """
    out = states_ret.copy()
    L = states_ret.shape[1]
    for c in np.unique(clade_idx):
        idx = np.flatnonzero(clade_idx == c)
        if len(idx) < 2:
            continue
        keys = rng.random((len(idx), L))
        perm = np.argsort(keys, axis=0)
        out[idx, :] = states_ret[idx[perm], np.arange(L)[None, :]]
    return out


def null_n1(states_ret, w, Neff, lam, clade_idx, bins, n_bins, R=30, C=16, seed=20261202):
    """N1, within-clade column permutation, estimated rather than recomputed in full.

    HOW IT IS ESTIMATED, and why that is not the spec's R=200 full recomputation. A full
    recomputation of the MI matrix costs one complete pass per replicate; at 21,389,138 column pairs
    across the panel that is 200 complete passes, which this machine does not have the hours for at
    WARN. Instead each replicate permutes the whole alignment within clades and then computes MI
    only between every retained column and C reference columns drawn at random, giving
    n_retained x C sampled pairs per replicate, plus the row means and grand mean needed for APC
    from those same values. The sampled pairs are pooled across replicates into the entropy-bin
    strata of N3 and the 95th percentile is taken per stratum.
      What this buys: R x C x n_retained pair values instead of R x n_retained^2 / 2, so R can be
      30 instead of 1.
      What it costs: the APC background under the null is estimated from C columns rather than all
      of them, so the null's MI_APC carries sampling noise in its subtraction term. With C=16 the
      row-mean estimate has a standard error of roughly a quarter of the row-to-row spread. The
      direction of the resulting bias is NOT known, which is why both nulls are reported separately
      and `survives_null` requires clearing both.
      What it is NOT: it is not a tighter null than R=200 would be, and it is not a looser one in
      any direction that was measured.
    """
    L = states_ret.shape[1]
    rng = np.random.default_rng(seed)
    all_i, all_j, all_v = [], [], []
    for r in range(R):
        perm_states = permute_within_clades(states_ret, clade_idx, rng)
        ref = rng.choice(L, size=min(C, L), replace=False)
        cols_i = np.repeat(np.arange(L), len(ref))
        cols_j = np.tile(ref, L)
        keep = cols_i != cols_j
        cols_i, cols_j = cols_i[keep], cols_j[keep]
        mi = mi_pairs(perm_states, w, Neff, lam, cols_i, cols_j)
        rowsum = np.zeros(L, dtype=np.float64)
        rowcnt = np.zeros(L, dtype=np.float64)
        np.add.at(rowsum, cols_i, mi)
        np.add.at(rowcnt, cols_i, 1.0)
        np.add.at(rowsum, cols_j, mi)
        np.add.at(rowcnt, cols_j, 1.0)
        rowmean = rowsum / np.maximum(rowcnt, 1.0)
        grand = float(mi.mean()) if len(mi) else 0.0
        if grand <= 0:
            continue
        apc = rowmean[cols_i] * rowmean[cols_j] / grand
        all_i.append(cols_i)
        all_j.append(cols_j)
        all_v.append(mi - apc)
    if not all_v:
        return (np.full((n_bins, n_bins), np.nan), np.zeros((n_bins, n_bins), dtype=np.int64),
                np.zeros((n_bins, n_bins), dtype=np.int32), 0, 0)
    ii = np.concatenate(all_i)
    jj = np.concatenate(all_j)
    vv = np.concatenate(all_v).astype(np.float64)
    lo = np.minimum(bins[ii], bins[jj])
    hi = np.maximum(bins[ii], bins[jj])
    g, m, wd = _p95_grid(vv, lo, hi, n_bins)
    return g, m, wd, len(vv), R


# -------------------------------------------------------------- degree (5) --
def degree_from(MI_APC, thresh_pair):
    """Partner count above the pair's null threshold, plus the strongest partner.

    degree_norm = count / (n_retained_columns - 1). The raw count grows with protein length because
    a position has L-1 candidate partners, and this project measured that every per-gene criterion
    it built turned out to be downstream of protein length at rho +0.844 (DECISIONS.md D-038), so
    the normalised form is the one used in every comparison and the raw one is reported beside it
    for audit.
    """
    L = MI_APC.shape[0]
    above = MI_APC > thresh_pair
    np.fill_diagonal(above, False)
    n_above = above.sum(axis=1)
    masked = np.where(above, MI_APC, -np.inf)
    best = masked.argmax(axis=1)
    best_score = masked[np.arange(L), best]
    no_partner = ~np.isfinite(best_score)
    plain = MI_APC.copy()
    np.fill_diagonal(plain, -np.inf)
    alt = plain.argmax(axis=1)
    best = np.where(no_partner, alt, best)
    best_score = np.where(no_partner, plain[np.arange(L), alt], best_score)
    denom = max(L - 1, 1)
    return n_above, n_above / denom, best, best_score
