#!/usr/bin/env python
"""Build the coevolution tables for Track 2 Queen 4. Arm A (mutual information + APC) over all genes.

    python -P aiscientist/track2-evolutionary/coupling_build.py --gate species
    python -P aiscientist/track2-evolutionary/coupling_build.py --gate neff --genes BAX,MCL1

Implements Q4-SPEC-coupling.md sections 1, 2, 4, 5 and 6. It does NOT touch the screen's labels:
the only screen-derived input is `features/reference_sequences.json`, the amino-acid sequence the
screen's positions count along, used for the off-by-one assertion of section 9. Labels enter only
in `coupling_score.py`.

ARM B (pseudolikelihood direct coupling analysis) IS NOT BUILT HERE, and that is a specified
outcome, not a failure. Q1's runtime probe records `pseudolikelihood-dca` as **unavailable**
(`aiscientist/track2-evolutionary/runtime/runnable.json`: ran to L=800 at a 6.90 GiB peak, killed
between 800 and 1,600), and Q4-SPEC-coupling.md section 1 precondition 3 says that in that case
Arm A only is built with `dca_score_or_null` empty everywhere. Independently, the spec's own
window gate requires the window's median effective sequence count to be at least 250, and Q2's
measured Pfam-alignment depth has a median effective sequence count of 46.2 over 13,603 annotated
positions with a maximum of 403, so the gate fails for the median window on depth as well as on
runtime. `coupling_skipped.py` counts exactly how many of the 131 windows pass each criterion
rather than asserting the skip.

THE TWO GATES, and why there are two
  The spec says to drop any column with `depth_ok == False` in Q2's `alignment_depth.csv`. Measured
  over the panel, that gate retains 8,184 of 31,272 positions (26.2%) and leaves 37 of 47 genes with
  ZERO retained columns, including every short conserved protein. Q3 measured why: Q2's `n_eff` is
  an effective-sequence count after near-duplicate down-weighting, it correlates +0.8852 with an
  independent conservation measure and only +0.1519 with protein length, so a floor on it deletes
  the most conserved proteins from scoring (Q3-WHERE-THE-FILES-ARE.md item 2, read FULL). So both
  gates are run and both are reported:
    gate=neff     depth_ok == True              - the gate the spec names. Primary.
    gate=species  n_seqs >= 20 and gap <= 0.50  - the gate Q3 recommends. Sensitivity arm.
  Neither is chosen by a score. Both numbers ship.
"""
import argparse
import csv
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import coupling_lib as cl  # noqa: E402

MSA_DIR = r"C:\Temp\ffff-track2\msa"
TAXONOMY = r"C:\Temp\ffff-track2\raw\taxonomy\_taxonomy.json"
OUT_DIR = r"C:\Temp\ffff-track2\coupling"
DEPTH_CSV = os.path.join(HERE, "alignment_depth.csv")
REFSEQ = os.path.join(ROOT, "features", "reference_sequences.json")
GUARD = r"D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1"

# The three target proteins of the TEST box ffff-proto5, read from its PUBLIC sandbox.json
# held_out keys. Its private/ was not read. Every number is reported for the other 44 genes
# (validation-equivalent) and for these three separately, exactly once.
TEST_BOX_GENES = ("BRCA1", "HNRNPU", "MED12")


def guard():
    """Return (verdict, line). Never raises; a guard that cannot run is reported, not ignored."""
    try:
        p = subprocess.run(["powershell", "-NoProfile", "-File", GUARD],
                           capture_output=True, text=True, timeout=120)
        line = (p.stdout or "").strip().splitlines()
        line = line[0] if line else ""
        return line.split()[0] if line else "UNKNOWN", line
    except Exception as e:                                  # noqa: BLE001
        return "UNKNOWN", f"guard did not run: {e!r}"


def load_depth():
    """(gene, canonical_position) -> dict for source A."""
    d = {}
    with open(DEPTH_CSV, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["source"] != "A" or not r["canonical_position"].strip():
                continue
            d[(r["gene"], int(r["canonical_position"]))] = r
    return d


def retained_mask(gene, L, depth, gate, gap_frac, distinct):
    """Column retention, all three exclusion counts reported (spec 2.2)."""
    keep = np.ones(L, dtype=bool)
    n_gap = n_inv = n_depth = n_nodepth = 0
    for k in range(L):
        pos = k + 1
        if gap_frac[k] > 0.50:
            keep[k] = False
            n_gap += 1
            continue
        if distinct[k] < 2:
            keep[k] = False
            n_inv += 1
            continue
        row = depth.get((gene, pos))
        if row is None:
            keep[k] = False
            n_nodepth += 1
            continue
        if gate == "neff":
            ok = row["depth_ok"].strip().lower() == "true"
        else:
            try:
                ok = float(row["n_seqs"]) >= 20.0
            except ValueError:
                ok = False
        if not ok:
            keep[k] = False
            n_depth += 1
    return keep, {"excluded_gap_frac_over_0.50": n_gap,
                  "excluded_invariant_fewer_than_2_aa": n_inv,
                  "excluded_by_depth_gate": n_depth,
                  "excluded_no_depth_row": n_nodepth}


def run_gene(gene, gate, depth, refseq, theta, R, C, n_bins, seed, sample_frac, rng_seed):
    t0 = time.time()
    tsv = os.path.join(MSA_DIR, f"{gene}.A.tsv")
    if not os.path.exists(tsv):
        return None, {"gene": gene, "source": "A", "window": "", "reason": "no alignment A file"}
    clade_by_taxon = cl.load_taxonomy(TAXONOMY)
    states, clades, species, human = cl.load_alignment(tsv, clade_by_taxon)
    N, L = states.shape

    # --- section 9 assertion: the human row must BE the screen's reference sequence -------------
    ref = refseq[gene]["sequence"]
    if len(ref) != L:
        return None, {"gene": gene, "source": "A", "window": "",
                      "reason": f"alignment length {L} != reference length {len(ref)}"}
    mism = [k + 1 for k in range(L) if human[k] not in ("-", ".") and human[k] != ref[k]]
    if mism:
        return None, {"gene": gene, "source": "A", "window": "",
                      "reason": f"human row disagrees with reference at {len(mism)} positions, "
                                f"first {mism[:5]}"}

    w, Neff = cl.sequence_weights(states, theta=theta)
    lam = 1.0 / Neff
    counts, gap_frac, distinct = cl.column_stats(states, w, Neff)
    keep, excl = retained_mask(gene, L, depth, gate, gap_frac, distinct)
    idx = np.flatnonzero(keep)
    n_ret = len(idx)
    if n_ret < 10:
        return None, {"gene": gene, "source": "A", "window": "",
                      "reason": f"only {n_ret} retained columns under gate={gate} "
                                f"(excluded: {excl})"}

    states_ret = np.ascontiguousarray(states[:, idx])
    counts_ret = counts[idx]
    marg, ent = cl.marginals_and_entropy(counts_ret, Neff, lam)
    MI = cl.mi_matrix(states_ret, w, Neff, lam)
    MI_APC, rowmean, grand = cl.apc_from_mi(MI)
    del MI

    bins, nb, erange = cl.entropy_bins(ent, n_bins=n_bins)
    g3, m3, w3, nv3, npair = cl.null_n3(MI_APC, bins, nb)
    clade_idx = np.unique(clades, return_inverse=True)[1]
    g1, m1, w1, nv1, R_used = cl.null_n1(states_ret, w, Neff, lam, clade_idx, bins, nb,
                                         R=R, C=C, seed=seed)

    # survives_null requires clearing EVERY null that ran (spec 4). A NaN cell (no members at any
    # widening) is treated as +inf, so an unbacked stratum can never be cleared by default.
    def grid_to_pair(grid):
        gg = np.where(np.isnan(grid), np.inf, grid)
        lo = np.minimum(bins[:, None], bins[None, :])
        hi = np.maximum(bins[:, None], bins[None, :])
        return gg[lo, hi].astype(np.float32)

    thr3 = grid_to_pair(g3)
    thr1 = grid_to_pair(g1)
    thr = np.maximum(thr1, thr3)
    nulls_applied = "N1+N3"

    n_above, dnorm, best, best_score = cl.degree_from(MI_APC, thr)

    pos = idx + 1                                   # screen canonical position
    rows = []
    for k in range(n_ret):
        drow = depth.get((gene, int(pos[k])), {})
        rows.append({
            "gene": gene, "canonical_position": int(pos[k]), "source": "A",
            "n_partners_above_null": int(n_above[k]),
            "degree_norm": round(float(dnorm[k]), 8),
            "strongest_partner": int(pos[int(best[k])]),
            "strongest_score": round(float(best_score[k]), 8),
            "n_eff": drow.get("n_eff", ""), "n_retained_columns": n_ret,
            "depth_ok": drow.get("depth_ok", ""), "nulls_applied": nulls_applied,
            "column_entropy_nats": round(float(ent[k]), 6),
            "null_p95_at_strongest": round(float(thr[k, int(best[k])]), 8),
            "n_seqs": drow.get("n_seqs", ""),
        })

    # pairs: everything that survives, plus a uniform sample of the rest (spec 6 size control)
    iu = np.triu_indices(n_ret, k=1)
    vals = MI_APC[iu]
    surv = vals > thr[iu]
    rng = np.random.default_rng(rng_seed)
    samp = rng.random(len(vals)) < sample_frac
    pick = np.flatnonzero(surv | samp)
    pair_rows = []
    for t in pick:
        i, j = int(iu[0][t]), int(iu[1][t])
        pair_rows.append({
            "gene": gene, "pos_i": int(pos[i]), "pos_j": int(pos[j]), "source": "A",
            "mi_apc": round(float(MI_APC[i, j]), 8), "dca_score_or_null": "",
            "n_eff_pair": "", "null_p95": round(float(thr[i, j]), 8),
            "survives_null": bool(surv[t]),
        })

    meta = {
        "gene": gene, "gate": gate, "n_sequences": int(N), "alignment_length": int(L),
        "n_retained_columns": int(n_ret), "exclusions": excl,
        "neff": round(Neff, 4), "theta": theta, "lambda_pseudocount": round(lam, 8),
        "n_clades": int(len(np.unique(clades))),
        "clade_sizes": {str(c): int((clades == c).sum()) for c in np.unique(clades)},
        "entropy_range_nats": [round(erange[0], 6), round(erange[1], 6)],
        "n_entropy_bins": nb, "apc_grand_mean_bits": round(grand, 8),
        "n1_replicates": int(R_used), "n1_reference_columns_per_replicate": int(C),
        "n1_null_values": int(nv1), "n3_null_values": int(nv3), "n_pairs_total": int(npair),
        "n_pairs_surviving": int(surv.sum()),
        "frac_pairs_surviving": round(float(surv.mean()), 8) if len(surv) else 0.0,
        "frac_surviving_n1_only": round(float((vals > thr1[iu]).mean()), 8) if len(vals) else 0.0,
        "frac_surviving_n3_only": round(float((vals > thr3[iu]).mean()), 8) if len(vals) else 0.0,
        "nulls_applied": nulls_applied,
        "nulls_not_run": ["N2 clade-balanced subsampling (a stability check, not a phylogenetic "
                          "control, per the primary record)",
                          "N4 tree-preserving generative null (the only null that cleanly isolates "
                          "what the tree alone produces; NOT RUN, so the phylogenetic cause is "
                          "bounded by N1's within-clade floor only)"],
        "arm_b_dca": "not built; Q1 verdict for pseudolikelihood-dca is 'unavailable' and Q2's "
                     "measured Pfam window depth has median n_eff 46.2 against the spec's floor "
                     "of 250",
        "wall_s": round(time.time() - t0, 2),
        "is_test_box_gene": gene in TEST_BOX_GENES,
        "test_box_private_read": False,
    }
    return (rows, pair_rows, meta), None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gate", choices=["neff", "species"], default="species")
    ap.add_argument("--genes", default="")
    ap.add_argument("--theta", type=float, default=0.80)
    ap.add_argument("--R", type=int, default=30)
    ap.add_argument("--C", type=int, default=16)
    ap.add_argument("--bins", type=int, default=20)
    ap.add_argument("--seed", type=int, default=20261202)
    ap.add_argument("--sample-frac", type=float, default=0.001)
    ap.add_argument("--max-len", type=int, default=100000)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()

    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(v, str(a.threads))

    os.makedirs(OUT_DIR, exist_ok=True)
    depth = load_depth()
    refseq = json.load(open(REFSEQ, encoding="utf-8"))["genes"]
    genes = [g.strip() for g in a.genes.split(",") if g.strip()] or sorted(refseq)
    tag = f"{a.gate}.t{a.theta}.R{a.R}.C{a.C}"

    v0, l0 = guard()
    print(f"[guard] {l0}", flush=True)
    if v0 == "HALT":
        print("HALT at start: nothing begun.", flush=True)
        return 2

    skipped = []
    for gi, gene in enumerate(genes):
        out = os.path.join(OUT_DIR, f"{gene}.{tag}.json")
        if os.path.exists(out) and not a.force:
            print(f"[{gi+1}/{len(genes)}] {gene}: already done, skipping", flush=True)
            continue
        # The standing rule is: at HALT, start nothing heavy, save state, wait and re-check. This
        # work is resumable by construction (one shard per gene, finished genes skipped), so the
        # correct response to a HALT is to hold between genes rather than to abandon the pass. The
        # wait is BOUNDED, because an unbounded polling loop is its own defect.
        v, line = guard()
        waited = 0
        while v == "HALT" and waited < 1800:
            print(f"[guard] HALT before {gene}: holding 60 s (waited {waited} s).\n"
                  f"[guard] {line}", flush=True)
            time.sleep(60)
            waited += 60
            v, line = guard()
        if v == "HALT":
            print(f"[guard] HALT persisted {waited} s before {gene}: stopping. Resume by "
                  f"re-running; finished genes are skipped.\n[guard] {line}", flush=True)
            return 2
        try:
            res, skip = run_gene(gene, a.gate, depth, refseq, a.theta, a.R, a.C, a.bins,
                                 a.seed, a.sample_frac, a.seed + 1)
        except Exception as e:                                  # noqa: BLE001
            skip, res = {"gene": gene, "source": "A", "window": "",
                         "reason": f"{type(e).__name__}: {e}"}, None
        if res is None:
            skipped.append(skip)
            print(f"[{gi+1}/{len(genes)}] {gene}: SKIPPED - {skip['reason']}", flush=True)
            continue
        rows, pair_rows, meta = res
        meta["guard_before"] = line
        json.dump({"_meta": meta, "degree": rows, "pairs": pair_rows},
                  open(out, "w", encoding="utf-8"))
        print(f"[{gi+1}/{len(genes)}] {gene}: L={meta['alignment_length']} "
              f"ret={meta['n_retained_columns']} N={meta['n_sequences']} "
              f"Neff={meta['neff']} surv={meta['frac_pairs_surviving']:.5f} "
              f"{meta['wall_s']}s", flush=True)

    sk = os.path.join(OUT_DIR, f"_skipped.{tag}.json")
    old = json.load(open(sk, encoding="utf-8")) if os.path.exists(sk) else []
    seen = {s["gene"] for s in skipped}
    json.dump(skipped + [s for s in old if s["gene"] not in seen],
              open(sk, "w", encoding="utf-8"), indent=1)
    print(f"done. skipped {len(skipped)} genes this pass -> {sk}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
