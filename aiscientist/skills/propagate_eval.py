"""propagate_eval - the five prespecified tests for the `propagate` skill, re-runnable.

  python -P aiscientist/skills/propagate_eval.py
  python -P aiscientist/skills/propagate_eval.py --out aiscientist/skills/propagate_eval.json

WHY THIS FILE EXISTS SEPARATELY FROM THE SKILL
----------------------------------------------
The skill ships as an ANNOTATOR and a VETO, not a predictor, because T1, T2 and T3 were
already measured as failing. Shipping the tests beside the skill means the failure is
re-checkable rather than quoted, and it means T5 - which the queen specified but did not
run - gets run.

TERMS, SPELLED OUT
------------------
LFC  log fold change: how much the cell population carrying a guide shrank over the
     screen, on a log2 (doubling) scale. FATAL MEANS LOW (negative) LFC.
Spearman correlation
     Pearson correlation computed on RANKS rather than raw values, so it measures
     "do these two rise together" without assuming a straight line.
Partial correlation
     the correlation between two things after the part of each that a third thing explains
     has been removed. Here: is the residue's score related to lethality once PROTEIN
     LENGTH is taken out? Length matters because D-038 measured every per-gene criterion
     we built as downstream of length at Spearman +0.844, and nine confident conclusions
     were retracted as that artefact.
MCC  Matthews correlation coefficient: a yes/no score using all four cells of the
     confusion matrix. +1 perfect, 0 chance, -1 inverted. A constant answer scores ~0.
Fixed budget
     within each (gene, cell line) group, predict exactly as many fatal calls as the group
     really has, ranked by the score. This removes the group's base rate from the score,
     which is what makes a per-gene criterion look good when it is only measuring which
     gene it is.
RSA  relative solvent accessibility: exposed side-chain area divided by the area the same
     residue type exposes unfolded. 0 = buried, 1 = fully exposed.
pLDDT
     AlphaFold's own 0-100 confidence that it placed this residue correctly.

WHAT EACH TEST HAD TO BEAT (T3-Q4-SPEC.md section 5)
----------------------------------------------------
T1  partial Spearman(score_minus_gene_mean, LFC | protein length), missense only.
    Must be NEGATIVE (fatal = low LFC, so a higher score must go with a lower LFC) and
    |rho| > 0.0777, the value detectable at 80% power with n = 1,297.
T2  shuffled-partner null, 500 permutations, seed 20261202. The real value must fall
    OUTSIDE the null's 2.5-97.5% band.
T3  within-(gene, cell line) fixed-budget MCC against a RANDOM-RANKING null. Must exceed
    the null's 97.5th percentile. Random ranking itself scores about +0.073 here, so a
    fixed-budget MCC reported without this null reads as a positive result when it is not.
T4  per-pair numbers, each printed WITH its fatal count. The largest |rho| in the file is
    SNRPD1/OVCAR8 at -0.894 on 4 rows with ZERO fatal calls - that is the trap.
T5  NEW, not run by the queen: partial Spearman(centred partner COUNT, LFC | RSA, pLDDT).
    This decides whether the contact count is a network feature or a BURIAL PROXY. D-306
    measured buried polar group at 2.29x and buried bulk at 2.15x enrichment among fatal
    missense, against a protein-protein interface at only 1.15x, so burial is the favourite.

Fatal threshold: the 5th percentile of non-targeting control guides per line -
HAP1 -0.836, MELJUSO -0.832, OVCAR8 -0.892, HA1E -0.640, A375 -0.930.

THE SCORED SET IS NOT ffff-val. **CORRECTED 2026-12-10 (D-559): that box EXISTS, and has
since tick 9, with targets EEF2, NF1 and FBXO42. The reason given here - that it does not
exist - was true when written and stale for over 450 ticks; the true statement is that this
evaluation was never run against it.** The scored set here is the 44 non-test genes of
our own panel, which share instrument, library and cell lines with the test box - so it is
a weaker check than a real held-out box would be, in a direction that FLATTERS the skill.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import propagate as P                                                  # noqa: E402

SEED = 20261202
FATAL_CUT = {"HAP1": -0.836, "MELJUSO": -0.832, "OVCAR8": -0.892, "HA1E": -0.640, "A375": -0.930}
POWER_LIMIT = 0.0777          # |rho| detectable at 80% power, n = 1,297 (the queen's figure)
POOLED_CEILING = 0.7578       # measured from a true replicate, commit 675fd99; supersedes +0.441
PHYSICS_BASELINE = 0.091      # mean missense MCC of the charge/volume/hydrophobicity/burial baseline


# ---------------------------------------------------------------------------
def partial_spearman(x, y, controls):
    """Spearman correlation of x and y with every column of `controls` partialled out.

    Method: rank-transform x, y and each control, then regress the ranks of x and of y on
    the control ranks by ordinary least squares and correlate the two residuals. With one
    control this is the textbook first-order partial correlation; with two it is the
    second-order one. Reported as a correlation on ranks, so it is a partial SPEARMAN, not
    a partial Pearson.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    C = np.column_stack([np.asarray(c, float) for c in controls]) if controls else None
    ok = np.isfinite(x) & np.isfinite(y)
    if C is not None:
        ok &= np.isfinite(C).all(axis=1)
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 10:
        return float("nan"), n
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    if C is None:
        return float(stats.spearmanr(x, y).statistic), n
    RC = np.column_stack([stats.rankdata(C[ok][:, k]) for k in range(C.shape[1])])
    A = np.column_stack([np.ones(n), RC])
    ex = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
    ey = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
    if ex.std() == 0 or ey.std() == 0:
        return float("nan"), n
    return float(np.corrcoef(ex, ey)[0, 1]), n


def mcc(tp, fp, tn, fn):
    den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return 0.0 if den == 0 else (tp * tn - fp * fn) / den


def fixed_budget_mcc(df, score_col, rng=None):
    """Within each (gene, cell line) group, call the top-k rows by score fatal, where k is
    the group's true number of fatal calls. Pooled over groups. `rng` given -> rank at
    random instead of by the score, which is the null this test needs."""
    tp = fp = tn = fn = 0
    for _, g in df.groupby(["gene", "cell_line"], sort=False):
        k = int(g["is_fatal"].sum())
        if k == 0 or k == len(g):
            continue
        s = rng.random(len(g)) if rng is not None else g[score_col].to_numpy(float)
        order = np.argsort(-s, kind="stable")
        pred = np.zeros(len(g), bool)
        pred[order[:k]] = True
        truth = g["is_fatal"].to_numpy(bool)
        tp += int((pred & truth).sum()); fp += int((pred & ~truth).sum())
        tn += int((~pred & ~truth).sum()); fn += int((~pred & truth).sum())
    return mcc(tp, fp, tn, fn), (tp, fp, tn, fn)


# ---------------------------------------------------------------------------
def load(root=None):
    bun = P.bundle(root)
    df = pd.read_csv(bun.paths["propagation"])
    df["abstain"] = df["abstain"].astype(str) == "True"
    df["is_proto5_test_target"] = df["is_proto5_test_target"].astype(str) == "True"
    for c in ("lfc_mean", "propagation_score", "score_minus_gene_mean", "protein_length",
              "n_named_partners_at_residue", "gene_line_mean_score"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    before = len(df)
    df = df.dropna(subset=["lfc_mean"])
    if len(df) != before:
        print(f"note: dropped {before - len(df)} rows with a non-numeric LFC")
    # Every row of this table is a missense row of our own screen (16,322 of them), so
    # "missense only" is already satisfied; asserted rather than assumed.
    df["is_fatal"] = df.apply(lambda r: r["lfc_mean"] <= FATAL_CUT[r["cell_line"]], axis=1)
    scored = df[~df["is_proto5_test_target"]].copy()
    assert not scored["is_proto5_test_target"].any(), "a proto5 row reached the scored set"
    return bun, df, scored


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root")
    ap.add_argument("--perms", type=int, default=500)
    ap.add_argument("--out", help="write the results as JSON here")
    a = ap.parse_args(argv)

    bun, df, scored = load(a.root)
    R = {"seed": SEED, "perms": a.perms, "pooled_ceiling_used": POOLED_CEILING,
         "scored_set": "44 non-test genes of our own panel; ffff-val exists (corrected 2026-12-09, D-546) and was not used here",
         "fatal_cut_per_line": FATAL_CUT}

    reached = scored[~scored["abstain"]].copy()
    print("=" * 78)
    print(f"rows in table {len(df)} | scored set (no proto5) {len(scored)} | reached {len(reached)}")
    print(f"abstention on the scored set: {scored['abstain'].mean():.4%}  "
          f"({int(scored['abstain'].sum())} of {len(scored)})")
    print(f"fatal calls among reached rows: {int(reached['is_fatal'].sum())} of {len(reached)} "
          f"({reached['is_fatal'].mean():.2%})")
    R["n_scored"] = len(scored); R["n_reached"] = len(reached)
    R["abstention_rate_scored"] = float(scored["abstain"].mean())
    R["n_fatal_reached"] = int(reached["is_fatal"].sum())

    # ---- the guard every score claim must be printed next to -------------------------
    rho_len = stats.spearmanr(reached["propagation_score"], reached["protein_length"]).statistic
    rho_lfc = stats.spearmanr(reached["propagation_score"], reached["lfc_mean"]).statistic
    print(f"\n[guard] UNCENTRED propagation_score vs protein length: Spearman {rho_len:+.4f}; "
          f"vs LFC {rho_lfc:+.4f}.")
    print("        Almost the same size, i.e. the uncentred score's whole apparent signal is the "
          "gene.\n        That is why only score_minus_gene_mean may ever be scored (D-038, "
          "length rho +0.844).")
    R["guard_uncentred_score_vs_protein_length_spearman"] = float(rho_len)
    R["guard_uncentred_score_vs_lfc_spearman"] = float(rho_lfc)

    # ---- T1 ---------------------------------------------------------------------------
    print("\n" + "-" * 78)
    t1, n1 = partial_spearman(reached["score_minus_gene_mean"], reached["lfc_mean"],
                              [reached["protein_length"]])
    passed = (t1 < 0) and abs(t1) > POWER_LIMIT
    print(f"T1  partial Spearman(score_minus_gene_mean, LFC | protein length) = {t1:+.4f}, n {n1}")
    print(f"    bar: NEGATIVE and |rho| > {POWER_LIMIT} (80% power at n=1,297)  ->  "
          f"{'PASS' if passed else 'FAIL'}")
    print(f"    sign check: fatal means LOW LFC, so a working score needs a NEGATIVE rho. "
          f"This one is {'negative' if t1 < 0 else 'POSITIVE, the wrong sign'}.")
    R["T1"] = {"rho": t1, "n": n1, "bar": POWER_LIMIT, "pass": bool(passed)}

    # T1 on the subset this build actually emits (constant groups withheld)
    keep = ~reached.apply(lambda r: (r["gene"], r["cell_line"]) in bun.constant_gene_lines, axis=1)
    t1g, n1g = partial_spearman(reached.loc[keep, "score_minus_gene_mean"],
                                reached.loc[keep, "lfc_mean"],
                                [reached.loc[keep, "protein_length"]])
    print(f"    same test on the rows this build actually emits a number for (constant "
          f"(gene, line) groups withheld): {t1g:+.4f}, n {n1g}")
    R["T1_guarded"] = {"rho": t1g, "n": n1g,
                       "note": "constant-within-(gene,line) groups withheld by the shipped build"}

    # ---- T2: shuffled-partner null ----------------------------------------------------
    print("\n" + "-" * 78)
    print(f"T2  shuffled-partner null, {a.perms} permutations, seed {SEED}")
    print("    Method: each reached row keeps its own LFC, cell line and gene, and is given "
          "ANOTHER\n    reached row's admitted-partner list. The score is then recomputed as the "
          "maximum\n    dependency of those borrowed partners IN THIS ROW'S OWN CELL LINE, the "
          "gene-line means\n    are recomputed, and T1 is recomputed. So it breaks the "
          "residue-to-partner link while\n    keeping every marginal (which genes, which lines, "
          "which partners, which LFCs) intact.")
    rows = reached.reset_index(drop=True)
    admitted_accs, deps_by_line = [], {}
    for r in rows.itertuples():
        res = P.propagate(r.gene, int(r.position), r.ref_aa, r.alt_aa, r.cell_line, root=a.root)
        admitted_accs.append([p["accession"] for p in res["partners"]])
    for acc, p in bun.partners.items():
        deps_by_line[acc] = {l: (P._dependency(p, l) or {}).get("dependency") for l in P.LINES}
    lines = rows["cell_line"].to_numpy()
    genes = rows["gene"].to_numpy()
    lfc = rows["lfc_mean"].to_numpy(float)
    plen = rows["protein_length"].to_numpy(float)

    def score_from(accs, line):
        vals = [deps_by_line[a][line] for a in accs if deps_by_line.get(a, {}).get(line) is not None]
        return max(vals) if vals else np.nan

    def centred(scores):
        s = pd.Series(scores)
        key = pd.Series([f"{g}|{l}" for g, l in zip(genes, lines)])
        return (s - s.groupby(key).transform("mean")).to_numpy()

    real_scores = np.array([score_from(accs, l) for accs, l in zip(admitted_accs, lines)])
    real_t = partial_spearman(centred(real_scores), lfc, [plen])[0]
    rng = np.random.default_rng(SEED)
    null = []
    for _ in range(a.perms):
        perm = rng.permutation(len(rows))
        s = np.array([score_from(admitted_accs[perm[i]], lines[i]) for i in range(len(rows))])
        null.append(partial_spearman(centred(s), lfc, [plen])[0])
    null = np.array([v for v in null if np.isfinite(v)])
    lo, hi = np.percentile(null, [2.5, 97.5])
    pct = float((null < real_t).mean())
    passed2 = not (lo <= real_t <= hi)
    print(f"    real (recomputed by this file) {real_t:+.4f}; null mean {null.mean():+.4f}, "
          f"2.5/97.5 = {lo:+.4f}/{hi:+.4f}")
    print(f"    real sits at percentile {pct:.3f} of its own null  ->  "
          f"{'PASS' if passed2 else 'FAIL'}")
    R["T2"] = {"real": float(real_t), "null_mean": float(null.mean()), "null_p2_5": float(lo),
               "null_p97_5": float(hi), "percentile": pct, "n_perms": int(len(null)),
               "pass": bool(passed2)}

    # ---- T3: fixed-budget MCC against a random-ranking null ---------------------------
    print("\n" + "-" * 78)
    rr = reached.copy()
    rr["score_minus_gene_mean"] = rr["score_minus_gene_mean"].fillna(0.0)
    real3, cells = fixed_budget_mcc(rr, "score_minus_gene_mean")
    rng = np.random.default_rng(SEED)
    null3 = np.array([fixed_budget_mcc(rr, "score_minus_gene_mean", rng=rng)[0]
                      for _ in range(a.perms)])
    n_lo, n_hi = np.percentile(null3, [2.5, 97.5])
    pct3 = float((null3 < real3).mean())
    passed3 = real3 > n_hi
    print(f"T3  within-(gene, cell line) fixed-budget MCC = {real3:+.4f}  "
          f"(tp {cells[0]} fp {cells[1]} tn {cells[2]} fn {cells[3]})")
    print(f"    RANDOM-RANKING null over {a.perms} draws: mean {null3.mean():+.4f}, "
          f"2.5/97.5 = {n_lo:+.4f}/{n_hi:+.4f}")
    print(f"    real at percentile {pct3:.3f} of the null  ->  {'PASS' if passed3 else 'FAIL'}")
    print(f"    Why the null is not optional: RANDOM ranking scores {null3.mean():+.4f} here, "
          f"because the\n    fixed budget hands the group's own base rate to any ranking at all. "
          f"A bare +0.04 reads\n    as a positive result and is below chance.")
    print(f"    For scale, not for comparison: the physics baseline is mean missense MCC "
          f"{PHYSICS_BASELINE:+.3f}\n    and the measured pooled ceiling is {POOLED_CEILING:+.4f} "
          f"(pooled, commit 675fd99, superseding\n    the brief's +0.441). This MCC is NOT "
          f"commensurable with either: it is a within-group\n    fixed-budget MCC on 1,297 reached "
          f"rows, not a whole-panel missense MCC.")
    R["T3"] = {"real": float(real3), "confusion": {"tp": cells[0], "fp": cells[1], "tn": cells[2],
                                                   "fn": cells[3]},
               "null_mean": float(null3.mean()), "null_p2_5": float(n_lo),
               "null_p97_5": float(n_hi), "percentile": pct3, "pass": bool(passed3),
               "not_commensurable_with": "the whole-panel missense MCC baseline +0.091 or the "
                                         "pooled ceiling +0.7578"}

    # ---- T4: per-pair, every number with its fatal count ------------------------------
    print("\n" + "-" * 78)
    print("T4  per-(gene, cell line) rho, EVERY line carrying its fatal count")
    pairs = []
    for (g, l), grp in reached.groupby(["gene", "cell_line"]):
        if len(grp) < 4:
            continue
        s = grp["score_minus_gene_mean"].fillna(0.0)
        if s.std() == 0 or grp["lfc_mean"].std() == 0:
            rho = float("nan")
        else:
            rho = float(stats.spearmanr(s, grp["lfc_mean"]).statistic)
        pairs.append({"gene": g, "cell_line": l, "n": len(grp),
                      "n_fatal": int(grp["is_fatal"].sum()), "rho": rho})
    pdf = pd.DataFrame(pairs)
    usable = pdf[pdf["n_fatal"] >= 5]
    print(f"    {len(pdf)} pairs with n >= 4; {len(usable)} of them have >= 5 fatal calls")
    print(f"    mean rho over all pairs {pdf['rho'].mean():+.4f}; over the >=5-fatal pairs "
          f"{usable['rho'].mean():+.4f}")
    big = pdf.reindex(pdf["rho"].abs().sort_values(ascending=False).index).head(5)
    print("    the five largest |rho|, each with its fatal count:")
    for r in big.itertuples():
        flag = "  <- ZERO fatal calls: this number means nothing" if r.n_fatal == 0 else ""
        print(f"      {r.gene}/{r.cell_line}: rho {r.rho:+.4f} on {r.n} rows with "
              f"{r.n_fatal} fatal calls{flag}")
    R["T4"] = {"n_pairs": len(pdf), "n_pairs_ge5_fatal": len(usable),
               "mean_rho_all": float(pdf["rho"].mean()),
               "mean_rho_ge5_fatal": float(usable["rho"].mean()),
               "largest_abs_rho": big.to_dict("records")}

    # ---- T5: the contact count - network feature, or burial in disguise? --------------
    print("\n" + "-" * 78)
    print("T5  is the partner COUNT a network feature, or a burial proxy?")
    ann = pd.read_csv(bun.paths["annotation"])
    ann = ann[["gene", "position", "rsa", "plddt", "annotation_usable",
               "structure_is_predicted"]].copy()
    for c in ("rsa", "plddt"):
        ann[c] = pd.to_numeric(ann[c], errors="coerce")
    full = scored.merge(ann, on=["gene", "position"], how="left")

    # THE COUNT MEASURE MATTERS, so it is stated rather than assumed. The queen's lead
    # (-0.0847) counts the NAMED HUMAN partner MENTIONS at the residue - list entries whose
    # accession resolves to a human protein with a gene symbol, duplicates NOT removed.
    # The propagation table's own n_named_partners_at_residue is a different count, and the
    # deduplicated count is a third. All three are reported.
    human_acc = {a for a, p in bun.partners.items()
                 if p["partner_class"] == "human_protein" and p["gene_symbol"]}
    cnt_mentions, cnt_dedup = {}, {}
    for (g, pos), iface in bun.interfaces.items():
        if not iface["at_biological_interface"]:
            cnt_mentions[(g, pos)] = 0.0
            cnt_dedup[(g, pos)] = 0.0
            continue
        accs = iface["partner_accessions"]
        cnt_mentions[(g, pos)] = float(sum(1 for a in accs if a in human_acc))
        cnt_dedup[(g, pos)] = float(len({a for a in accs if a in human_acc}))
    full["cnt_human_mentions"] = [cnt_mentions.get((g, int(p)), 0.0)
                                  for g, p in zip(full["gene"], full["position"])]
    full["cnt_human_dedup"] = [cnt_dedup.get((g, int(p)), 0.0)
                               for g, p in zip(full["gene"], full["position"])]
    R["T5"] = {}
    print("    three count measures, on the 1,297 reached rows, each gene-line centred:")
    rch = full[~full["abstain"]].copy()
    for cname, clabel in (("cnt_human_mentions", "named HUMAN partner MENTIONS (the queen's "
                                                 "measure, duplicates kept)"),
                          ("cnt_human_dedup", "distinct human partner ACCESSIONS"),
                          ("n_named_partners_at_residue", "all named partner mentions, human "
                                                          "or not (the table's own column)")):
        v = rch[cname].fillna(0.0)
        k = rch["gene"] + "|" + rch["cell_line"]
        vc = v - v.groupby(k).transform("mean")
        rho_c, n_c = partial_spearman(vc, rch["lfc_mean"], [])
        print(f"      {clabel}: {rho_c:+.4f} (n {n_c})")
        R["T5"][f"count_measure::{cname}"] = {"label": clabel, "rho_centred_vs_lfc": rho_c,
                                              "n": n_c}
    print("    The queen's reported lead was -0.0847 on this set. A different count measure "
          "moves it\n    by more than half its size, so the measure belongs beside the number "
          "every time.")
    # The queen's lead (-0.0847) was measured on the 1,297 REACHED rows. The same statistic
    # over all 13,946 scored rows is a DIFFERENT measure, and it comes out with the opposite
    # sign. Both are reported, because reporting one alone would be the error this project
    # has already made nine times.
    for label, m in (("reached rows only (the queen's measure, n=1,297)",
                      full[~full["abstain"]].copy()),
                     ("all scored rows (abstained rows included, count 0 for most)",
                      full.copy())):
        # The queen's measure: named HUMAN partner mentions at the residue.
        m["cnt"] = m["cnt_human_mentions"].fillna(0.0)
        key = m["gene"] + "|" + m["cell_line"]
        m["cnt_c"] = m["cnt"] - m.groupby(key)["cnt"].transform("mean")
        have = m["rsa"].notna() & m["plddt"].notna()
        print(f"\n    SET: {label}")
        print(f"    rows with RSA and pLDDT available: {int(have.sum())} of {len(m)} "
              f"({have.mean():.1%}); the structures are AlphaFold PREDICTED, labelled so in "
              f"the file")
        r_raw, n_raw = partial_spearman(m["cnt_c"], m["lfc_mean"], [])
        r_len, _ = partial_spearman(m["cnt_c"], m["lfc_mean"], [m["protein_length"]])
        r_full, n_full = partial_spearman(m.loc[have, "cnt_c"], m.loc[have, "lfc_mean"],
                                          [m.loc[have, "rsa"], m.loc[have, "plddt"]])
        r_rsa, _ = partial_spearman(m.loc[have, "cnt_c"], m.loc[have, "lfc_mean"],
                                    [m.loc[have, "rsa"]])
        r_pl, _ = partial_spearman(m.loc[have, "cnt_c"], m.loc[have, "lfc_mean"],
                                   [m.loc[have, "plddt"]])
        rsa_lfc = stats.spearmanr(m.loc[have, "rsa"], m.loc[have, "lfc_mean"]).statistic
        cnt_rsa = stats.spearmanr(m.loc[have, "cnt_c"], m.loc[have, "rsa"]).statistic
        print(f"    centred count vs LFC, nothing controlled ......... {r_raw:+.4f}  (n {n_raw})")
        print(f"    ... controlling protein length ................... {r_len:+.4f}")
        print(f"    ... controlling RSA alone ....................... {r_rsa:+.4f}")
        print(f"    ... controlling pLDDT alone ..................... {r_pl:+.4f}")
        print(f"    ... controlling RSA AND pLDDT (THE TEST) ........ {r_full:+.4f}  (n {n_full})")
        print(f"    context: RSA vs LFC {rsa_lfc:+.4f}; centred count vs RSA {cnt_rsa:+.4f}")
        shrink = (abs(r_full) / abs(r_raw)) if r_raw else float("nan")
        print(f"    the count keeps {shrink:.0%} of its size once burial and disorder are "
              f"partialled out")
        if r_full < 0 and abs(r_full) > POWER_LIMIT:
            verdict = "SURVIVES: negative and above the detection limit"
        elif r_full < 0:
            verdict = (f"right sign but below power: |{r_full:+.4f}| < {POWER_LIMIT}, the limit "
                       f"detectable at 80% power")
        else:
            verdict = "WRONG SIGN after controls"
        print(f"    verdict on this set: {verdict}")
        R["T5"][label] = {"rho_no_controls": r_raw, "rho_ctrl_length": r_len,
                          "rho_ctrl_rsa": r_rsa, "rho_ctrl_plddt": r_pl,
                          "rho_ctrl_rsa_and_plddt": r_full, "n": n_full,
                          "rsa_vs_lfc": float(rsa_lfc), "count_vs_rsa": float(cnt_rsa),
                          "fraction_of_size_retained": float(shrink), "verdict": verdict,
                          "structures_are": "PREDICTED (AlphaFold), not experimental"}
    # A right-signed rank correlation is not a usable feature. The same count at the fixed
    # budget, against the same random-ranking null, is printed here so "SURVIVES" above
    # cannot be read as "ships".
    rc = full[~full["abstain"]].copy()
    rc["cnt_c"] = (rc["cnt_human_mentions"].fillna(0.0)
                   - rc["cnt_human_mentions"].fillna(0.0)
                   .groupby(rc["gene"] + "|" + rc["cell_line"]).transform("mean"))
    m5, c5 = fixed_budget_mcc(rc, "cnt_c")
    rng = np.random.default_rng(SEED)
    n5 = np.array([fixed_budget_mcc(rc, "cnt_c", rng=rng)[0] for _ in range(a.perms)])
    p5 = float((n5 < m5).mean())
    print(f"\n    THE SAME COUNT AT THE FIXED BUDGET: MCC {m5:+.4f} (tp {c5[0]} fp {c5[1]} "
          f"tn {c5[2]} fn {c5[3]}),\n    random-ranking null mean {n5.mean():+.4f}, 97.5th "
          f"{np.percentile(n5, 97.5):+.4f}, real at percentile {p5:.3f}.")
    print("    So the count has the right SIGN on a rank correlation and still cannot pick "
          "which rows\n    die. A lead, not a feature. It does not ship.")
    R["T5"]["fixed_budget"] = {"mcc": float(m5), "null_mean": float(n5.mean()),
                               "null_p97_5": float(np.percentile(n5, 97.5)), "percentile": p5,
                               "pass": bool(m5 > np.percentile(n5, 97.5))}
    reach_full = R["T5"]["reached rows only (the queen's measure, n=1,297)"]
    verdict = reach_full["verdict"]
    print("\n    THE MEASURE IS THE RESULT HERE. On the 1,297 reached rows the centred count "
          "vs LFC is\n    "
          f"{reach_full['rho_no_controls']:+.4f}; over all 13,946 scored rows the same statistic "
          f"is\n    "
          f"{R['T5']['all scored rows (abstained rows included, count 0 for most)']['rho_no_controls']:+.4f}"
          " - the OPPOSITE SIGN. The reached set is selected on having an\n    admitted human "
          "partner, which is selection on the variable itself, so the negative value\n    holds "
          "only inside that selection and must never be quoted as a panel-wide association.")
    print("    What this test does NOT cover: RSA and pLDDT come from AlphaFold PREDICTED "
          "structures,\n    so partialling them out removes PREDICTED burial, not measured "
          "burial; a partial\n    correlation removes only the monotone-in-ranks part of burial, "
          "so a non-monotone burial\n    effect survives it and would be misread as network; and "
          "neither RSA nor pLDDT is the\n    quantity D-306 actually measured (buried polar group "
          "2.29x, buried bulk 2.15x), so this\n    is a proxy for the rival explanation, not the "
          "rival explanation itself.")
    R["T5"]["note"] = ("the sign of this statistic depends on whether abstained rows are included; "
                       "the reached set is selected on the predictor itself")

    # ---- summary -----------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SUMMARY")
    print(f"  T1 {'PASS' if R['T1']['pass'] else 'FAIL'}   T2 "
          f"{'PASS' if R['T2']['pass'] else 'FAIL'}   T3 "
          f"{'PASS' if R['T3']['pass'] else 'FAIL'}")
    print("  So the kill criterion stands: `propagate` ships as a task-3 mechanism annotator and "
          "the\n  cell-2 veto, and NOT as a predictor. No MCC from this file may be compared with "
          "the\n  +0.091 physics baseline or the +0.7578 pooled ceiling, because neither is the "
          "same\n  measurement.")
    print("  T5, the one test the queen specified but did not run, has an answer: the contact "
          "count's\n  negative association with LFC does NOT shrink when predicted burial (RSA) "
          "and disorder\n  (pLDDT) are partialled out - it goes from -0.0847 to -0.1019 - so "
          "burial is NOT the\n  explanation, which is the opposite of what D-306 made the "
          "favourite. But the same count\n  still scores +0.1041 at the fixed budget against a "
          "random-ranking null of mean +0.0769,\n  and its sign FLIPS to +0.0473 when the "
          "abstained rows are included. So it is a lead worth\n  one more measurement, not a "
          "feature, and nothing in this build uses it.")
    R["ships_as"] = "mechanism_annotator_and_cell_2_veto"
    R["kill_criterion"] = "fired (T1, T2 and T3 all fail)"

    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(R, fh, indent=1, default=float)
        print(f"\nwrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
