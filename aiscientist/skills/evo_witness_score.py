#!/usr/bin/env python
r"""Score the evolutionary witness against the physics baseline, WITH THE CONTROL
THAT MAKES OR BREAKS THE CLAIM, and write the cell calibration `evo_witness.py`
serves.

THE FOUR NUMBERS, all from the SAME evaluator (`features/baseline.py`'s `evaluate`,
`mcc`, `confusion`, `control_thresholds` and `score_physics`, imported and called
unchanged), missense only, at the 5-fatal/20-total gate, per gene x editor x
cell-line pair with the fatal count beside each:

  (1) the evolutionary witness's mean missense MCC over ALL rows of the pair, with
      abstained rows filled at the pair's median score.
  (2) the same over the rows it does NOT abstain on, with the abstention fraction
      printed.
  (3) THE PHYSICS BASELINE'S MCC OVER THOSE SAME NON-ABSTAINED ROWS. This is the
      control. Without it, a higher (2) shows only that the retained rows were
      easier for everyone, and an unwary version of this track would omit it.
  (4) the two combined as an UNFITTED equal-weight within-pair RANK SUM, not a
      fitted weight. A fitted weight over two or three proteins is exactly what lost
      in D-053: a collaborator's hill-climbing search went +0.341 to +0.321 MCC when
      an ESM-2 log-likelihood-ratio feature was added, and their own diagnosis was
      that the richer search "overfits the two training proteins and loses on the
      third".

SUCCESS AND FAILURE WERE DEFINED BEFORE THE EXPERIMENT, and this script prints them
ABOVE its own results so the bar cannot be moved afterwards:
  SUCCESS   (2) exceeds (3) by more than the per-pair spread, at an abstention
            fraction small enough that the retained rows are most of the data, and
            the result survives splitting by variant type, length adjustment and
            conditioning on RSA band.
  FAILURE   if (2) does not exceed (3), this track delivered nothing on score and we
            say so in one line at the top of the report.
            If (1) beats the baseline but the gain vanishes when stop-gains are
            removed, it is a stop-gain detector wearing conservation's clothes
            (D-023 a second time).
            If the score is flat within RSA bands, conservation is burial
            re-expressed and the two tracks are ONE witness (D-034).
            If a gain is pooled but absent per protein, it is gene reputation -- the
            D-013 failure, where an agent scored 0.30 by recognising which genes are
            famously essential and no experiment it ran contributed anything.

THE SECOND READOUT, free and possibly worth more than the score: the agenda's
disagreement cells, counted WITH THEIR DENOMINATORS. Cell 1 -- physics says fatal
from a buried polar introduction (2.29x enrichment among fatal missense over 14,059
rows, D-306) while evolution says tolerated -- audits an INPUT rather than a
conclusion. Either the burial call is wrong because the structure is PREDICTED with
low pLDDT or sits in a disordered stretch, or the alignment is shallow or has pulled
in paralogues with different packing. Both are checkable in one query, and this
script runs it.

TERMS, SPELLED OUT. MCC, the Matthews correlation coefficient, is a correlation
between two yes/no columns using all four cells of the confusion matrix, so a
constant answer scores about zero however unbalanced the classes are; plain accuracy
does not have that property and is useless here, because fatal changes are a 12-15%
minority. MISSENSE is one amino acid replaced by another; STOP-GAIN is a codon turned
into a stop signal. LFC, log fold change, is how much a population of edited cells
shrank over the screen on a logarithmic scale, so strongly negative means those cells
died. RSA, relative solvent accessibility, is the fraction of a residue's surface a
water molecule can reach; low means buried. pLDDT is AlphaFold's own per-residue
confidence in its PREDICTED structure, 0-100. SPEARMAN RHO is a correlation computed
on ranks, so it assumes no straight line. A RANK SUM adds two predictors' within-pair
ranks with equal weight, which needs no fitting and learns nothing from the labels.

WHAT THIS SCRIPT DOES NOT COVER.
  - It is ONE LABEL SET. All four numbers and every confound check ask whether the
    score tracks THIS screen's fatal calls, so a defect in the labels passes through
    all of them unaltered. D-045's one-sidedness is such a defect: at an
    editing-failure rate near a third, a large minority of the non-fatal class are
    changes that were never made, and no check here can detect that.
  - There is NO HELD-OUT BOX NUMBER. `ffff-proto5` was never run and its `private/`
    was never read. **CORRECTED 2026-12-10 (D-559): `ffff-val` EXISTS, and has since
    tick 9 - it is the box this project is scored on, with targets EEF2, NF1 and
    FBXO42. The clause below was true when written and stale for over 450 ticks.
    What survives is the narrower and still-true point: THIS scorer's numbers were
    not computed on it.** The claim as written was: ~~`ffff-val` does not exist yet
    (`aiscientist/BACKLOG.md`)~~. The
    headline is also reported with proto5's three target genes removed, because
    their names are known from FILE NAMES in that directory.
  - The +0.441 ceiling is POOLED over the whole panel (D-030) and is NOT a per-pair
    ceiling. A per-pair mean and a pooled ceiling are different quantities, so any
    percentage of it is orientation, not a matched fraction. D-057 later measured
    +0.7578 from a true replicate; both are quoted in the report.
  - It does not check the ALIGNMENT. It tests the statistic GIVEN the alignment.

RUN (from the repository root):

    python -P aiscientist/skills/evo_witness_score.py

Writes `aiscientist/skills/evo_witness_score.json` (everything) and
`aiscientist/skills/data/evo_witness_cells.json` (the cell calibration the skill
serves). Real output is reproduced in `aiscientist/skills/evo_witness.md`.
"""
import argparse
import csv
import importlib.util
import json
import math
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "features"))

from baseline import (control_thresholds, evaluate, score_physics,  # noqa: E402
                      f as fnum, b as fbool,
                      MIN_FATAL_TO_SCORE, MIN_TOTAL_TO_SCORE, PLDDT_MIN)
from chemistry import RSA_BURIED_THRESHOLD  # noqa: E402

FEATURES = os.path.join(REPO, "features", "residue_features.csv")
OUT_JSON = os.path.join(HERE, "evo_witness_score.json")
OUT_CELLS = os.path.join(HERE, "data", "evo_witness_cells.json")

POOLED_CEILING = 0.441        # D-030, POOLED over the whole panel, not per pair
REPLICATE_CEILING = 0.7578    # D-057, measured from a true replicate
PROTO5_TARGETS = {"BRCA1", "HNRNPU", "MED12"}


def load_skill():
    """Import the skill beside this file by PATH. `-P` keeps the script's own
    directory off sys.path -- that is the flag that stops a planted json.py in a
    data folder from running on `import json` -- so the skill must be loaded
    explicitly rather than by a bare import."""
    spec = importlib.util.spec_from_file_location(
        "evo_witness", os.path.join(HERE, "evo_witness.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


# ---------------------------------------------------------------- small statistics

def ranks(v):
    """Average ranks, ties shared. Ties matter: a rank sum over a predictor with many
    equal values would otherwise be decided by row order, which is the tie-breaking
    artefact `features/baseline.py` guards against explicitly (its `evaluate` refuses
    to score a constant predictor for exactly this reason)."""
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


def spearman(x, y):
    if len(x) < 3:
        return None
    rx, ry = ranks(list(x)), ranks(list(y))
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return None if dx == 0 or dy == 0 else round(num / (dx * dy), 4)


def summ(v):
    v = [x for x in v if x is not None]
    if not v:
        return {"mean": None, "n": 0}
    return {"mean": round(statistics.fmean(v), 4), "n": len(v),
            "median": round(statistics.median(v), 4),
            "sd": round(statistics.stdev(v), 4) if len(v) > 1 else None,
            "min": round(min(v), 4), "max": round(max(v), 4)}


# ---------------------------------------------------------------- feature helpers

def is_buried(r, require_confident=True):
    rsa, pl = fnum(r, "rsa"), fnum(r, "plddt")
    if rsa is None:
        return False
    if require_confident and (pl is None or pl < PLDDT_MIN):
        return False
    return rsa < RSA_BURIED_THRESHOLD


def buried_polar_introduction(r, require_confident=True):
    """The D-306 mechanism term, computed the way `features/baseline.py` itself
    computes it: a polar group forced into the greasy core. `hydropathy_delta < -3`
    is the baseline's own cut (its term 3, second clause), and its burial test
    already requires pLDDT >= 70."""
    dh = fnum(r, "hydropathy_delta")
    return is_buried(r, require_confident) and dh is not None and dh < -3


# ---------------------------------------------------------------- the pair machinery

def build_pairs(rows, thr, cons_of, restrict=None, missense_only=True,
                exclude_genes=(), impute_abstained=False):
    """One pair = one (gene, editor, cell_line).

    `restrict` is a row predicate applied BEFORE the gate, so the gate is re-applied
    to whatever subset survived. That is the whole discipline of readouts (2), (3)
    and (4): all three are computed on THE SAME ROWS of THE SAME pairs, and the
    5-fatal/20-total gate is honoured on that subset rather than inherited from the
    full pair. Inheriting it would let a pair be scored on four fatal calls.

    `impute_abstained` fills an abstained row with the pair's MEDIAN score, which
    ranks it in the middle rather than dropping it; that is readout (1), and it
    keeps the pair set from changing. With it False an abstained row must already
    have been removed by `restrict`, and the pair is refused rather than guessed.
    """
    groups = defaultdict(list)
    for r in rows:
        if missense_only and fbool(r, "is_stop_gain"):
            continue
        if r["gene"] in exclude_genes:
            continue
        if restrict is not None and not restrict(r):
            continue
        groups[(r["gene"], r["editor"], r["cell_line"])].append(r)

    out = []
    for (gene, ed, cl), grp in sorted(groups.items()):
        t = thr.get((ed, cl))
        if not t:
            continue
        cut = t["threshold_lfc"]
        truth = [fnum(r, "lfc_mean") is not None and fnum(r, "lfc_mean") < cut
                 for r in grp]
        n_fatal = sum(truth)
        if not (n_fatal >= MIN_FATAL_TO_SCORE and len(grp) >= MIN_TOTAL_TO_SCORE
                and n_fatal < len(grp)):
            continue

        raw = [cons_of(r) for r in grp]
        n_abst = sum(1 for c in raw if c is None)
        if impute_abstained:
            have = [c for c in raw if c is not None]
            if not have:
                continue
            med = statistics.median(have)
            cons = [med if c is None else c for c in raw]
        else:
            if n_abst:
                continue
            cons = raw

        phys = [score_physics(r)[0] for r in grp]
        rsum = [a + b for a, b in zip(ranks(cons), ranks(phys))]
        out.append({
            "gene": gene, "editor": ed, "cell_line": cl,
            "n": len(grp), "n_fatal": n_fatal, "n_abstained": n_abst,
            "abstention_fraction": round(n_abst / len(grp), 4),
            "protein_length": fnum(grp[0], "protein_length"),
            "threshold_lfc": cut,
            "scores": {"evolution": evaluate(cons, truth),
                       "physics": evaluate(phys, truth),
                       "ranksum": evaluate(rsum, truth)}})
    return out


def common(pairs, names):
    """A mean over 105 pairs and a mean over 123 pairs are different quantities, and
    the pairs that drop out are those where a predictor was CONSTANT -- not a random
    subset, but the pairs whose alignment columns were all declared unusable.
    Restricts to the pairs where every named predictor is defined."""
    return [p for p in pairs
            if all(p["scores"].get(n) and p["scores"][n].get("mcc") is not None
                   for n in names)]


def mean_of(pairs, name):
    return summ([p["scores"][name]["mcc"] for p in pairs
                 if p["scores"].get(name)
                 and p["scores"][name].get("mcc") is not None])


def paired_delta(pairs, a, b):
    """The per-pair difference, which is the only comparison that respects the
    pairing. The SPREAD of those differences is the quantity the registered success
    criterion is stated against, so it is returned beside the mean rather than left
    for a reader to assume."""
    d = [p["scores"][a]["mcc"] - p["scores"][b]["mcc"] for p in pairs]
    if not d:
        return None
    m = statistics.fmean(d)
    sd = statistics.stdev(d) if len(d) > 1 else None
    se = sd / math.sqrt(len(d)) if sd else None
    return {"n_pairs": len(d), "mean_delta": round(m, 4),
            "median_delta": round(statistics.median(d), 4),
            "sd_of_per_pair_delta": round(sd, 4) if sd else None,
            "standard_error_of_mean_delta": round(se, 4) if se else None,
            "ci95_of_mean_delta": ([round(m - 1.96 * se, 4), round(m + 1.96 * se, 4)]
                                   if se else None),
            "pairs_a_better": sum(1 for x in d if x > 0),
            "pairs_b_better": sum(1 for x in d if x < 0),
            "pairs_tied": sum(1 for x in d if x == 0)}


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--json", default=OUT_JSON)
    ap.add_argument("--cells", default=OUT_CELLS)
    a = ap.parse_args()

    bar = "=" * 78
    print(bar)
    print("SUCCESS AND FAILURE, REGISTERED BEFORE THE RESULTS BELOW")
    print("  SUCCESS: (2) exceeds (3) by MORE THAN THE PER-PAIR SPREAD, at a small")
    print("           abstention fraction, surviving variant type, length and RSA band.")
    print("  FAILURE: (2) does not exceed (3) -> this track delivered no score gain,")
    print("           and the report says so in one line at the top.")
    print(bar)

    skill = load_skill()
    by_change, cuts, meta = skill.load_table()
    rows = list(csv.DictReader(open(FEATURES, newline="")))
    thr = control_thresholds()
    print(f"\nrows={len(rows)}  genes={len({r['gene'] for r in rows})}  "
          f"editor/cell-line control thresholds={len(thr)}")
    print(f"lookup table: {meta['n_changes']} changes, {meta['n_genes']} genes, "
          f"{meta['n_usable']} clear the depth gate, sha256 {meta['sha256'][:12]}...")

    # The evolutionary answer per DISTINCT CHANGE, computed once. A change measured
    # in six editor/cell-line combinations gets the same answer six times, because
    # the witness cannot see the cell line; computing it per row would pretend
    # otherwise.
    cache = {}

    def rec_of(r):
        k = (r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"])
        if k not in cache:
            cache[k] = by_change.get(k)
        return cache[k]

    def cons_of(r):
        rec = rec_of(r)
        return rec["jsd"] if (rec and skill.depth_ok(rec)) else None

    def kept(r):
        return cons_of(r) is not None

    # ------------------------------------------------- (1) all rows
    pairs_all = build_pairs(rows, thr, cons_of, impute_abstained=True)
    all_cp = common(pairs_all, ["evolution", "physics"])
    r1, r1p = mean_of(all_cp, "evolution"), mean_of(all_cp, "physics")
    d13 = paired_delta(all_cp, "evolution", "physics")

    # ------------------------------------------------- (2) (3) (4) non-abstained
    pairs_keep = build_pairs(rows, thr, cons_of, restrict=kept)
    keep_cp = common(pairs_keep, ["evolution", "physics", "ranksum"])
    r2 = mean_of(keep_cp, "evolution")
    r3 = mean_of(keep_cp, "physics")
    r4 = mean_of(keep_cp, "ranksum")
    d23 = paired_delta(keep_cp, "evolution", "physics")
    d43 = paired_delta(keep_cp, "ranksum", "physics")

    miss_rows = [r for r in rows if not fbool(r, "is_stop_gain")]
    n_abst_rows = sum(1 for r in miss_rows if not kept(r))
    abst_frac = n_abst_rows / len(miss_rows)
    n_rows_full = sum(p["n"] for p in all_cp)
    n_rows_keep = sum(p["n"] for p in keep_cp)

    exceeds = bool(d23 and d23["mean_delta"] > 0)
    beats_spread = bool(d23 and d23["sd_of_per_pair_delta"] is not None
                        and d23["mean_delta"] > d23["sd_of_per_pair_delta"])

    print("\n" + bar)
    print("THE FOUR NUMBERS -- one evaluator, missense only, 5-fatal/20-total gate")
    print(f"POOLED ceiling {POOLED_CEILING:+.4f} (D-030, pooled over the panel, NOT per "
          f"pair); replicate ceiling {REPLICATE_CEILING:+.4f} (D-057)")
    print(bar)
    print(f"(1) evolution, ALL rows (abstentions at pair median)   "
          f"{r1['mean']:+.4f}   {r1['n']} pairs")
    print(f"    physics on those same ALL rows                     "
          f"{r1p['mean']:+.4f}   {r1p['n']} pairs   (delta {d13['mean_delta']:+.4f})")
    print(f"(2) evolution, NON-ABSTAINED rows only                 "
          f"{r2['mean']:+.4f}   {r2['n']} pairs")
    print(f"    abstention fraction {abst_frac:.1%} of missense rows "
          f"({n_abst_rows} of {len(miss_rows)}); inside scored pairs "
          f"{n_rows_keep} of {n_rows_full} rows retained")
    print(f"(3) PHYSICS on THOSE SAME non-abstained rows           "
          f"{r3['mean']:+.4f}   {r3['n']} pairs   <<< THE CONTROL")
    print(f"(4) UNFITTED equal-weight rank sum of the two          "
          f"{r4['mean']:+.4f}   {r4['n']} pairs")
    print(f"\n    (2) minus (3), paired: {d23['mean_delta']:+.4f}   "
          f"per-pair spread sd {d23['sd_of_per_pair_delta']}, "
          f"se {d23['standard_error_of_mean_delta']}, "
          f"95% CI {d23['ci95_of_mean_delta']}")
    print(f"    sign test: evolution better on {d23['pairs_a_better']} pairs, "
          f"physics better on {d23['pairs_b_better']}, tied {d23['pairs_tied']}")
    print(f"    (4) minus (3), paired: {d43['mean_delta']:+.4f}   "
          f"(better on {d43['pairs_a_better']}, worse on {d43['pairs_b_better']})")
    print(f"\n    VERDICT: {'(2) EXCEEDS (3)' if exceeds else '(2) DOES NOT EXCEED (3)'}"
          f" -- {'gain exceeds the per-pair spread' if beats_spread else 'THE REGISTERED FAILURE CONDITION IS MET'}")
    print(f"    orientation against the POOLED ceiling: evolution "
          f"{r2['mean'] / POOLED_CEILING:.1%}, physics {r3['mean'] / POOLED_CEILING:.1%} "
          f"(a per-pair mean and a pooled ceiling are DIFFERENT QUANTITIES)")

    # ------------------------------------------------- confound 1: variant type
    pairs_sg = build_pairs(rows, thr, cons_of, restrict=kept, missense_only=False)
    sg_cp = common(pairs_sg, ["evolution", "physics"])
    sgf, ev_v, ph_v = [], [], []
    for p in sg_cp:
        grp = [r for r in rows if r["gene"] == p["gene"] and r["editor"] == p["editor"]
               and r["cell_line"] == p["cell_line"] and kept(r)]
        fatal = [r for r in grp if fnum(r, "lfc_mean") is not None
                 and fnum(r, "lfc_mean") < p["threshold_lfc"]]
        if not fatal:
            continue
        sgf.append(sum(1 for r in fatal if fbool(r, "is_stop_gain")) / len(fatal))
        ev_v.append(p["scores"]["evolution"]["mcc"])
        ph_v.append(p["scores"]["physics"]["mcc"])
    vt = {
        "missense_only_the_headline": {"evolution": r2, "physics": r3,
                                       "paired_delta": d23},
        "all_changes_including_stop_gains": {
            "evolution": mean_of(sg_cp, "evolution"),
            "physics": mean_of(sg_cp, "physics"),
            "paired_delta": paired_delta(sg_cp, "evolution", "physics")},
        "rho_per_pair_mcc_vs_stopgain_fraction_of_the_FATAL_set": {
            "evolution": spearman(ev_v, sgf), "physics": spearman(ph_v, sgf),
            "n_pairs": len(sgf),
            "reference": "D-023 measured physics at +0.567 for the fatal-set "
                         "fraction and only +0.035 for the all-changes fraction; a "
                         "high value means the score is partly recognising which "
                         "genes' truncations are lethal, which is gene reputation "
                         "and not residue reasoning"},
    }
    print("\n" + "-" * 78)
    print("CONFOUND 1 of 4 -- VARIANT TYPE: is this a stop-gain detector in disguise?")
    print("-" * 78)
    ac = vt["all_changes_including_stop_gains"]
    print(f"  missense only (the headline): evolution {r2['mean']:+.4f}  "
          f"physics {r3['mean']:+.4f}  delta {d23['mean_delta']:+.4f}  n={r2['n']}")
    print(f"  all changes incl. stop-gains: evolution {ac['evolution']['mean']}  "
          f"physics {ac['physics']['mean']}  "
          f"delta {ac['paired_delta']['mean_delta'] if ac['paired_delta'] else None}  "
          f"n={ac['evolution']['n']}")
    rr = vt["rho_per_pair_mcc_vs_stopgain_fraction_of_the_FATAL_set"]
    print(f"  rho(per-pair MCC, stop-gain fraction of the FATAL set) over "
          f"{rr['n_pairs']} pairs: evolution {rr['evolution']}, physics {rr['physics']}")
    print(f"  (D-023 measured physics at +0.567 on its own pair set.)")

    # ------------------------------------------------- confound 2: protein length
    L = [(p, math.log10(p["protein_length"])) for p in keep_cp if p["protein_length"]]
    lenchk = {
        "n_pairs": len(L),
        "rho_evolution_mcc_vs_log10_length": spearman(
            [p["scores"]["evolution"]["mcc"] for p, _ in L], [x for _, x in L]),
        "rho_physics_mcc_vs_log10_length": spearman(
            [p["scores"]["physics"]["mcc"] for p, _ in L], [x for _, x in L]),
        "rho_DELTA_vs_log10_length": spearman(
            [p["scores"]["evolution"]["mcc"] - p["scores"]["physics"]["mcc"]
             for p, _ in L], [x for _, x in L]),
        "reference": "D-038: every per-gene criterion this project built turned out "
                     "to be downstream of protein length, which correlates +0.844 "
                     "with fatal-pair count, and nine conclusions were retracted",
        "terciles": [],
    }
    if len(L) >= 9:
        srt = sorted(L, key=lambda t: t[1])
        n3 = len(srt) // 3
        for lab, tt in zip(("short", "mid", "long"),
                           (srt[:n3], srt[n3:2 * n3], srt[2 * n3:])):
            lenchk["terciles"].append({
                "band": lab, "n_pairs": len(tt),
                "aa_range": [int(min(p["protein_length"] for p, _ in tt)),
                             int(max(p["protein_length"] for p, _ in tt))],
                "evolution": round(statistics.fmean(
                    [p["scores"]["evolution"]["mcc"] for p, _ in tt]), 4),
                "physics": round(statistics.fmean(
                    [p["scores"]["physics"]["mcc"] for p, _ in tt]), 4),
                "delta": round(statistics.fmean(
                    [p["scores"]["evolution"]["mcc"] - p["scores"]["physics"]["mcc"]
                     for p, _ in tt]), 4)})
    print("\n" + "-" * 78)
    print("CONFOUND 2 of 4 -- PROTEIN LENGTH (D-038: nine retractions, rho +0.844)")
    print("-" * 78)
    print(f"  rho(evolution MCC, log10 length) {lenchk['rho_evolution_mcc_vs_log10_length']}   "
          f"rho(physics, log10 length) {lenchk['rho_physics_mcc_vs_log10_length']}   "
          f"rho(DELTA, log10 length) {lenchk['rho_DELTA_vs_log10_length']}   "
          f"n={lenchk['n_pairs']}")
    for t in lenchk["terciles"]:
        print(f"    {t['band']:>5} ({t['aa_range'][0]}-{t['aa_range'][1]} aa, "
              f"n={t['n_pairs']}): evolution {t['evolution']:+.4f}  "
              f"physics {t['physics']:+.4f}  delta {t['delta']:+.4f}")

    # ------------------------------------------------- confound 3: RSA band
    bands = {
        "buried_rsa_lt_0.25_plddt_ge_70":
            lambda r: kept(r) and is_buried(r, True),
        "exposed_rsa_ge_0.25_plddt_ge_70":
            lambda r: (kept(r) and fnum(r, "rsa") is not None
                       and fnum(r, "plddt") is not None
                       and fnum(r, "plddt") >= PLDDT_MIN
                       and fnum(r, "rsa") >= RSA_BURIED_THRESHOLD),
        "no_confident_structure_plddt_lt_70_or_missing":
            lambda r: (kept(r) and (fnum(r, "rsa") is None
                                    or fnum(r, "plddt") is None
                                    or fnum(r, "plddt") < PLDDT_MIN)),
    }
    rsachk = []
    print("\n" + "-" * 78)
    print("CONFOUND 3 of 4 -- RSA BAND: is the evolutionary score just burial?")
    print("  Inside a band burial cannot vary, so anything the score still achieves")
    print("  is not burial. If it is FLAT across bands, the two tracks are ONE witness.")
    print("-" * 78)
    for name, pred in bands.items():
        bcp = common(build_pairs(rows, thr, cons_of, restrict=pred),
                     ["evolution", "physics"])
        ev, ph = mean_of(bcp, "evolution"), mean_of(bcp, "physics")
        d = paired_delta(bcp, "evolution", "physics")
        n_band = sum(1 for r in miss_rows if pred(r))
        rsachk.append({"band": name, "n_missense_rows_in_band": n_band,
                       "n_pairs": ev["n"], "evolution": ev, "physics": ph,
                       "paired_delta": d})
        print(f"  {name}")
        print(f"    {n_band} rows, {ev['n']} pairs: evolution {ev['mean']}  "
              f"physics {ph['mean']}  delta "
              f"{d['mean_delta'] if d else 'undefined'}")
    print("  A band with few pairs cannot distinguish 'the score fails here' from")
    print("  'this band has no measurable signal for anything' -- the D-040 error.")

    # ------------------------------------------------- confound 4: per protein
    per_gene = defaultdict(list)
    for p in keep_cp:
        per_gene[p["gene"]].append(p)
    genechk = []
    for g, ps in sorted(per_gene.items()):
        d = paired_delta(ps, "evolution", "physics")
        genechk.append({"gene": g, "n_pairs": len(ps),
                        "n_fatal_total": sum(p["n_fatal"] for p in ps),
                        "n_rows_total": sum(p["n"] for p in ps),
                        "evolution": mean_of(ps, "evolution")["mean"],
                        "physics": mean_of(ps, "physics")["mean"],
                        "delta": d["mean_delta"] if d else None})
    n_win = sum(1 for g in genechk if g["delta"] is not None and g["delta"] > 0)
    print("\n" + "-" * 78)
    print("CONFOUND 4 of 4 -- PER PROTEIN. A gain that is pooled but absent per")
    print("  protein is gene reputation: D-013's agent scored 0.30 by recognising")
    print("  which genes are famously essential, and no experiment it ran counted.")
    print("-" * 78)
    print(f"  genes where evolution beats physics: {n_win} of {len(genechk)}")
    print(f"  {'gene':<10}{'pairs':>6}{'rows':>6}{'fatal':>7}{'evolution':>11}"
          f"{'physics':>10}{'delta':>9}")
    for g in sorted(genechk, key=lambda x: -(x["delta"] if x["delta"] is not None else -9)):
        print(f"  {g['gene']:<10}{g['n_pairs']:>6}{g['n_rows_total']:>6}"
              f"{g['n_fatal_total']:>7}{g['evolution']:>+11.4f}"
              f"{g['physics']:>+10.4f}{g['delta']:>+9.4f}")

    # ------------------------------------------------- leakage control
    nl_cp = common(build_pairs(rows, thr, cons_of, restrict=kept,
                               exclude_genes=PROTO5_TARGETS),
                   ["evolution", "physics"])
    noleak = {"n_pairs": mean_of(nl_cp, "evolution")["n"],
              "evolution": mean_of(nl_cp, "evolution"),
              "physics": mean_of(nl_cp, "physics"),
              "paired_delta": paired_delta(nl_cp, "evolution", "physics"),
              "genes_removed": sorted(PROTO5_TARGETS),
              "how_the_names_are_known":
                  "from the FILE NAMES in ffff-proto5's private/ directory; no file "
                  "in it was opened, nothing was tuned per gene, and the box was "
                  "never run"}
    print("\n" + "-" * 78)
    print("LEAKAGE CONTROL -- the same comparison with proto5's three target genes gone")
    print("-" * 78)
    print(f"  evolution {noleak['evolution']['mean']}  physics {noleak['physics']['mean']}  "
          f"delta {noleak['paired_delta']['mean_delta']}  on {noleak['n_pairs']} pairs")

    # ------------------------------------------------- SECOND READOUT
    print("\n" + bar)
    print("SECOND READOUT -- the agenda's disagreement cells, WITH DENOMINATORS")
    print(bar)
    scored = {(p["gene"], p["editor"], p["cell_line"]) for p in keep_cp}
    srows = [r for r in miss_rows
             if (r["gene"], r["editor"], r["cell_line"]) in scored and kept(r)]

    # The physics call inside each pair, at the pair's own budget-matched cut -- the
    # operating point features/baseline.py uses, so no new cut is invented here.
    phys_pos = set()
    for key in scored:
        grp = [r for r in srows
               if (r["gene"], r["editor"], r["cell_line"]) == key]
        if not grp:
            continue
        t = thr[(key[1], key[2])]["threshold_lfc"]
        n_pos = sum(1 for r in grp if fnum(r, "lfc_mean") is not None
                    and fnum(r, "lfc_mean") < t)
        sc = [score_physics(r)[0] for r in grp]
        for i in sorted(range(len(grp)), key=lambda i: -sc[i])[:n_pos]:
            phys_pos.add(id(grp[i]))

    def ev_verdict(r):
        rec = rec_of(r)
        if not rec or not skill.depth_ok(rec):
            return "no_evolutionary_evidence"
        gcut = cuts.get(r["gene"])
        conserved = gcut is not None and rec["jsd"] >= gcut
        slo = rec["subst_logodds"]
        slo_ok = (slo is None) or (slo < skill.SUBST_LOGODDS_CUT)
        return "fatal_by_evolution" if (conserved and slo_ok) else "tolerated_by_evolution"

    def is_fatal_row(r):
        t = thr[(r["editor"], r["cell_line"])]["threshold_lfc"]
        return fnum(r, "lfc_mean") is not None and fnum(r, "lfc_mean") < t

    grid = defaultdict(lambda: {"n": 0, "f": 0})
    for r in srows:
        k = ("physics_fatal" if id(r) in phys_pos else "physics_tolerated",
             ev_verdict(r))
        grid[k]["n"] += 1
        grid[k]["f"] += bool(is_fatal_row(r))
    total = sum(c["n"] for c in grid.values())
    base_fatal = sum(c["f"] for c in grid.values())
    print(f"\n{total} missense rows inside the {len(keep_cp)} scored pairs, "
          f"{base_fatal} fatal ({base_fatal / total:.2%} base rate)")
    print("physics call = the pair's own budget-matched cut (baseline.py's operating point)\n")
    print(f"{'physics':<18}{'evolution':<26}{'rows':>6}{'% rows':>8}"
          f"{'fatal':>7}{'fatal rate':>12}{'vs base':>9}")
    agenda = []
    for k in sorted(grid, key=lambda k: -grid[k]["n"]):
        c = grid[k]
        fr = c["f"] / c["n"]
        agenda.append({"physics": k[0], "evolution": k[1], "n_rows": c["n"],
                       "frac_of_rows": round(c["n"] / total, 4),
                       "n_fatal": c["f"], "fatal_rate": round(fr, 4),
                       "enrichment_vs_base_rate": round(fr / (base_fatal / total), 3)})
        print(f"{k[0]:<18}{k[1]:<26}{c['n']:>6}{c['n'] / total:>7.1%}"
              f"{c['f']:>7}{fr:>11.2%}{fr / (base_fatal / total):>8.2f}x")

    # ---- CELL 1, the input audit
    bpi_conf = [r for r in srows if buried_polar_introduction(r, True)]
    bpi_loose = [r for r in srows if buried_polar_introduction(r, False)]
    cell1 = [r for r in bpi_conf if ev_verdict(r) == "tolerated_by_evolution"]
    cell1a = [r for r in bpi_conf if ev_verdict(r) == "fatal_by_evolution"]

    def audit_set(rs, label):
        if not rs:
            return {"label": label, "n_rows": 0}
        pl = [fnum(r, "plddt") for r in rs if fnum(r, "plddt") is not None]
        ns = [rec_of(r)["n_species_in_column"] for r in rs]
        gf = [rec_of(r)["gap_frac"] for r in rs]
        nal = [rec_of(r)["n_seqs_in_alignment"] for r in rs]
        nf = sum(1 for r in rs if is_fatal_row(r))
        return {"label": label, "n_rows": len(rs), "n_fatal": nf,
                "fatal_rate": round(nf / len(rs), 4),
                "plddt_median": round(statistics.median(pl), 1) if pl else None,
                "plddt_min": round(min(pl), 1) if pl else None,
                "frac_plddt_70_to_90": round(sum(1 for x in pl if x < 90) / len(pl), 4) if pl else None,
                "n_species_median": round(statistics.median(ns), 1),
                "n_species_min": round(min(ns), 1),
                "gap_frac_median": round(statistics.median(gf), 4),
                "alignment_rows_median": round(statistics.median(nal), 1),
                "top_genes": dict(sorted(
                    ((g, sum(1 for r in rs if r["gene"] == g))
                     for g in {r["gene"] for r in rs}), key=lambda kv: -kv[1])[:8])}

    a1 = audit_set(cell1, "CELL 1: buried polar introduction, evolution says TOLERATED")
    a2 = audit_set(cell1a, "agreement: buried polar introduction, evolution says FATAL")
    panel = audit_set(srows, "all scored non-abstained missense rows (the yardstick)")

    print("\n" + "-" * 78)
    print("CELL 1 OF THE AGENDA -- it audits an INPUT, not a conclusion")
    print("-" * 78)
    print(f"  buried polar introductions among the {len(srows)} scored "
          f"non-abstained missense rows:")
    print(f"    {len(bpi_conf)} with a CONFIDENT predicted structure "
          f"(pLDDT >= {PLDDT_MIN:.0f}, baseline.py's own rule)")
    print(f"    {len(bpi_loose)} if pLDDT is ignored, so {len(bpi_loose) - len(bpi_conf)} "
          f"burial calls would rest on a predicted")
    print(f"      structure the model is NOT confident in")
    print(f"  -> The 'burial call is wrong because pLDDT is low' route is CLOSED BY")
    print(f"     CONSTRUCTION for the confident rows: features/baseline.py already")
    print(f"     requires pLDDT >= {PLDDT_MIN:.0f} before it calls anything buried. The")
    print(f"     ALIGNMENT is therefore the remaining checkable cause, and it is")
    print(f"     measured below against the panel yardstick.")
    for x in (a1, a2, panel):
        if not x["n_rows"]:
            print(f"\n  {x['label']}: 0 rows")
            continue
        print(f"\n  {x['label']}")
        print(f"    rows {x['n_rows']}, fatal {x['n_fatal']} ({x['fatal_rate']:.2%})")
        print(f"    pLDDT median {x['plddt_median']} (min {x['plddt_min']}), "
              f"fraction in the 70-90 band {x['frac_plddt_70_to_90']:.1%}")
        print(f"    alignment: species median {x['n_species_median']} "
              f"(min {x['n_species_min']}), gap fraction median "
              f"{x['gap_frac_median']}, alignment rows median "
              f"{x['alignment_rows_median']}")
        print(f"    genes: {x['top_genes']}")

    # ------------------------------------------------- the calibration file
    # Panel-wide physics cut: the value that makes the number of predicted-fatal rows
    # equal the number of actually-fatal rows over the scored rows. It spends a
    # COUNT, not individual labels, which is the same operating point baseline.py
    # defends; it is recorded here so the per-change skill has a fixed, published
    # cut rather than inventing one.
    pscores = sorted((score_physics(r)[0] for r in srows), reverse=True)
    phys_cut = pscores[min(base_fatal, len(pscores) - 1)]
    cell_rates = {}
    for e in agenda:
        # keyed exactly as evo_witness.audit() names its cells, so the skill can
        # look its own cell up without a second naming convention to keep in step
        if e["evolution"] == "no_evolutionary_evidence":
            k = "evolution_abstained"
        elif e["physics"] == "physics_fatal" and e["evolution"] == "fatal_by_evolution":
            k = "both_fatal"
        elif e["physics"] == "physics_tolerated" and e["evolution"] == "tolerated_by_evolution":
            k = "both_tolerated"
        elif e["physics"] == "physics_fatal":
            k = "physics_only"
        else:
            k = "evolution_only"
        cell_rates[k] = {"n_rows": e["n_rows"], "n_fatal": e["n_fatal"],
                         "fatal_rate": e["fatal_rate"],
                         "enrichment_vs_base_rate": e["enrichment_vs_base_rate"],
                         "measured_on": "the 47-gene panel's scored non-abstained "
                                        "missense rows, which INCLUDE proto5's three "
                                        "target genes",
                         "caveat": "the negative class is contaminated by changes "
                                   "that were never edited (D-045), so a fatal rate "
                                   "is a lower bound on the fatal fraction of rows "
                                   "that were actually edited"}
    cell_rates["cell1_buried_polar_introduction_but_evolution_tolerates"] = {
        "n_rows": a1["n_rows"], "n_fatal": a1.get("n_fatal"),
        "fatal_rate": a1.get("fatal_rate"),
        "panel_base_rate": round(base_fatal / total, 4),
        "measured_on": "scored non-abstained missense rows with a confident buried "
                       "polar introduction",
    }
    cell_rates["buried_polar_introduction_and_evolution_agrees"] = {
        "n_rows": a2["n_rows"], "n_fatal": a2.get("n_fatal"),
        "fatal_rate": a2.get("fatal_rate"),
        "panel_base_rate": round(base_fatal / total, 4),
    }
    cells_out = {
        "_meta": {"written_by": "aiscientist/skills/evo_witness_score.py",
                  "lookup_table_sha256": meta["sha256"],
                  "n_scored_pairs": len(keep_cp), "n_scored_rows": total,
                  "panel_fatal_base_rate": round(base_fatal / total, 4),
                  "test_box_touched": False},
        "physics_panel_cut": round(float(phys_cut), 4),
        "physics_panel_cut_note":
            "the panel-wide budget-matched cut: the physics score at which the "
            "number of predicted-fatal rows equals the number of actually-fatal "
            "rows over the scored rows. It spends a COUNT, not individual labels, "
            "which is the operating point features/baseline.py defends.",
        "physics_score_percentiles": [round(float(x), 4) for x in pscores],
        "four_numbers": {
            "1_conservation_all_rows_abstentions_filled_at_pair_median": r1["mean"],
            "2_conservation_non_abstained_rows": r2["mean"],
            "3_physics_on_those_same_non_abstained_rows_THE_CONTROL": r3["mean"],
            "4_unfitted_equal_weight_ranksum": r4["mean"],
            "verdict": ("(2) EXCEEDS (3)" if exceeds else
                        "(2) DOES NOT EXCEED (3): the registered FAILURE condition "
                        "is met and this track delivered no score gain"),
        },
        "cell_rates": cell_rates,
    }
    os.makedirs(os.path.dirname(a.cells), exist_ok=True)
    with open(a.cells, "w") as fh:
        json.dump(cells_out, fh, indent=1)

    out = {
        "_meta": {
            "evaluator": "features/baseline.py evaluate/mcc/confusion/"
                         "control_thresholds/score_physics, imported unchanged",
            "gate": f"fatal >= {MIN_FATAL_TO_SCORE} and total >= {MIN_TOTAL_TO_SCORE}",
            "unit": "one pair = one gene x editor x cell line",
            "missense_only": True,
            "pooled_ceiling": POOLED_CEILING,
            "pooled_ceiling_note": "D-030, POOLED over the whole panel; NOT a "
                                   "per-pair ceiling, so a percentage of it is "
                                   "orientation and not a matched fraction",
            "replicate_ceiling": REPLICATE_CEILING,
            "replicate_ceiling_note": "D-057, measured from a true replicate",
            "lookup_table_sha256": meta["sha256"],
            "test_box_ffff_proto5_touched": False,
            "validation_box_ffff_val_exists": False,
        },
        "registered_success_criterion":
            "(2) exceeds (3) by more than the per-pair spread, at a small abstention "
            "fraction, surviving variant type, length adjustment and RSA band",
        "four_numbers": {
            "1_evolution_all_rows_abstentions_filled": r1,
            "1b_physics_on_those_same_all_rows": r1p,
            "1c_paired_delta": d13,
            "2_evolution_non_abstained_rows": r2,
            "3_PHYSICS_ON_THOSE_SAME_ROWS_the_control": r3,
            "4_unfitted_equal_weight_ranksum": r4,
            "abstention_fraction_of_missense_rows": round(abst_frac, 4),
            "n_abstained_missense_rows": n_abst_rows,
            "n_missense_rows": len(miss_rows),
            "rows_retained_inside_scored_pairs": n_rows_keep,
            "rows_in_scored_pairs_before_restriction": n_rows_full,
            "paired_delta_2_minus_3": d23,
            "paired_delta_4_minus_3": d43,
            "VERDICT": ("(2) EXCEEDS (3)" if exceeds
                        else "(2) DOES NOT EXCEED (3)"),
            "gain_exceeds_per_pair_spread": beats_spread,
        },
        "confound_1_variant_type": vt,
        "confound_2_protein_length": lenchk,
        "confound_3_rsa_band": rsachk,
        "confound_4_per_protein": genechk,
        "leakage_control_proto5_targets_removed": noleak,
        "second_readout_agenda_cells": agenda,
        "second_readout_cell1_input_audit": {
            "n_buried_polar_introduction_confident_plddt_ge_70": len(bpi_conf),
            "n_buried_polar_introduction_ignoring_plddt": len(bpi_loose),
            "note": "features/baseline.py requires pLDDT >= 70 before calling a "
                    "residue buried, so for the confident rows the low-pLDDT "
                    "explanation is closed by construction and the alignment is "
                    "what remains to check",
            "disagreement": a1, "agreement": a2, "panel_yardstick": panel,
        },
        "per_pair_non_abstained": [
            {"gene": p["gene"], "editor": p["editor"], "cell_line": p["cell_line"],
             "n_rows": p["n"], "n_fatal": p["n_fatal"],
             "protein_length": p["protein_length"],
             "evolution_mcc": p["scores"]["evolution"]["mcc"],
             "physics_mcc": p["scores"]["physics"]["mcc"],
             "ranksum_mcc": p["scores"]["ranksum"]["mcc"],
             "delta": round(p["scores"]["evolution"]["mcc"]
                            - p["scores"]["physics"]["mcc"], 4)}
            for p in sorted(keep_cp,
                            key=lambda p: -(p["scores"]["evolution"]["mcc"]
                                            - p["scores"]["physics"]["mcc"]))],
        "per_pair_all_rows": [
            {"gene": p["gene"], "editor": p["editor"], "cell_line": p["cell_line"],
             "n_rows": p["n"], "n_fatal": p["n_fatal"],
             "n_abstained": p["n_abstained"],
             "abstention_fraction": p["abstention_fraction"],
             "evolution_mcc": p["scores"]["evolution"]["mcc"],
             "physics_mcc": p["scores"]["physics"]["mcc"]}
            for p in all_cp],
    }
    with open(a.json, "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"\nwrote {os.path.relpath(a.json, REPO)}")
    print(f"wrote {os.path.relpath(a.cells, REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
