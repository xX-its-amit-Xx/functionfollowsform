r"""Score `evo_conservation` - on VALIDATION genes, and on the test box's three
genes exactly once, side by side.

    cd D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform
    python -P aiscientist/skills/evo_conservation_score.py

WHY THIS IS A SEPARATE FILE. The skill must not contain a label, a truth column or
a path into any sandbox. This script holds all of that and never writes back into
the skill or its table, so the skill stays a pure function of the alignments.

-------------------------------------------------------------------------------
THE VALIDATION / TEST SPLIT ACTUALLY USED, AND ITS LIMIT, STATED FIRST
-------------------------------------------------------------------------------
`aiscientist/HIERARCHY.md` asks for a validation box `ffff-val` with targets
disjoint from the test box `ffff-proto5` (BRCA1, HNRNPU, MED12).
**CORRECTED 2026-12-10 (D-559): ffff-val EXISTS, and has since tick 9 - it is the box
this project is scored on, with targets EEF2, NF1 and FBXO42. The sentence that stood
here was true when written and stale for over 450 ticks. It was the ELEVENTH such
site: ten were corrected earlier the same day, and this one was caught minutes later
by the sentinel added for exactly this wording - which is what a sentinel is for.
What survives is the narrower true point: this skill's own table covers none of
ffff-val's three genes (D-105), so it was never tuned on them.** The claim as written
was: ~~ffff-val does not exist yet - it is an open item in `aiscientist/BACKLOG.md`
("Build ffff-val ... Blocks all skill tuning"), and `starter/sandboxes/` holds
ffff-proto, proto2, proto3, proto4, proto5 and two skeletons, with no ffff-val among
them.~~ So the split is applied at the GENE level over the project's own curated
screen table instead:

  * **VALIDATION = the 44 panel genes that are NOT BRCA1, HNRNPU or MED12.**
    Every number used to describe this skill comes from here.
  * **TEST = BRCA1, HNRNPU and MED12 only**, computed ONCE, in this one script
    run, and reported beside the validation number with nothing changed afterwards.

**What this split does NOT cover, and it matters.** This is not the same thing as
running against the sealed box. It is computed from `features/residue_features.csv`
- the project's own curated table built from the public Hanna 2021 screen, the same
public data `ffff-proto5` was built from - and NOT from that box's `private/`
directory, which was never opened in this unit. The three gene names are known here
from the FILE NAMES in that directory. So "test score" below means "score on the
test box's three target genes, from public data", which is a weaker claim than "the
box's own score": the box holds out particular residues, applies a three-valued
label (0 tolerated / 1 fatal / 2 undetermined, D-045) and scores only the rows the
agent commits to, none of which is reproduced here. It is reported because the gap
between the two columns is the finding HIERARCHY.md asks for, and a weaker version
of that gap is worth more than none.

**Nothing was tuned on either side.** Every constant comes from Q3's registered
default grid point, fixed before any score was computed, and the depth gate was
chosen by the rho +0.8852 / -0.1701 measurement in `Q3-sweep.md`, not by score.
There is no fitting step in this file at all.

-------------------------------------------------------------------------------
THE MEASURE, STATED WITH EVERY NUMBER
-------------------------------------------------------------------------------
Mean Matthews correlation coefficient (MCC) over gene x editor x cell-line pairs,
**missense only** (stop-gains are scored separately and never pooled - D-023),
at the gate **fatal >= 5 and total >= 20**, which is the gate that produced the
+0.091 physics figure (D-038). Within a pair, `features/baseline.py`'s `evaluate()`
is imported and called UNCHANGED: it ranks the pair's changes by the predictor and
calls the top n_fatal of them fatal, so every predictor gets the same budget of
positive calls and none wins by being more trigger-happy. A constant predictor
returns an undefined MCC, never 0.

Three things this measure refuses to do, each one having burned this project:
  * It never compares a mean over one pair set with a mean over another. Every
    comparison below is restricted to the pairs where EVERY predictor compared is
    defined, and that pair count is printed. The naive version flattered
    conservation three separate times in Q3's work.
  * It never quotes an MCC without the pair's fatal-call count beside it. D-308 was
    a physics MCC of +0.586 from a pair with three fatal calls.
  * It never quotes the best grid point. The registered default is quoted and the
    whole 1,280-point grid is published in `Q3-sweep_grid.csv`.

The ceiling quoted throughout is **+0.441, POOLED over the whole panel (D-030)**.
It is not a per-pair ceiling and no per-pair score should be read as a fraction of
it without that caveat. A later replicate-based measurement put the ceiling at
**+0.7578** (D-057, now a backlog repricing job); both are shown so the number is
not silently re-anchored here.

-------------------------------------------------------------------------------
WHAT IS SCORED
-------------------------------------------------------------------------------
  `evo_score`        the skill's continuous `score` - Jensen-Shannon divergence in
                     bits, higher = more constrained column.
  `evo_verdict`      the THREE-VALUED output as a predictor: fatal_by_evolution = 1,
                     tolerated_by_evolution = 0, and abstentions EXCLUDED from the
                     pair rather than filled. This is the structural novelty, and it
                     is scored on its own committed-rows subset, so its pair set
                     differs and is reported separately, never pooled with the rest.
  `physics_only`     the existing physics baseline, imported unchanged, as the
                     commensurability anchor. It must return +0.0906 on its own 123
                     pairs or this harness is not comparable with +0.091 and no
                     comparison may be reported.
  `cons_jsd_q3`      Q3's OWN published JSD column, read straight out of
                     `aiscientist/track1-firstprinciples/Q3-conservation_score.csv`
                     and left blank wherever Q3 left it blank - which is wherever
                     Q3's NEFF FLOOR of 3.0 declared the column unreadable. It is
                     here as the reference point for the one change this skill makes
                     to Q3's recipe, so the cost or gain of swapping the Neff gate
                     for the species gate is visible as a number rather than
                     asserted. NOTE (D-034): it is the SAME alignment measured the
                     SAME way, so it is not a second witness; agreement with
                     `evo_score` would prove the table was built correctly and
                     nothing else.

`evo_score` is therefore NOT expected to equal Q3's published +0.0643: it is the
same estimator read at a different depth gate, over more rows. Both numbers are
printed with their pair counts and neither is presented as the other.
"""
import csv
import json
import math
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "features"))
# `-P` deliberately keeps the script's own directory off sys.path (that is what
# stops a planted json.py in a data folder from running on `import json`), so the
# skill sitting beside this file has to be put on the path explicitly, by name.
sys.path.insert(0, HERE)

from baseline import (PREDICTORS, control_thresholds, evaluate,  # noqa: E402
                      f as fnum)

import evo_conservation as evo  # noqa: E402

FEATURES = os.path.join(REPO, "features", "residue_features.csv")
Q3CSV = os.path.join(REPO, "aiscientist", "track1-firstprinciples",
                     "Q3-conservation_score.csv")
OUT = os.path.join(HERE, "evo_conservation_score.json")

MIN_FATAL, MIN_TOTAL = 5, 20
# Targets of the TEST box ffff-proto5. Known from the FILE NAMES in its private/
# directory; no file inside it was opened and nothing here is tuned per gene.
TEST_GENES = {"BRCA1", "HNRNPU", "MED12"}
POOLED_CEILING = 0.441          # D-030, POOLED over the whole panel
REPLICATE_CEILING = 0.7578      # D-057, measured from a true replicate


def load_rows():
    with open(FEATURES, newline="") as fh:
        return list(csv.DictReader(fh))


def load_q3_jsd():
    """Q3's published JSD per change, blank where Q3's Neff floor declared the column
    unreadable. Loaded with an explicit null: Q3's own spec warns that treating a
    blank estimator field as 0 is a failure mode, because 0 bits of divergence is a
    real and very different statement from 'no column'."""
    out = {}
    if not os.path.exists(Q3CSV):
        return out
    with open(Q3CSV, newline="") as fh:
        for r in csv.DictReader(fh):
            v = r.get("jsd", "")
            out[(r["gene"], int(r["position"]), r["alt_aa"])] = (
                None if v in ("", None) else float(v))
    return out


def pair_table(rows, thr, scores, gene_filter, missense_only=True, drop_na=()):
    """One entry per gene x editor x cell-line pair. Built EXACTLY as
    features/constant_sweep.py builds it for the +0.091 figure, including treating a
    missing lfc_mean as 0.0, so the numbers are commensurable by construction and
    not by argument.

    `drop_na` names predictors for which a row with no value is DROPPED from the
    pair instead of filled with the pair's median. That is how the three-valued
    verdict is scored: an abstention is not a middle-ranked guess, it is a row the
    skill declined, so it leaves the pair.
    """
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        if missense_only and r["is_stop_gain"] == "True":
            continue
        if (not missense_only) and r["is_stop_gain"] != "True":
            continue
        if not gene_filter(r["gene"]):
            continue
        groups[(r["gene"], r["editor"], r["cell_line"])].append(i)

    def missing(x):
        return x is None or (isinstance(x, float) and math.isnan(x))

    out = []
    for (gene, ed, cl), idx in sorted(groups.items()):
        t = thr.get((ed, cl))
        if not t or len(idx) < MIN_TOTAL:
            continue
        cut = t["threshold_lfc"]
        truth = [(fnum(rows[i], "lfc_mean") or 0) < cut for i in idx]
        n_fatal = sum(truth)
        if n_fatal < MIN_FATAL or n_fatal == len(truth):
            continue
        entry = {"gene": gene, "editor": ed, "cell_line": cl,
                 "n_changes": len(idx), "n_fatal": n_fatal,
                 "stopgain_frac_of_fatal": round(
                     sum(1 for i, tr in zip(idx, truth)
                         if tr and rows[i]["is_stop_gain"] == "True")
                     / n_fatal, 4),
                 "scores": {}, "coverage": {}}
        for name, vec in scores.items():
            v = [vec[i] for i in idx]
            finite = [x for x in v if not missing(x)]
            entry["coverage"][name] = round(len(finite) / len(v), 4)
            if name in drop_na:
                keep = [k for k, x in enumerate(v) if not missing(x)]
                if len(keep) < MIN_TOTAL:
                    entry["scores"][name] = None
                    continue
                sub_truth = [truth[k] for k in keep]
                if sum(sub_truth) < MIN_FATAL or sum(sub_truth) == len(sub_truth):
                    entry["scores"][name] = None
                    continue
                entry["scores"][name] = evaluate([v[k] for k in keep], sub_truth)
                entry["scores"][name]["n_committed"] = len(keep)
                continue
            if len(finite) < 2:
                entry["scores"][name] = None
                continue
            fill = statistics.median(finite)
            entry["scores"][name] = evaluate(
                [fill if missing(x) else x for x in v], truth)
        out.append(entry)
    return out


def _key(p):
    return (p["gene"], p["editor"], p["cell_line"])


def mean_mcc(pairs, name, restrict=None):
    sel = pairs if restrict is None else [p for p in pairs if _key(p) in restrict]
    v = [p["scores"][name]["mcc"] for p in sel
         if p["scores"].get(name) and p["scores"][name]["mcc"] is not None]
    if not v:
        return {"mean_mcc": None, "n_pairs": 0,
                "not_comparable": "no pair had a defined MCC for this predictor"}
    return {"mean_mcc": round(statistics.fmean(v), 4), "n_pairs": len(v),
            "median_mcc": round(statistics.median(v), 4),
            "min_mcc": round(min(v), 4), "max_mcc": round(max(v), 4),
            "pct_of_pooled_ceiling_0441":
                round(100 * statistics.fmean(v) / POOLED_CEILING, 1),
            "pct_of_replicate_ceiling_07578":
                round(100 * statistics.fmean(v) / REPLICATE_CEILING, 1)}


def common_pairs(pairs, names):
    """The pairs where EVERY named predictor is defined. A mean over 105 pairs and a
    mean over 123 pairs are different quantities and are never compared here."""
    return {_key(p) for p in pairs
            if all(p["scores"].get(n) and p["scores"][n]["mcc"] is not None
                   for n in names)}


def build_vectors(rows, q3):
    """Call the skill once per screen row. Returns the predictor vectors and the
    verdict tally."""
    evo_score, evo_verdict, jsd_q3 = [], [], []
    tally = defaultdict(int)
    reasons = defaultdict(int)
    for r in rows:
        a = evo.call(r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"])
        tally[a["verdict"]] += 1
        if a["verdict"] == "no_evolutionary_evidence":
            reasons[a["measure"]] += 1
        evo_score.append(a["score"])
        evo_verdict.append({"fatal_by_evolution": 1.0,
                            "tolerated_by_evolution": 0.0}.get(a["verdict"]))
        jsd_q3.append(q3.get((r["gene"], int(r["position"]), r["alt_aa"])))
    return evo_score, evo_verdict, jsd_q3, dict(tally), dict(reasons)


def main():
    rows = load_rows()
    thr = control_thresholds()
    q3 = load_q3_jsd()
    print(f"screen rows: {len(rows):,}   Q3 published changes: {len(q3):,}")
    evo_score, evo_verdict, jsd_q3, tally, reasons = build_vectors(rows, q3)

    print("\nverdict tally over every screen row (missense AND stop-gain):")
    for k, v in sorted(tally.items(), key=lambda kv: -kv[1]):
        print(f"  {k:28s} {v:6,}  ({100 * v / len(rows):.1f}%)")
    print("why the abstentions fired, by measure:")
    for k, v in sorted(reasons.items(), key=lambda kv: -kv[1]):
        print(f"  {v:6,}  {k[:110]}")

    phys = [PREDICTORS["physics_only"](r)[0] for r in rows]
    scores = {"evo_score": evo_score, "evo_verdict": evo_verdict,
              "physics_only": phys, "cons_jsd_q3": jsd_q3}

    report = {
        "measure": ("mean MCC over gene x editor x cell-line pairs, MISSENSE ONLY, "
                    "gate fatal>=5 and total>=20, features/baseline.py evaluate() "
                    "imported unchanged"),
        "ceiling_pooled_D030": POOLED_CEILING,
        "ceiling_replicate_D057": REPLICATE_CEILING,
        "ceiling_note": ("BOTH ceilings are POOLED over the panel, not per-pair. "
                         "D-030's +0.441 was estimated; D-057's +0.7578 was measured "
                         "from a true replicate and the backlog says to quote against "
                         "it from now on. Both are shown so no number is silently "
                         "re-anchored."),
        "grid_point": (evo._CACHE["cuts"] or {}).get("grid_point"),
        "depth_gate": {"n_species_in_column_min": evo.SPECIES_FLOOR,
                       "gap_frac_max": evo.GAP_FRAC_MAX,
                       "why_not_neff": ("Neff correlates rho +0.8852 with an "
                                        "independent conservation measure, so a Neff "
                                        "floor selects on the property under study "
                                        "(Q3-sweep.md); the unweighted species "
                                        "count's rho is -0.1701")},
        "verdict_tally_all_rows": tally,
        "abstention_reasons": reasons,
        "splits": {},
    }

    splits = {
        "validation_44_genes": lambda g: g not in TEST_GENES,
        "test_proto5_3_genes": lambda g: g in TEST_GENES,
        "all_47_genes": lambda g: True,
    }
    cont = ["evo_score", "physics_only", "cons_jsd_q3"]

    for label, filt in splits.items():
        pairs = pair_table(rows, thr, scores, filt)
        common = common_pairs(pairs, cont)
        block = {"n_pairs_scorable": len(pairs),
                 "n_pairs_common_to_all_continuous": len(common),
                 "on_common_pairs": {n: mean_mcc(pairs, n, common) for n in cont},
                 "on_own_pairs": {n: mean_mcc(pairs, n) for n in cont}}

        vpairs = pair_table(rows, thr, scores, filt, drop_na=("evo_verdict",))
        vcommon = common_pairs(vpairs, ["evo_verdict", "physics_only"])
        block["three_valued_verdict"] = {
            "n_pairs_defined": len([p for p in vpairs
                                    if p["scores"].get("evo_verdict")
                                    and p["scores"]["evo_verdict"]["mcc"] is not None]),
            "n_pairs_shared_with_physics": len(vcommon),
            "verdict_on_shared_pairs": mean_mcc(vpairs, "evo_verdict", vcommon),
            "physics_on_shared_pairs": mean_mcc(vpairs, "physics_only", vcommon),
            "note": ("abstained rows are DROPPED from the pair, not filled with a "
                     "middle rank, so a pair survives only if at least "
                     f"{MIN_TOTAL} committed rows and {MIN_FATAL} fatal ones remain. "
                     "A binary 0/1 predictor is a weak ranker inside evaluate(), "
                     "which ranks and takes the top n_fatal and so breaks ties by "
                     "row order; the number below is a FLOOR on what the verdict is "
                     "worth, not a ceiling."),
        }
        block["per_pair"] = [
            {"pair": "/".join(_key(p)), "n_changes": p["n_changes"],
             "n_fatal": p["n_fatal"],
             "stopgain_frac_of_fatal": p["stopgain_frac_of_fatal"],
             "evo_coverage": p["coverage"]["evo_score"],
             "q3_coverage": p["coverage"]["cons_jsd_q3"],
             "mcc": {n: (p["scores"][n]["mcc"] if p["scores"].get(n) else None)
                     for n in cont}}
            for p in sorted(pairs, key=lambda p: -(
                p["scores"]["evo_score"]["mcc"]
                if p["scores"].get("evo_score")
                and p["scores"]["evo_score"]["mcc"] is not None else -9))]
        report["splits"][label] = block

    all_pairs = pair_table(rows, thr, scores, lambda g: True)
    phys_own = mean_mcc(all_pairs, "physics_only")
    report["commensurability_check"] = {
        "expected_physics_mean_missense_mcc": 0.0906,
        "expected_n_pairs": 123,
        "got": phys_own,
        "passed": (phys_own["mean_mcc"] == 0.0906 and phys_own["n_pairs"] == 123),
        "what_it_does_not_cover": (
            "It proves this harness reproduces the registered physics number on the "
            "registered pair set, so the conservation numbers are comparable with "
            "+0.091 by construction. It proves NOTHING about whether the labels are "
            "right, whether the gate is the right gate, or whether a mean over "
            "gene-by-cell-line pairs is the quantity anyone should care about."),
    }

    json.dump(report, open(OUT, "w"), indent=1)

    c = report["commensurability_check"]
    print(f"\nCOMMENSURABILITY: physics_only = {c['got']['mean_mcc']} on "
          f"{c['got']['n_pairs']} pairs; expected +0.0906 on 123 -> "
          f"{'PASS' if c['passed'] else 'FAIL'}")
    if not c["passed"]:
        print("  FAIL means this harness is NOT comparable with +0.091 and no "
              "comparison below may be reported.")

    for label in splits:
        b = report["splits"][label]
        print(f"\n--- {label} --- missense only, gate fatal>=5/total>=20, "
              f"mean MCC over pairs")
        print(f"  pairs where all three continuous predictors are defined: "
              f"{b['n_pairs_common_to_all_continuous']} of "
              f"{b['n_pairs_scorable']} scorable")
        for n, v in b["on_common_pairs"].items():
            if v["mean_mcc"] is None:
                print(f"  {n:16s}   not_comparable (0 pairs)")
                continue
            print(f"  {n:16s} {v['mean_mcc']:+.4f}  median {v['median_mcc']:+.4f}  "
                  f"range {v['min_mcc']:+.3f}..{v['max_mcc']:+.3f}  "
                  f"{v['pct_of_pooled_ceiling_0441']:.1f}% of +0.441 pooled")
        t = b["three_valued_verdict"]
        vv, pp = t["verdict_on_shared_pairs"], t["physics_on_shared_pairs"]
        fmt = lambda d: ("%+.4f" % d["mean_mcc"]) if d["mean_mcc"] is not None else "not_comparable"  # noqa: E731
        print(f"  three-valued verdict on committed rows: {fmt(vv)} over "
              f"{t['n_pairs_shared_with_physics']} pairs it shares with physics, "
              f"where physics scores {fmt(pp)}")

    v = report["splits"]["validation_44_genes"]["on_common_pairs"]
    t = report["splits"]["test_proto5_3_genes"]["on_common_pairs"]
    print("\nTHE GAP HIERARCHY.md ASKS FOR, stated plainly (the skill was tuned on "
          "NEITHER; nothing is fitted):")
    for n in ("evo_score", "physics_only"):
        print(f"  {n:13s} validation (44 genes) {v[n]['mean_mcc']:+.4f} on "
              f"{v[n]['n_pairs']} pairs  ->  test (BRCA1/HNRNPU/MED12) "
              f"{t[n]['mean_mcc']:+.4f} on {t[n]['n_pairs']} pairs")
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
