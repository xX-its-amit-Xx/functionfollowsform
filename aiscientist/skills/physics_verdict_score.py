#!/usr/bin/env python
"""Score physics_verdict. Validation first, the test number once, and the three
pre-registered falsifiers run whether they are comfortable or not.

    python -P aiscientist/skills/physics_verdict_score.py
    python -P aiscientist/skills/physics_verdict_score.py --with-test

WHAT IS BEING MEASURED, and the measure attached to every number
  *Group* = one (gene, base editor, cell line). That is the unit features/baseline.py
  uses, because essentiality is a property of the cell, not the molecule (D-016).
  *Fatal* = mean log fold change below that (editor, cell line)'s own cut, the 5th
  percentile of its non-targeting control guides, read from features/baseline_results.json.
  *Gate* = a group is scored only with at least 5 fatal changes AND at least 20 changes
  in total. The gate is quoted with every number because the same baseline reads
  0.057 / 0.091 / 0.097 / 0.075 across gate settings (D-038).
  *Operating point* = the score is cut so the number of changes called fatal equals the
  number actually fatal, so no predictor wins by being more trigger-happy. Rows the
  skill abstains on are predicted negative and cannot consume that budget.
  *Headline* = the MEAN of per-group MCC over scorable groups. Pooled MCC across groups
  is also printed, and the two are never mixed: pooled MCC tracked the stop-gain
  fraction of the fatal set at rho +0.567 (D-023), which is why within-group is the
  headline and pooled is the diagnostic.
  *Missense only.* Stop-gains are never pooled in (D-023). A stop-gain truncates the
  protein; predicting it is not chemistry and it inflates everything it touches.

THE SPLIT
  ffff-val EXISTS (corrected 2026-12-09, D-546; this line said it did not - true when written,
  stale for 450 ticks) and was not used for this score, so the validation set
  here is the SURROGATE: the 44 panel genes that are NOT ffff-proto5 targets. Every
  choice was made on those. --with-test then computes the number for the three proto5
  target genes (BRCA1, HNRNPU, MED12) from OUR OWN curated panel rows - the proto5
  private/ folder is never opened and the box is never run. Read that number as a
  held-out-protein number, not as a box score: proto5's stage 1 is three-valued
  (0 tolerated / 1 fatal / 2 undetermined, D-045) while the cut used here is binary.

NOTHING WAS TUNED AGAINST ffff-proto5. --with-test is run once and its date recorded.
"""
import argparse
import csv
import datetime
import json
import math
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import physics_verdict as PV      # noqa: E402

ROOT = PV.ROOT
FEAT = PV.FEAT
MIN_FATAL, MIN_TOTAL = 5, 20      # D-038: the gate, quoted with every number
PLDDT_FLOORS = [0.0, 50.0, 70.0, 90.0]
GEOM_MULTIPLIERS = [0.0, 0.5, 1.0, 2.0]
POOLED_CEILING = 0.441
REPLICATE_CEILING = 0.7578        # D-057: measured from a true replicate


def mcc(tp, tn, fp, fn):
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return None if den == 0 else (tp * tn - fp * fn) / den


def budget_confusion(scores, truth, speak, budget):
    """Every row stays in the denominator. Only spoken rows may consume the budget."""
    idx = [i for i in range(len(scores)) if speak[i]]
    idx.sort(key=lambda i: -scores[i])
    pred = [False] * len(scores)
    for i in idx[:budget]:
        pred[i] = True
    tp = sum(1 for p, t in zip(pred, truth) if p and t)
    tn = sum(1 for p, t in zip(pred, truth) if not p and not t)
    fp = sum(1 for p, t in zip(pred, truth) if p and not t)
    fn = sum(1 for p, t in zip(pred, truth) if not p and t)
    return tp, tn, fp, fn


def mean_of(vals):
    v = [x for x in vals if x is not None]
    return (round(statistics.fmean(v), 4) if v else None), len(v)


def build():
    """One record per missense row: truth, chemistry score, geometry score, witnesses."""
    st = PV.store()
    bl = json.load(open(os.path.join(FEAT, "baseline_results.json"), encoding="utf-8"))
    cut = {k: v["threshold_lfc"] for k, v in
           bl["_meta"]["thresholds_per_editor_cell_line"].items()}

    geom_cache, used_cache = {}, {}
    recs = []
    for r in st.feat_rows:
        gene, pos, alt = r["gene"], PV.inum(r["position"]), r["alt_aa"]
        key = (gene, pos, alt)
        c = cut.get("%s/%s" % (r["editor"], r["cell_line"]))
        lfc = PV.fnum(r.get("lfc_mean"))
        if c is None or lfc is None:
            continue
        if key not in geom_cache:
            g, _terms, used = PV.geometry_terms(key)
            geom_cache[key] = g
            used_cache[key] = used
        chem, _ = PV.chemistry_score(r)
        a = st.abst.get(key)
        rs = [x for x in ((a or {}).get("abstain_reasons") or "").split(";") if x]
        recs.append({
            "gene": gene, "position": pos, "ref_aa": r["ref_aa"], "alt_aa": alt,
            "editor": r["editor"], "cell_line": r["cell_line"],
            "sub": "%s>%s" % (r["ref_aa"], alt),
            "n_guides": PV.inum(r.get("n_guides")) or 0,
            "fatal": lfc < c,
            "chem": chem, "geom": geom_cache[key],
            "plddt": PV.fnum(r.get("plddt")),
            "reasons": rs,
            "in_test_box_gene": gene in PV.PROTO5_TARGETS,
        })
    return recs


def speaks(rec, floor, use_disorder, use_rule_class):
    rs = rec["reasons"]
    if any(x in PV.HARD_ABSTAIN for x in rs):
        return False
    if use_disorder and any(x in PV.SOFT_ABSTAIN_DISORDER for x in rs):
        return False
    if use_rule_class and any(x in PV.SOFT_ABSTAIN_RULECLASS for x in rs):
        return False
    if rec["plddt"] is None or rec["plddt"] < floor:
        return False
    return True


def run(recs, test_box=False, floor=PV.PLDDT_FLOOR, use_disorder=True,
        use_rule_class=False, geom_mult=1.0, row_filter=None, abstain=True):
    """Returns the full result block for one configuration."""
    groups = defaultdict(list)
    for rec in recs:
        if rec["in_test_box_gene"] != test_box:
            continue
        if row_filter and not row_filter(rec):
            continue
        groups[(rec["gene"], rec["editor"], rec["cell_line"])].append(rec)

    per, pooled_b, pooled_v = [], [0, 0, 0, 0], [0, 0, 0, 0]
    n_spoken = n_rows = n_const = 0
    for (gene, ed, cl), grp in sorted(groups.items()):
        truth = [g["fatal"] for g in grp]
        n_fatal = sum(truth)
        base = [g["chem"] for g in grp]
        verd = [g["chem"] + geom_mult * g["geom"] for g in grp]
        sp = ([speaks(g, floor, use_disorder, use_rule_class) for g in grp]
              if abstain else [True] * len(grp))
        n_spoken += sum(sp)
        n_rows += len(grp)
        scorable = (n_fatal >= MIN_FATAL and len(grp) >= MIN_TOTAL and n_fatal < len(grp))
        b = budget_confusion(base, truth, [True] * len(grp), n_fatal)
        v = budget_confusion(verd, truth, sp, n_fatal)
        if len(set(verd)) <= 1:
            n_const += 1
        if scorable:
            for i in range(4):
                pooled_b[i] += b[i]
                pooled_v[i] += v[i]
        per.append({"gene": gene, "editor": ed, "cell_line": cl,
                    "n": len(grp), "n_fatal": n_fatal, "scorable": scorable,
                    "n_spoken": sum(sp), "coverage": round(sum(sp) / len(grp), 4),
                    "baseline_mcc": mcc(*b), "verdict_mcc": mcc(*v),
                    "delta": (None if mcc(*b) is None or mcc(*v) is None
                              else round(mcc(*v) - mcc(*b), 4)),
                    "constant_verdict_score": len(set(verd)) <= 1})
    sc = [p for p in per if p["scorable"]]
    bm, nb = mean_of([p["baseline_mcc"] for p in sc])
    vm, nv = mean_of([p["verdict_mcc"] for p in sc])
    # THE COMPARISON HAS TO BE ON THE SAME GROUPS. A group where the skill abstains on
    # every row spends no budget, so its prediction is constant, so its MCC is
    # UNDEFINED (denominator zero) - and it silently leaves the verdict's mean while
    # staying in the baseline's. Three genes have no predicted structure at all (BRCA2,
    # NF1, PELP1), so this is not hypothetical. The matched pair is the headline; the
    # unmatched means are kept beside it so the drop-out is visible rather than hidden.
    matched = [p for p in sc if p["baseline_mcc"] is not None and p["verdict_mcc"] is not None]
    bmm, _ = mean_of([p["baseline_mcc"] for p in matched])
    vmm, _ = mean_of([p["verdict_mcc"] for p in matched])
    undef = [{"gene": p["gene"], "editor": p["editor"], "cell_line": p["cell_line"],
              "n": p["n"], "n_fatal": p["n_fatal"], "coverage": p["coverage"]}
             for p in sc if p["verdict_mcc"] is None]
    return {
        "config": {"plddt_floor": floor, "use_disorder_abstain": use_disorder,
                   "use_rule_class_abstain": use_rule_class,
                   "geometry_weight_multiplier": geom_mult,
                   "abstention_on": abstain,
                   "set": "TEST (proto5 target genes)" if test_box
                          else "surrogate validation (44 non-proto5 genes)"},
        "gate": "%d fatal / %d total" % (MIN_FATAL, MIN_TOTAL),
        "n_groups_total": len(per), "n_groups_scorable": len(sc),
        "n_rows": n_rows, "n_rows_spoken": n_spoken,
        "coverage_rows": round(n_spoken / n_rows, 4) if n_rows else None,
        "n_groups_with_constant_verdict_score": n_const,
        # headline: the matched pair, same groups both sides
        "mean_missense_mcc_baseline": bmm, "mean_missense_mcc_verdict": vmm,
        "n_groups_in_headline_both_defined": len(matched),
        "mean_delta": (None if bmm is None or vmm is None else round(vmm - bmm, 4)),
        # kept beside it, so the drop-out is visible
        "mean_missense_mcc_baseline_ALL_SCORABLE_GROUPS": bm, "n_baseline": nb,
        "mean_missense_mcc_verdict_ALL_SCORABLE_GROUPS": vm, "n_verdict": nv,
        "groups_where_verdict_mcc_undefined": undef,
        "why_undefined": "the skill abstained on every row of the group, so it spent no "
                         "budget, so its prediction is constant and MCC has a zero "
                         "denominator. Undefined is not zero (D-021).",
        "pooled_mcc_baseline": (None if mcc(*pooled_b) is None
                                else round(mcc(*pooled_b), 4)),
        "pooled_mcc_verdict": (None if mcc(*pooled_v) is None
                               else round(mcc(*pooled_v), 4)),
        "pooled_confusion_verdict": dict(zip(("tp", "tn", "fp", "fn"), pooled_v)),
        "per_group": per,
    }


def strata(recs, test_box=False, min_fatal=5, min_total=20):
    """By substitution type, so a gain cannot hide inside one class. Each stratum
    POOLS genes, so a gene effect can hide here: n_genes is printed for that reason."""
    by = defaultdict(list)
    for rec in recs:
        if rec["in_test_box_gene"] != test_box:
            continue
        by[rec["sub"]].append(rec)
    out = []
    for sub, grp in sorted(by.items(), key=lambda kv: -len(kv[1])):
        truth = [g["fatal"] for g in grp]
        n_fatal = sum(truth)
        if n_fatal < min_fatal or len(grp) < min_total or n_fatal == len(grp):
            out.append({"substitution": sub, "n": len(grp), "n_fatal": n_fatal,
                        "n_genes": len({g["gene"] for g in grp}),
                        "baseline_mcc": None, "verdict_mcc": None,
                        "not_comparable": "below the %d fatal / %d total gate"
                                          % (min_fatal, min_total)})
            continue
        base = [g["chem"] for g in grp]
        verd = [g["chem"] + g["geom"] for g in grp]
        sp = [speaks(g, PV.PLDDT_FLOOR, True, False) for g in grp]
        b = budget_confusion(base, truth, [True] * len(grp), n_fatal)
        v = budget_confusion(verd, truth, sp, n_fatal)
        bm, vm = mcc(*b), mcc(*v)
        out.append({"substitution": sub, "n": len(grp), "n_fatal": n_fatal,
                    "n_genes": len({g["gene"] for g in grp}),
                    "n_spoken": sum(sp),
                    "baseline_mcc": None if bm is None else round(bm, 4),
                    "verdict_mcc": None if vm is None else round(vm, 4),
                    "delta": (None if bm is None or vm is None else round(vm - bm, 4)),
                    "geometry_fires_on_rows": sum(1 for g in grp if g["geom"] > 0)})
    return out


def falsifiers(recs):
    """The three pre-registered ways this track most plausibly fools itself."""
    out = {}

    # F1. Is the gain confined to rows below pLDDT 70? Then it is a
    # structure-prediction artefact, not physics. Abstention is switched OFF here,
    # because with it on the low-pLDDT rows are abstained by construction and the
    # question could not be asked.
    f1 = {}
    for name, filt in (("plddt_ge_70", lambda r: r["plddt"] is not None and r["plddt"] >= 70),
                       ("plddt_lt_70", lambda r: r["plddt"] is None or r["plddt"] < 70)):
        r = run(recs, abstain=False, row_filter=filt)
        f1[name] = {k: r[k] for k in ("n_rows", "n_groups_scorable",
                                      "mean_missense_mcc_baseline",
                                      "mean_missense_mcc_verdict", "mean_delta",
                                      "pooled_mcc_baseline", "pooled_mcc_verdict")}
    f1["reading"] = ("FALSIFIED if the gain lives only in plddt_lt_70. The class most "
                     "at risk was named in advance: glycine loss at positive phi, mean "
                     "pLDDT 58.5.")
    out["F1_structure_prediction_artefact"] = f1

    # F2. Does the gain disappear when the baseline's four features are in the model?
    # The verdict score CONTAINS the baseline, so the only honest way to read the
    # increment is to hold the abstention channel FIXED and switch the geometry weights
    # between 0 and 1. Anything else conflates two changes, which is how this project
    # has produced nine retracted conclusions.
    full = run(recs, geom_mult=1.0, abstain=True)       # chemistry + geometry, abstain on
    noge = run(recs, geom_mult=0.0, abstain=True)       # chemistry only, abstain on
    bar = full["mean_missense_mcc_baseline"]            # chemistry only, abstain off
    # geometry with the baseline removed from the model, abstention held on
    saved = [(r["chem"], r["geom"]) for r in recs]
    for r in recs:
        r["chem"] = 0.0
    only = run(recs, geom_mult=1.0, abstain=True)
    for r, (c, g) in zip(recs, saved):
        r["chem"], r["geom"] = c, g
    inc_geom = (None if None in (full["mean_missense_mcc_verdict"],
                                 noge["mean_missense_mcc_verdict"])
                else round(full["mean_missense_mcc_verdict"]
                           - noge["mean_missense_mcc_verdict"], 4))
    inc_abst = (None if None in (noge["mean_missense_mcc_verdict"], bar)
                else round(noge["mean_missense_mcc_verdict"] - bar, 4))
    out["F2_redundant_with_baseline"] = {
        "chemistry_only_no_abstention_THE_BAR": bar,
        "chemistry_only_mean_mcc": noge["mean_missense_mcc_verdict"],
        "chemistry_plus_geometry_mean_mcc": full["mean_missense_mcc_verdict"],
        "increment_from_ABSTENTION_alone": inc_abst,
        "increment_from_GEOMETRY_at_equal_abstention": inc_geom,
        "increment_with_baseline_in_the_model": inc_geom,
        "geometry_alone_baseline_removed_mean_mcc": only["mean_missense_mcc_verdict"],
        "n_groups_scorable": full["n_groups_scorable"],
        "reading": ("FALSIFIED if increment_from_GEOMETRY_at_equal_abstention is ~0: the "
                    "geometry term would then be redundant with the baseline's four "
                    "features however elegant it is. The two increments are reported "
                    "separately because the headline delta is the SUM of them and a "
                    "reader must be able to see which half earned it."),
    }

    # F3. Does the gain survive pooled but not within gene? Then it is gene reputation,
    # the failure this project has measured twice (D-013, D-023).
    full = run(recs)
    within = [p for p in full["per_group"] if p["scorable"] and p["delta"] is not None]
    out["F3_gene_reputation"] = {
        "within_group_mean_delta": full["mean_delta"],
        "pooled_delta": (None if full["pooled_mcc_baseline"] is None
                         else round(full["pooled_mcc_verdict"]
                                    - full["pooled_mcc_baseline"], 4)),
        "n_groups_improved": sum(1 for p in within if p["delta"] > 0),
        "n_groups_worsened": sum(1 for p in within if p["delta"] < 0),
        "n_groups_unchanged": sum(1 for p in within if p["delta"] == 0),
        "n_genes_improved": len({p["gene"] for p in within if p["delta"] > 0}),
        "n_genes_worsened": len({p["gene"] for p in within if p["delta"] < 0}),
        "reading": ("FALSIFIED if pooled_delta is positive while within_group_mean_delta "
                    "is not, or if the whole within-group gain sits in one or two genes. "
                    "The per-gene table carries each gene's fatal-call count beside its "
                    "score, because YAP1 scored +0.586 off 3 fatal calls and was "
                    "withdrawn (D-308)."),
    }
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--with-test", action="store_true",
                    help="also compute the single number for the three proto5 target "
                         "genes, from our own curated rows. The box is never run and "
                         "its private/ is never read.")
    ap.add_argument("--out", default=os.path.join(HERE, "physics_verdict_score.json"))
    a = ap.parse_args()

    st = PV.store()
    print("accession check PASSED for", ", ".join(st.accessions_checked),
          "- it does NOT check the other 43 genes' isoform choice beyond is_canonical")
    recs = build()
    print("missense rows with a truth label:", len(recs),
          "| validation rows:", sum(1 for r in recs if not r["in_test_box_gene"]),
          "| test-box-gene rows:", sum(1 for r in recs if r["in_test_box_gene"]))

    res = {"_meta": {
        "when": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "skill": "aiscientist/skills/physics_verdict.py",
        "grounded_in": "no perturbation data; chemistry, the genetic code, predicted "
                       "structures, published Ramachandran densities, an implemented "
                       "Kabsch-Sander hydrogen-bond assignment, experimental UniProt "
                       "helix annotations, predicted charged-partner geometry, disorder",
        "headline_measure": "MEAN of per-(gene, editor, cell line) missense MCC over "
                            "groups passing the %d fatal / %d total gate, at the "
                            "equal-budget operating point. MISSENSE ONLY, never pooled "
                            "with stop-gains (D-023)." % (MIN_FATAL, MIN_TOTAL),
        "bar_to_beat": "mean missense MCC +0.091 at the 5-fatal/20-total gate (D-030, "
                       "D-038). The same baseline reads 0.057/0.091/0.097/0.075 across "
                       "gate settings, so the gate travels with the number.",
        "pooled_ceiling": POOLED_CEILING,
        "pooled_ceiling_measure": "one guide's fatal call predicting another's, whole "
                                  "panel, POOLED over genes (D-030/D-307). Not measured "
                                  "for this surrogate subset, so it is a reference line, "
                                  "not this subset's own ceiling.",
        "replicate_ceiling": REPLICATE_CEILING,
        "replicate_ceiling_measure": "measured from a true replicate rather than "
                                     "estimated (D-057). Quote scores against this too.",
        "validation_set": "the 44 panel genes that are NOT proto5 targets. CORRECTED "
                          "2026-12-10 (D-559): ffff-val EXISTS and has since tick 9 "
                          "(targets EEF2, NF1, FBXO42); the words 'does not exist yet "
                          "(backlog top blocker)' were true when written and stale for "
                          "over 450 ticks. This scorer simply does not use it",
        "test_set": "the three proto5 target genes BRCA1, HNRNPU, MED12, from OUR OWN "
                    "curated panel rows. The box was not run and its private/ not read.",
        "what_this_does_not_cover": [
            "the box's own three-valued label (D-045): this scorer uses the binary "
            "control-derived cut, so the two numbers are not interchangeable",
            "editing failure: a near-zero log fold change is ambiguous between "
            "tolerated and never-edited at a failure rate of roughly a third, so every "
            "negative label here is contaminated",
            "guide depth: 81% of panel rows rest on a single guide, and 'fatal iff one "
            "guide' alone scores MCC +0.8662 on proto5's scorable rows (D-051)",
            "independence: one distinct change appears in up to five cell lines, so "
            "rows are not independent and no confidence interval is quoted",
        ],
    }}

    res["validation_headline"] = {k: v for k, v in run(recs).items() if k != "per_group"}
    res["validation_per_group"] = run(recs)["per_group"]

    # per gene, with each gene's fatal-call count beside it (D-308)
    byg = defaultdict(lambda: {"n": 0, "n_fatal": 0, "groups": 0, "deltas": [],
                               "baseline": [], "verdict": []})
    for p in res["validation_per_group"]:
        if not p["scorable"]:
            continue
        e = byg[p["gene"]]
        e["n"] += p["n"]
        e["n_fatal"] += p["n_fatal"]
        e["groups"] += 1
        if p["delta"] is not None:
            e["deltas"].append(p["delta"])
        if p["baseline_mcc"] is not None:
            e["baseline"].append(p["baseline_mcc"])
        if p["verdict_mcc"] is not None:
            e["verdict"].append(p["verdict_mcc"])
    res["validation_per_gene"] = sorted(
        [{"gene": g, "scorable_groups": e["groups"], "rows": e["n"],
          "fatal_calls": e["n_fatal"],
          "mean_baseline_mcc": mean_of(e["baseline"])[0],
          "mean_verdict_mcc": mean_of(e["verdict"])[0],
          "mean_delta": mean_of(e["deltas"])[0]}
         for g, e in byg.items()],
        key=lambda d: -(d["mean_delta"] if d["mean_delta"] is not None else -9))

    res["validation_by_substitution"] = strata(recs)
    res["sweeps"] = {
        "plddt_floor": [{k: v for k, v in run(recs, floor=f).items() if k != "per_group"}
                        for f in PLDDT_FLOORS],
        "geometry_weight_multiplier": [
            {k: v for k, v in run(recs, geom_mult=m).items() if k != "per_group"}
            for m in GEOM_MULTIPLIERS],
        "abstention_variants": {
            name: {k: v for k, v in run(recs, use_disorder=d, use_rule_class=c,
                                        abstain=ab).items() if k != "per_group"}
            for name, (d, c, ab) in (
                ("none", (False, False, False)),
                ("plddt_only", (False, False, True)),
                ("plddt_plus_disorder_CHOSEN", (True, False, True)),
                ("plddt_plus_disorder_plus_rule_class", (True, True, True)))},
    }
    res["falsifiers"] = falsifiers(recs)
    res["sensitivity_probably_edited_substitute"] = {
        "what": "rows resting on 2 or more distinct guides, as a SUBSTITUTE for Track "
                "3's probably-edited mask, which does not exist yet.",
        "why_confounded": "guide count is not editing: 'fatal iff one guide' alone "
                          "scores MCC +0.8662 on proto5's scorable rows (D-051), so "
                          "filtering on it changes the label's reliability and the "
                          "class balance at the same time. Read as a sensitivity, never "
                          "as the agenda's hand-off.",
        "result": {k: v for k, v in run(recs, row_filter=lambda r: r["n_guides"] >= 2
                                        ).items() if k != "per_group"},
    }

    if a.with_test:
        t = run(recs, test_box=True)
        res["TEST_SINGLE_READ"] = {
            "when": res["_meta"]["when"],
            "how": "our own curated rows for BRCA1, HNRNPU, MED12. The ffff-proto5 box "
                   "was NOT run and its private/ was NOT opened.",
            "headline": {k: v for k, v in t.items() if k != "per_group"},
            "per_group": t["per_group"],
            "by_substitution": strata(recs, test_box=True),
            "read_it_as": "a held-out-PROTEIN number. The gap against validation "
                          "measures how much of the skill was the gene set rather than "
                          "the biology (HIERARCHY.md rule 1).",
        }

    json.dump(res, open(a.out, "w", encoding="utf-8"), indent=1)

    # ---- the report a human reads
    v = res["validation_headline"]
    print("\n== VALIDATION (44 non-proto5 genes), missense only, gate %s ==" % v["gate"])
    print("  groups scorable        : %d of %d" % (v["n_groups_scorable"], v["n_groups_total"]))
    print("  groups in the headline : %d (both sides defined; %d dropped because the "
          "skill abstained on every row, so its MCC is undefined, not zero)"
          % (v["n_groups_in_headline_both_defined"],
             len(v["groups_where_verdict_mcc_undefined"])))
    print("  coverage (rows spoken) : %.1f%% (%d of %d)"
          % (100 * (v["coverage_rows"] or 0), v["n_rows_spoken"], v["n_rows"]))
    print("  baseline  mean MCC     : %+.4f   <- the bar, quoted with its gate" % v["mean_missense_mcc_baseline"])
    print("  verdict   mean MCC     : %+.4f" % v["mean_missense_mcc_verdict"])
    print("  delta                  : %+.4f" % v["mean_delta"])
    print("  pooled MCC (diagnostic): baseline %+.4f -> verdict %+.4f"
          % (v["pooled_mcc_baseline"], v["pooled_mcc_verdict"]))
    print("  against the ceilings   : %.1f%% of the +0.441 POOLED ceiling, %.1f%% of the "
          "+0.7578 replicate ceiling"
          % (100 * v["mean_missense_mcc_verdict"] / POOLED_CEILING,
             100 * v["mean_missense_mcc_verdict"] / REPLICATE_CEILING))
    print("\n  by substitution type (gate %d fatal / %d total):" % (MIN_FATAL, MIN_TOTAL))
    for s in res["validation_by_substitution"][:14]:
        if s.get("not_comparable"):
            print("    %-5s n=%-6d fatal=%-5d genes=%-3d  not_comparable: %s"
                  % (s["substitution"], s["n"], s["n_fatal"], s["n_genes"], s["not_comparable"]))
        else:
            print("    %-5s n=%-6d fatal=%-5d genes=%-3d  baseline %+.4f -> verdict %+.4f "
                  "(delta %+.4f, geometry fires on %d rows)"
                  % (s["substitution"], s["n"], s["n_fatal"], s["n_genes"],
                     s["baseline_mcc"], s["verdict_mcc"], s["delta"],
                     s["geometry_fires_on_rows"]))
    print("\n  falsifiers:")
    f = res["falsifiers"]
    for name in ("plddt_ge_70", "plddt_lt_70"):
        d = f["F1_structure_prediction_artefact"][name]
        print("    F1 %-12s rows=%-6d groups=%-3d baseline %s -> verdict %s (delta %s)"
              % (name, d["n_rows"], d["n_groups_scorable"],
                 d["mean_missense_mcc_baseline"], d["mean_missense_mcc_verdict"],
                 d["mean_delta"]))
    d = f["F2_redundant_with_baseline"]
    print("    F2 the bar (chemistry, no abstention) %s" % d["chemistry_only_no_abstention_THE_BAR"])
    print("       + abstention, no geometry           %s   (abstention alone %s)"
          % (d["chemistry_only_mean_mcc"], d["increment_from_ABSTENTION_alone"]))
    print("       + abstention + geometry             %s   (GEOMETRY alone %s)"
          % (d["chemistry_plus_geometry_mean_mcc"],
             d["increment_from_GEOMETRY_at_equal_abstention"]))
    print("       geometry with the baseline removed  %s"
          % d["geometry_alone_baseline_removed_mean_mcc"])
    d = f["F3_gene_reputation"]
    print("    F3 within-group delta %s vs pooled delta %s; groups improved %d / "
          "worsened %d / unchanged %d; genes improved %d / worsened %d"
          % (d["within_group_mean_delta"], d["pooled_delta"], d["n_groups_improved"],
             d["n_groups_worsened"], d["n_groups_unchanged"], d["n_genes_improved"],
             d["n_genes_worsened"]))
    print("\n  sweeps (mean MCC verdict):")
    for s in res["sweeps"]["plddt_floor"]:
        print("    pLDDT floor %5.1f  coverage %.3f  verdict %+.4f  (baseline %+.4f)"
              % (s["config"]["plddt_floor"], s["coverage_rows"] or 0,
                 s["mean_missense_mcc_verdict"], s["mean_missense_mcc_baseline"]))
    for s in res["sweeps"]["geometry_weight_multiplier"]:
        print("    geometry x%.1f      coverage %.3f  verdict %+.4f"
              % (s["config"]["geometry_weight_multiplier"], s["coverage_rows"] or 0,
                 s["mean_missense_mcc_verdict"]))
    for name, s in res["sweeps"]["abstention_variants"].items():
        print("    abstain %-36s coverage %.3f  verdict %+.4f"
              % (name, s["coverage_rows"] or 0, s["mean_missense_mcc_verdict"]))
    s = res["sensitivity_probably_edited_substitute"]["result"]
    print("    rows with >=2 guides (confounded substitute) coverage %.3f  baseline "
          "%+.4f -> verdict %+.4f on %d groups"
          % (s["coverage_rows"] or 0, s["mean_missense_mcc_baseline"],
             s["mean_missense_mcc_verdict"], s["n_groups_scorable"]))

    if a.with_test:
        t = res["TEST_SINGLE_READ"]["headline"]
        print("\n== TEST, SINGLE READ (BRCA1, HNRNPU, MED12), %s ==" % res["_meta"]["when"])
        print("  groups scorable : %d of %d" % (t["n_groups_scorable"], t["n_groups_total"]))
        print("  baseline mean MCC: %s" % t["mean_missense_mcc_baseline"])
        print("  verdict  mean MCC: %s" % t["mean_missense_mcc_verdict"])
        print("  delta            : %s" % t["mean_delta"])
        print("  THE GAP between validation delta %s and test delta %s IS THE FINDING."
              % (v["mean_delta"], t["mean_delta"]))
    print("\nwrote %s" % a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
