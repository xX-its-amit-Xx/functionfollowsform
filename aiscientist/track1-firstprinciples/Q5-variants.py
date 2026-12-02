#!/usr/bin/env python
"""Q5 - which abstention witness earns its place, one witness at a time.

Reads Q5-abstain.csv (every gate recorded per row) and re-scores at a FIXED FATAL
BUDGET for each subset of witnesses, reporting BOTH aggregations, because they
disagree in sign and the disagreement is the finding:
  mean-of-groups : every (gene, editor, cell line) group counts once (the project's
                   declared headline, D-023/D-038)
  pooled         : one confusion matrix summed over the same groups, so a group
                   counts in proportion to its size
Also reports the paired basket, because abstention can make a group's MCC
UNDEFINED (it calls nothing fatal), and silently dropping those groups is itself a
selection artefact.

Run: python -P aiscientist/track1-firstprinciples/Q5-variants.py
Writes: Q5-abstain_witnesses.csv
"""
import csv
import json
import math
import os
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PROTO5 = {"BRCA1", "HNRNPU", "MED12"}
MIN_FATAL, MIN_TOTAL = 5, 20

HARD = ["ref_aa_mismatch_vs_screen_sequence", "no_canonical_position",
        "no_structure_model", "structure_residue_identity_mismatch",
        "annotation_not_usable", "no_structural_measure"]


def mcc(tp, tn, fp, fn):
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return None if den == 0 else (tp * tn - fp * fn) / den


def conf(scores, truth, speak, budget):
    idx = sorted([i for i in range(len(scores)) if speak[i]], key=lambda i: -scores[i])
    pred = [False] * len(scores)
    for i in idx[:budget]:
        pred[i] = True
    return (sum(1 for p, t in zip(pred, truth) if p and t),
            sum(1 for p, t in zip(pred, truth) if not p and not t),
            sum(1 for p, t in zip(pred, truth) if p and not t),
            sum(1 for p, t in zip(pred, truth) if not p and t))


def main():
    bl = json.load(open(os.path.join(ROOT, "features", "baseline_results.json")))
    cut = {k: v["threshold_lfc"] for k, v in
           bl["_meta"]["thresholds_per_editor_cell_line"].items()}
    groups = defaultdict(list)
    for r in csv.DictReader(open(os.path.join(HERE, "Q5-abstain.csv"), newline="")):
        if r["gene"] in PROTO5:
            continue
        groups[(r["gene"], r["editor"], r["cell_line"])].append(r)

    VARIANTS = [
        ("baseline_no_abstention", dict(hard=False, floor=None, mobidb=False,
                                        curated=False, rule=False)),
        ("hard_only", dict(hard=True, floor=None, mobidb=False, curated=False, rule=False)),
        ("hard+plddt70", dict(hard=True, floor=70.0, mobidb=False, curated=False, rule=False)),
        ("hard+mobidb", dict(hard=True, floor=None, mobidb=True, curated=False, rule=False)),
        ("hard+curated", dict(hard=True, floor=None, mobidb=False, curated=True, rule=False)),
        ("hard+mobidb+curated", dict(hard=True, floor=None, mobidb=True, curated=True, rule=False)),
        ("hard+plddt70+mobidb", dict(hard=True, floor=70.0, mobidb=True, curated=False, rule=False)),
        ("hard+plddt70+mobidb+curated", dict(hard=True, floor=70.0, mobidb=True,
                                             curated=True, rule=False)),
        ("hard+plddt70+mobidb+curated+rule", dict(hard=True, floor=70.0, mobidb=True,
                                                  curated=True, rule=True)),
        ("hard+plddt50+mobidb+curated", dict(hard=True, floor=50.0, mobidb=True,
                                             curated=True, rule=False)),
        ("hard+plddt90+mobidb+curated", dict(hard=True, floor=90.0, mobidb=True,
                                             curated=True, rule=False)),
    ]

    def speak(r, cfg):
        rs = r["abstain_reasons"].split(";") if r["abstain_reasons"] else []
        if cfg["hard"] and any(x in rs for x in HARD):
            return False
        if cfg["floor"] is not None:
            if not r["plddt"]:
                return False
            if float(r["plddt"]) < cfg["floor"]:
                return False
        if cfg["mobidb"] and r["mobidb_lite_disordered"] == "True":
            return False
        if cfg["curated"] and r["curated_disordered"] == "True":
            return False
        if cfg["rule"] and "no_track1_rule_class" in rs:
            return False
        return True

    out = []
    base_per = {}
    for name, cfg in VARIANTS:
        pooled = [0, 0, 0, 0]
        per, n_undef, spoken, total = {}, 0, 0, 0
        for key, grp in sorted(groups.items()):
            c = cut.get("%s/%s" % (key[1], key[2]))
            if c is None:
                continue
            truth = [bool(r["lfc_mean"]) and float(r["lfc_mean"]) < c for r in grp]
            nf = sum(truth)
            if not (nf >= MIN_FATAL and len(grp) >= MIN_TOTAL and nf < len(grp)):
                continue
            sp = [speak(r, cfg) for r in grp]
            sc = [float(r["physics_score"]) for r in grp]
            spoken += sum(sp)
            total += len(grp)
            cm = conf(sc, truth, sp, nf)
            for i in range(4):
                pooled[i] += cm[i]
            m = mcc(*cm)
            if m is None:
                n_undef += 1
            per[key] = m
        if name == "baseline_no_abstention":
            base_per = per
        defined = [k for k in per if per[k] is not None]
        paired = [k for k in defined if base_per.get(k) is not None]
        row = {
            "variant": name,
            "coverage": round(spoken / total, 4) if total else None,
            "n_groups": len(per), "n_groups_mcc_undefined": n_undef,
            "mean_mcc_all_defined_groups":
                round(statistics.fmean([per[k] for k in defined]), 4) if defined else None,
            "mean_mcc_paired_basket":
                round(statistics.fmean([per[k] for k in paired]), 4) if paired else None,
            "mean_mcc_baseline_SAME_paired_basket":
                round(statistics.fmean([base_per[k] for k in paired]), 4) if paired else None,
            "paired_gain": (round(statistics.fmean([per[k] - base_per[k] for k in paired]), 4)
                            if paired else None),
            "n_paired": len(paired),
            "pooled_mcc": round(mcc(*pooled), 4) if mcc(*pooled) is not None else None,
            "pooled_tp": pooled[0], "pooled_tn": pooled[1],
            "pooled_fp": pooled[2], "pooled_fn": pooled[3],
        }
        out.append(row)
        print(("%-34s cov %.3f  meanMCC(defined) %s  paired %s vs %s (gain %s)  "
               "pooled %s  undef %d")
              % (name, row["coverage"] or 0, row["mean_mcc_all_defined_groups"],
                 row["mean_mcc_paired_basket"], row["mean_mcc_baseline_SAME_paired_basket"],
                 row["paired_gain"], row["pooled_mcc"], n_undef))

    with open(os.path.join(HERE, "Q5-abstain_witnesses.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print("wrote Q5-abstain_witnesses.csv")


if __name__ == "__main__":
    main()
