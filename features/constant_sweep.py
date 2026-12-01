#!/usr/bin/env python
"""Sweep every constant I chose, and report which conclusions move.

WHY, and it is the sharpest methodological lesson of the project. Perturbing an
input is the only check for a structural artefact that needs no second reader - and
it is the one check that would have caught the shared-keying failure in D-309, which
two readers could not, because ffff-cases and I made the same mistake and our
agreement looked like corroboration. A sweep over the pair-construction rule changes
that estimate roughly sixfold; we would have seen it immediately.

ffff-cases's formulation, adopted: **sweep every constant either of us chose.** They
have swept theirs (the -0.855 fatal threshold, their score cut). These are mine, and
the first is the one now doing the most work anywhere in the design, because it is
what excluded CUL3 and POLR1C from the task-1-capable panel - and it has never been
varied:

  1. **MIN_FATAL_PAIRS = 5** - the gate deciding which genes can support task 1.
  2. **RSA_BURIED_THRESHOLD = 0.25** - buried versus exposed, a convention, not a
     measurement. The destabilisation result (D-306) is defined in terms of it.
  3. **PLDDT_MIN = 70** - below this a predicted structure's local geometry is held
     to be unusable. Also a convention.
  4. **MIN_FATAL_TO_SCORE = 5 and MIN_TOTAL_TO_SCORE = 20** - which gene x cell-line
     pairs are scorable at all, and therefore what the headline bar (+0.091) is
     averaged over.

A constant that changes a conclusion when nudged is not a parameter, it is an
assumption, and it has to be reported as one.

Usage:  python features/constant_sweep.py
Writes: features/constant_sweep.json, features/constant_sweep.md
"""
import csv
import json
import math
import os
import random
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from baseline import (PREDICTORS, control_thresholds, evaluate, f, b)  # noqa: E402

SCREEN = r"C:\Temp\ffff\curated\guide_lfc.csv"
SEED = 20261201


def two_prop(n1, k1, n2, k2):
    if n1 == 0 or n2 == 0:
        return None, None, None
    p1, p2 = k1 / n1, k2 / n2
    p = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    return p1, p2, (None if se == 0 else (p1 - p2) / se)


def main():
    rng = random.Random(SEED)
    rows = list(csv.DictReader(open(os.path.join(HERE, "residue_features.csv"), newline="")))
    thr = control_thresholds()
    out = {"_meta": {
        "why": "perturbing an input is the only check for a structural artefact that "
               "needs no second reader, and the only one that would have caught the "
               "shared-keying failure in D-309",
        "rule_adopted": "sweep every constant either stream chose (ffff-cases D-211)",
        "seed": SEED,
    }}

    # ---------------------------------------------------------------- 1. fatal-pair gate
    # Rebuild strict replicate pairs: distinct guide ids within one editor, cell
    # line, screen and library; the independent unit is one distinct change.
    obs = defaultdict(list)
    with open(SCREEN, newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                lfc = float(r["LFC"])
            except (ValueError, KeyError):
                continue
            if r["category"] == "No Mutation":
                continue
            if not (r["first_edit_pos"] and r["first_edit_ref"] and r["first_edit_alt"]):
                continue
            obs[(r["gene"], r["first_edit_pos"], r["first_edit_ref"], r["first_edit_alt"],
                 r["editor"], r["cell_line"], r["screen"], r["library"])].append(
                     (r["guide_id"], lfc))
    fatal_pairs = defaultdict(int)       # (gene, editor, line) -> fatal replicate pairs
    for k, v in obs.items():
        ids = [g for g, _ in v]
        if len(v) < 2 or len(set(ids)) < len(ids):
            continue
        g1, g2 = rng.sample(v, 2)
        cut = thr.get((k[4], k[5]), {}).get("threshold_lfc")
        if cut is None:
            continue
        if g1[1] < cut or g2[1] < cut:
            fatal_pairs[(k[0], k[4], k[5])] += 1
    best_per_gene = defaultdict(int)
    for (g, _e, _c), n in fatal_pairs.items():
        best_per_gene[g] = max(best_per_gene[g], n)
    all_genes = sorted({k[0] for k in obs})

    sweep1 = {}
    for gate in range(1, 16):
        passing = sorted(g for g in all_genes if best_per_gene.get(g, 0) >= gate)
        sweep1[gate] = {"n_genes": len(passing), "genes": passing,
                        "CUL3_in": "CUL3" in passing, "POLR1C_in": "POLR1C" in passing}
    out["sweep_1_fatal_pair_gate"] = {
        "constant": "MIN_FATAL_PAIRS", "chosen_value": 5,
        "what_it_decides": "which genes can support task 1 (binary) at all",
        "note": "counted as replicate pairs where EITHER guide made a fatal call, "
                "in the gene's best cell line",
        "sweep": sweep1,
        "cul3_polr1c_enter_at": {
            "CUL3": min((g for g, v in sweep1.items() if v["CUL3_in"]), default=None),
            "POLR1C": min((g for g, v in sweep1.items() if v["POLR1C_in"]), default=None),
        },
    }

    # ---------------------------------------------------------------- shared setup
    res = json.load(open(os.path.join(HERE, "baseline_results.json")))
    scorable = {k for k, v in res["per_group"].items() if v["scorable"]}
    fat, nonfat = [], []
    for r in rows:
        if r["is_stop_gain"] == "True":
            continue
        if f"{r['gene']}|{r['editor']}|{r['cell_line']}" not in scorable:
            continue
        t = thr.get((r["editor"], r["cell_line"]))
        if not t:
            continue
        (fat if (f(r, "lfc_mean") or 0) < t["threshold_lfc"] else nonfat).append(r)

    def enrich(pred):
        k1 = sum(1 for r in fat if pred(r))
        k2 = sum(1 for r in nonfat if pred(r))
        p1, p2, z = two_prop(len(fat), k1, len(nonfat), k2)
        return {"fatal_with": k1, "nonfatal_with": k2,
                "enrichment": round(p1 / p2, 3) if p1 is not None and p2 else None,
                "z": None if z is None else round(z, 2)}

    iface = enrich(lambda r: r["at_biological_interface"] == "True")

    # ---------------------------------------------------------------- 2. RSA threshold
    sweep2 = {}
    for rsa_cut in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50):
        def buried(r, c=rsa_cut):
            rsa, pl = f(r, "rsa"), f(r, "plddt")
            return (rsa is not None and pl is not None and pl >= 70 and rsa < c)
        sweep2[str(rsa_cut)] = {
            "volume_ge_60": enrich(lambda r: buried(r)
                                   and (f(r, "volume_increase_A3") or 0) >= 60),
            "polar_buried": enrich(lambda r: buried(r)
                                   and (f(r, "hydropathy_delta") or 0) < -3),
        }
    out["sweep_2_rsa_buried_threshold"] = {
        "constant": "RSA_BURIED_THRESHOLD", "chosen_value": 0.25,
        "what_it_decides": "buried vs exposed, which defines the destabilisation probes",
        "interface_probe_for_comparison": iface["enrichment"],
        "sweep": sweep2,
    }

    # ---------------------------------------------------------------- 3. pLDDT threshold
    sweep3 = {}
    for pl_cut in (0, 30, 50, 60, 70, 80, 90):
        def buried(r, c=pl_cut):
            rsa, pl = f(r, "rsa"), f(r, "plddt")
            return (rsa is not None and pl is not None and pl >= c and rsa < 0.25)
        sweep3[str(pl_cut)] = {
            "volume_ge_60": enrich(lambda r: buried(r)
                                   and (f(r, "volume_increase_A3") or 0) >= 60),
            "n_usable_rows": sum(1 for r in fat + nonfat
                                 if f(r, "plddt") is not None and f(r, "plddt") >= pl_cut),
        }
    out["sweep_3_plddt_threshold"] = {
        "constant": "PLDDT_MIN", "chosen_value": 70,
        "what_it_decides": "when a predicted structure's local geometry is usable",
        "interface_probe_for_comparison": iface["enrichment"],
        "sweep": sweep3,
    }

    # ---------------------------------------------------------------- 4. scorability gates
    groups = defaultdict(list)
    for r in rows:
        if r["is_stop_gain"] == "True":
            continue
        groups[(r["gene"], r["editor"], r["cell_line"])].append(r)
    sweep4 = {}
    for min_fatal, min_total in ((2, 10), (3, 15), (5, 20), (8, 30), (10, 40), (15, 60)):
        vals, npairs = [], 0
        for k, grp in groups.items():
            t = thr.get((k[1], k[2]))
            if not t or len(grp) < min_total:
                continue
            truth = [(f(r, "lfc_mean") or 0) < t["threshold_lfc"] for r in grp]
            if sum(truth) < min_fatal or sum(truth) == len(grp):
                continue
            e = evaluate([PREDICTORS["physics_only"](r)[0] for r in grp], truth)
            if e and e["mcc"] is not None:
                vals.append(e["mcc"])
                npairs += 1
        sweep4[f"fatal>={min_fatal},total>={min_total}"] = {
            "n_pairs": npairs,
            "mean_physics_mcc_missense": round(statistics.fmean(vals), 4) if vals else None,
            "median": round(statistics.median(vals), 4) if vals else None,
        }
    out["sweep_4_scorability_gates"] = {
        "constant": "MIN_FATAL_TO_SCORE / MIN_TOTAL_TO_SCORE", "chosen_value": "5 / 20",
        "what_it_decides": "which pairs the headline bar (+0.091) is averaged over",
        "sweep": sweep4,
    }

    with open(os.path.join(HERE, "constant_sweep.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    s1 = out["sweep_1_fatal_pair_gate"]
    L = ["# Sweeping every constant I chose", "",
         "**Perturbing an input is the only check for a structural artefact that needs no second reader** —",
         "and the only one that would have caught the shared-keying failure in D-309, which two readers could",
         "not, because ffff-cases and I made the same mistake and our agreement looked like corroboration. A",
         "sweep over the pair-construction rule moves that estimate roughly sixfold; we would have seen it at",
         "once. Rule adopted from their D-211: **sweep every constant either stream chose.**", "",
         "A constant that changes a conclusion when nudged is not a parameter. It is an assumption, and it",
         "has to be reported as one.", "",
         "## 1. The fatal-replicate-pair gate — the one now doing the most work, never previously varied", "",
         "It decides which genes can support task 1 at all, and it is what excluded CUL3 and POLR1C.", "",
         "| gate | genes passing | CUL3 in? | POLR1C in? |", "|---|---|---|---|"]
    for gate, v in s1["sweep"].items():
        L.append(f"| >= {gate} | {v['n_genes']} | {'yes' if v['CUL3_in'] else 'no'} | "
                 f"{'yes' if v['POLR1C_in'] else 'no'} |")
    L += ["", f"CUL3 enters at a gate of **{s1['cul3_polr1c_enter_at']['CUL3']}**, POLR1C at "
          f"**{s1['cul3_polr1c_enter_at']['POLR1C']}**.", "",
          "## 2. The buried/exposed threshold (RSA), chosen at 0.25", "",
          f"Destabilisation probes against the interface probe's **{iface['enrichment']}x**.", "",
          "| RSA cut | volume >=60 A^3 | z | buried polar | z |", "|---|---|---|---|---|"]
    for k, v in out["sweep_2_rsa_buried_threshold"]["sweep"].items():
        a, c = v["volume_ge_60"], v["polar_buried"]
        L.append(f"| {k} | **{a['enrichment']}x** | {a['z']} | **{c['enrichment']}x** | {c['z']} |")
    L += ["", "## 3. The pLDDT usability threshold, chosen at 70", "",
          "| pLDDT cut | volume >=60 A^3 | z | usable rows |", "|---|---|---|---|"]
    for k, v in out["sweep_3_plddt_threshold"]["sweep"].items():
        a = v["volume_ge_60"]
        L.append(f"| {k} | **{a['enrichment']}x** | {a['z']} | {v['n_usable_rows']} |")
    L += ["", "## 4. The scorability gates, chosen at 5 fatal / 20 total", "",
          "These decide which pairs the headline bar is averaged over.", "",
          "| gates | pairs | mean physics MCC (missense) | median |", "|---|---|---|---|"]
    for k, v in out["sweep_4_scorability_gates"]["sweep"].items():
        L.append(f"| {k} | {v['n_pairs']} | **{v['mean_physics_mcc_missense']}** | {v['median']} |")
    L.append("")
    with open(os.path.join(HERE, "constant_sweep.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print(json.dumps({"gate_sweep": {k: v["n_genes"] for k, v in s1["sweep"].items()},
                      "cul3_polr1c_enter_at": s1["cul3_polr1c_enter_at"],
                      "scorability": out["sweep_4_scorability_gates"]["sweep"]}, indent=1))


if __name__ == "__main__":
    main()
