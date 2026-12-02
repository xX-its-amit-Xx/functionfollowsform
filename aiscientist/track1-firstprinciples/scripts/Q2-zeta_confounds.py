#!/usr/bin/env python
"""Is the psi(i-1) zeta-basin contrast real, or is it pLDDT / gene / class in disguise?

The zeta basin (psi of the residue BEFORE the proline between +40 and +100 deg)
separates fatal from tolerated at 16.3% against 6.6%, and it survives inside
each of the three substitution types.  Before that can be called a finding,
every other thing that differs between the two groups has to be held off one at
a time -- because this project produced two OPPOSITE significant results from
one data set by fixing one confound and leaving another (D-204).

Usage: python -P zeta_confounds.py <classes_csv> <out_json>
"""
import csv
import json
import sys
from collections import defaultdict

CSV, OUT = sys.argv[1], sys.argv[2]
rows = [r for r in csv.DictReader(open(CSV, newline=""))
        if r["structure_usable"] == "True"]


def f(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def inz(r):
    v = f(r["psi_prev_deg"])
    return v is not None and 40.0 <= v <= 100.0


def cell(rs):
    nf = sum(1 for r in rs if r["is_fatal"] == "True")
    return {"rows": len(rs), "positions": len({(r["gene"], r["position"]) for r in rs}),
            "genes": len({r["gene"] for r in rs}), "n_fatal": nf,
            "fatal_rate": round(nf / len(rs), 4) if rs else None}


def contrast(rs, label):
    a = [r for r in rs if inz(r)]
    b = [r for r in rs if not inz(r)]
    ca, cb = cell(a), cell(b)
    return {"stratum": label, "zeta": ca, "non_zeta": cb,
            "delta_pp": (round(100 * (ca["fatal_rate"] - cb["fatal_rate"]), 2)
                         if ca["fatal_rate"] is not None and cb["fatal_rate"] is not None
                         else None),
            "ratio": (round(ca["fatal_rate"] / cb["fatal_rate"], 2)
                      if ca["fatal_rate"] and cb["fatal_rate"] else None)}


out = {"pooled": contrast(rows, "all usable rows"), "strata": []}

# CONFOUND 1 -- pLDDT.  Is the zeta group simply the confident subset?
out["plddt_distribution"] = {
    "zeta": {"n": len([r for r in rows if inz(r)]),
             "median_plddt": None, "frac_ge_70": None},
    "non_zeta": {"n": len([r for r in rows if not inz(r)]),
                 "median_plddt": None, "frac_ge_70": None}}
for k, sel in (("zeta", inz), ("non_zeta", lambda r: not inz(r))):
    v = sorted(f(r["plddt"]) for r in rows if sel(r) and f(r["plddt"]) is not None)
    out["plddt_distribution"][k]["median_plddt"] = round(v[len(v) // 2], 1) if v else None
    out["plddt_distribution"][k]["frac_ge_70"] = (
        round(sum(1 for x in v if x >= 70) / len(v), 4) if v else None)
for lo, hi, nm in ((0, 50, "plddt_lt_50"), (50, 70, "plddt_50_70"),
                   (70, 90, "plddt_70_90"), (90, 1e9, "plddt_ge_90"),
                   (70, 1e9, "plddt_ge_70")):
    sub = [r for r in rows if f(r["plddt"]) is not None and lo <= f(r["plddt"]) < hi]
    out["strata"].append(contrast(sub, nm))

# CONFOUND 2 -- substitution type
for s in ("P>L", "P>F", "P>S"):
    out["strata"].append(contrast([r for r in rows if r["substitution"] == s], s))

# CONFOUND 3 -- secondary structure class
for c in ("-", "T", "H", "G", "E", "B"):
    sub = [r for r in rows if r["dssp_ss"] == c]
    if sub:
        out["strata"].append(contrast(sub, "dssp_" + c))

# CONFOUND 4 -- cell line
for c in sorted({r["cell_line"] for r in rows}):
    out["strata"].append(contrast([r for r in rows if r["cell_line"] == c], "cell_" + c))

# CONFOUND 5 -- guide count.  84% of rows rest on one guide (D-038).
for g in ("1", "2"):
    sub = [r for r in rows if r["n_guides"] == g]
    if sub:
        out["strata"].append(contrast(sub, "n_guides_" + g))
sub = [r for r in rows if r["n_guides"] not in ("1",)]
out["strata"].append(contrast(sub, "n_guides_ge_2"))

# CONFOUND 6 -- gene.  The only composition-free test is WITHIN one gene.
within = []
for g in sorted({r["gene"] for r in rows}):
    sub = [r for r in rows if r["gene"] == g]
    a = [r for r in sub if inz(r)]
    b = [r for r in sub if not inz(r)]
    if not a or not b:
        continue
    ca, cb = cell(a), cell(b)
    within.append({"gene": g, "zeta": ca, "non_zeta": cb,
                   "delta_pp": round(100 * (ca["fatal_rate"] - cb["fatal_rate"]), 2)})
out["within_gene"] = {
    "n_genes_with_both_sides": len(within),
    "n_genes_zeta_higher": sum(1 for w in within if w["delta_pp"] > 0),
    "n_genes_zeta_lower": sum(1 for w in within if w["delta_pp"] < 0),
    "n_genes_equal": sum(1 for w in within if w["delta_pp"] == 0),
    "n_genes_with_any_fatal_on_either_side":
        sum(1 for w in within if w["zeta"]["n_fatal"] or w["non_zeta"]["n_fatal"]),
    "detail": within,
}

# CONFOUND 7 -- is it just protein length (D-038)?  Correlate the per-gene zeta
# fraction with protein length is not available here, so report the length of the
# genes on each side instead, read from the source feature file.
lens = {}
with open("D:/Users/ashenoy00000/.antigravity-ide/functionfollowsform/features/"
          "residue_features.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        lens[r["gene"]] = int(r["protein_length"])
for k, sel in (("zeta", inz), ("non_zeta", lambda r: not inz(r))):
    gs = sorted({r["gene"] for r in rows if sel(r)})
    v = sorted(lens[g] for g in gs if g in lens)
    out.setdefault("protein_length", {})[k] = {
        "n_genes": len(gs), "median_length": v[len(v) // 2] if v else None,
        "min": v[0] if v else None, "max": v[-1] if v else None}
# row-weighted, which is what actually enters the fatal rate
for k, sel in (("zeta", inz), ("non_zeta", lambda r: not inz(r))):
    v = sorted(lens[r["gene"]] for r in rows if sel(r) and r["gene"] in lens)
    out["protein_length"][k + "_row_weighted_median"] = v[len(v) // 2] if v else None

json.dump(out, open(OUT, "w"), indent=1)
print(json.dumps({k: out[k] for k in
                  ("pooled", "plddt_distribution", "strata", "protein_length")}, indent=1))
print("WITHIN GENE:", json.dumps({k: v for k, v in out["within_gene"].items()
                                  if k != "detail"}, indent=1))
