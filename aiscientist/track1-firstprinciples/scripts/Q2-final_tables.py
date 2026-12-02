#!/usr/bin/env python
"""Every table that goes into Q2-proline_rule.md, computed from the curated CSV.

Usage: python -P final_tables.py <classes_csv> <out_json>
"""
import csv
import json
import sys
from collections import Counter

CSV, OUT = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open(CSV, newline="")))


def f(s):
    if s in ("", None, "None"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def pos(rs):
    return len({(r["gene"], r["position"]) for r in rs})


def chg(rs):
    return len({(r["gene"], r["position"], r["alt_aa"]) for r in rs})


def fat(rs):
    lab = [r for r in rs if r["is_fatal"] in ("True", "False")]
    nf = sum(1 for r in lab if r["is_fatal"] == "True")
    return nf, len(lab), (round(nf / len(lab), 4) if lab else None)


def block(rs):
    nf, nl, fr = fat(rs)
    d = {"rows": len(rs), "positions": pos(rs), "changes": chg(rs),
         "genes": len({r["gene"] for r in rs}), "n_fatal": nf,
         "n_labelled": nl, "fatal_rate": fr,
         "frac_single_guide": (round(sum(1 for r in rs if r["n_guides"] == "1") / len(rs), 4)
                               if rs else None)}
    for s in ("P>L", "P>F", "P>S"):
        sub = [r for r in rs if r["substitution"] == s]
        nf2, nl2, fr2 = fat(sub)
        d[s] = {"rows": len(sub), "positions": pos(sub), "n_fatal": nf2, "fatal_rate": fr2}
    return d


out = {}
out["overall"] = block(rows)
out["by_class"] = {k: block([r for r in rows if r["proline_class"] == k])
                   for k in sorted({r["proline_class"] for r in rows})}
out["by_dssp"] = {k: block([r for r in rows if r["dssp_ss"] == k])
                  for k in sorted({r["dssp_ss"] for r in rows})}
out["by_hbond_axis"] = {k: block([r for r in rows if r["hbond_axis"] == k])
                        for k in sorted({r["hbond_axis"] for r in rows})}
out["by_cf_satisfied"] = {k: block([r for r in rows if r["cf_donor_satisfied"] == k])
                          for k in sorted({r["cf_donor_satisfied"] for r in rows})}

# the hydrogen-bond energy cut-off sweep, with the fatal rate on each side of it,
# because a cut-off that changes the row count but not the fatal contrast is
# a cut-off that is not measuring anything.
sweep = []
usable = [r for r in rows if r["structure_usable"] == "True"]
for cut in (-0.1, -0.2, -0.3, -0.4, -0.5, -0.75, -1.0):
    sat = [r for r in usable if (f(r["cf_donor_energy_kcal"]) is not None
                                 and f(r["cf_donor_energy_kcal"]) < cut)]
    uns = [r for r in usable if r not in sat]
    nfa, nla, fra = fat(sat)
    nfb, nlb, frb = fat(uns)
    sweep.append({"cutoff_kcal": cut,
                  "n_satisfied_rows": len(sat), "n_satisfied_positions": pos(sat),
                  "satisfied_n_fatal": nfa, "satisfied_fatal_rate": fra,
                  "n_unsatisfied_rows": len(uns), "unsatisfied_n_fatal": nfb,
                  "unsatisfied_fatal_rate": frb,
                  "delta_pp": (round(100 * (fra - frb), 2)
                               if fra is not None and frb is not None else None)})
out["hbond_cutoff_sweep"] = sweep

# pLDDT floor sweep with the class table recomputed at each floor
pls = []
for floor in (0.0, 50.0, 70.0, 80.0, 90.0):
    sub = [r for r in usable if f(r["plddt"]) is not None and f(r["plddt"]) >= floor]
    nf, nl, fr = fat(sub)
    cis = sum(1 for r in sub if r["is_cis"] == "True")
    pls.append({"plddt_floor": floor, "rows": len(sub), "positions": pos(sub),
                "genes": len({r["gene"] for r in sub}), "n_fatal": nf,
                "fatal_rate": fr, "n_cis_rows": cis,
                "cis_positions": pos([r for r in sub if r["is_cis"] == "True"]),
                "helix_rows": sum(1 for r in sub if r["dssp_ss"] in ("H", "G", "I")),
                "strand_rows": sum(1 for r in sub if r["dssp_ss"] in ("E", "B")),
                "coil_rows": sum(1 for r in sub if r["dssp_ss"] in ("-", "T"))})
out["plddt_floor_sweep"] = pls

# psi(i-1): does the pre-proline basin separate fatal from tolerated?
zeta = [r for r in usable if f(r["psi_prev_deg"]) is not None
        and 40 <= f(r["psi_prev_deg"]) <= 100]
nzeta = [r for r in usable if f(r["psi_prev_deg"]) is not None
         and not (40 <= f(r["psi_prev_deg"]) <= 100)]
out["psi_prev_zeta"] = {"in_zeta": block(zeta), "not_in_zeta": block(nzeta),
                        "n_psi_prev_missing": sum(1 for r in usable
                                                  if f(r["psi_prev_deg"]) is None)}

# per gene, with that gene's fatal count beside it (D-308)
pg = {}
for g in sorted({r["gene"] for r in rows}):
    sub = [r for r in rows if r["gene"] == g]
    nf, nl, fr = fat(sub)
    pg[g] = {"rows": len(sub), "positions": pos(sub), "n_fatal": nf,
             "fatal_rate": fr,
             "classes": dict(Counter(r["proline_class"] for r in sub))}
out["per_gene"] = pg

# named hydrogen-bond partners: coverage of the deliverable's own requirement
out["partner_coverage"] = {
    "rows_with_named_acceptor_partner":
        sum(1 for r in rows if r["acceptor_partner"]),
    "positions_with_named_acceptor_partner":
        pos([r for r in rows if r["acceptor_partner"]]),
    "rows_with_named_counterfactual_donor_partner":
        sum(1 for r in rows if r["cf_donor_partner"]),
    "positions_with_named_counterfactual_donor_partner":
        pos([r for r in rows if r["cf_donor_partner"]]),
    "rows_usable": len(usable), "rows_total": len(rows),
    "note": "the acceptor partner is the real strongest donor to the proline's own "
            "carbonyl oxygen; the counterfactual donor partner is the acceptor the "
            "restored amide hydrogen would reach on the unrelaxed backbone",
}

# agreement with the experimentally annotated subset, per class
exp = [r for r in rows if r["uniprot_exp_ss"]]
out["experimental_subset"] = {
    "rows": len(exp), "positions": pos(exp),
    "genes": len({r["gene"] for r in exp}),
    "by_annotation": {k: {"rows": sum(1 for r in exp if r["uniprot_exp_ss"] == k),
                          "positions": pos([r for r in exp if r["uniprot_exp_ss"] == k]),
                          "dssp": dict(Counter(r["dssp_ss"] for r in exp
                                               if r["uniprot_exp_ss"] == k)),
                          "approx": dict(Counter(r["pipeline_approx_ss"] for r in exp
                                                 if r["uniprot_exp_ss"] == k)),
                          "classes": dict(Counter(r["proline_class"] for r in exp
                                                  if r["uniprot_exp_ss"] == k))}
                      for k in sorted({r["uniprot_exp_ss"] for r in exp})},
}

json.dump(out, open(OUT, "w"), indent=1)
print(json.dumps(out, indent=1))
