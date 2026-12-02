#!/usr/bin/env python
"""Two controls the proline classification is worthless without.

CONTROL 1 -- the yardstick for the counterfactual donor.  The counterfactual
asks "if this proline were any other residue, what would its restored amide
hydrogen bond to, in the backbone exactly as AlphaFold built it?"  That number
means nothing until we know what a REAL donor scores in the same models, in the
same secondary-structure class.  If real donors in an alpha-helix score about
-2 kcal/mol and the proline counterfactuals score -0.4, then the backbone has
been built around the proline and the counterfactual is a lower bound, not an
estimate.

CONTROL 2 -- the pre-proline effect, measured two ways.  A single basin count
found almost no enrichment.  A zero from one measure is a property of the
measure, so the second measure asks the question the other way round: is the
residue BEFORE a proline DEPLETED of the alpha-helical basin, which is what the
pre-proline Ramachandran restriction actually predicts?

Usage: python -P controls.py <pdb_dir>
"""
import glob
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ks_hbond as KS  # noqa: E402

PDBDIR = sys.argv[1]
PLDDT = 70.0

real_by_ss = defaultdict(list)
cf_pro_by_ss = defaultdict(list)
alpha = {"prepro": [0, 0], "all": [0, 0], "prepro_hi": [0, 0], "all_hi": [0, 0]}
zeta = {"prepro": [0, 0], "all": [0, 0]}

ALPHA_PHI = (-160.0, -20.0)
ALPHA_PSI = (-120.0, 50.0)
ZETA_PSI = (40.0, 100.0)
ZETA_PHI = (-180.0, -90.0)

for f in sorted(glob.glob(os.path.join(PDBDIR, "*.pdb"))):
    m = KS.analyse(f)
    res, ss, dih = m["residues"], m["ss"], m["dihedrals"]
    for i, r in enumerate(res):
        pl = r["bfactor"]
        hi = pl is not None and pl >= PLDDT
        # ---- control 1
        if hi:
            if r["resname"] != "PRO":
                lst = m["real_energies"].get(i, [])
                if lst:
                    real_by_ss[ss[i]].append(lst[0][1])
            else:
                lst = m["cf_energies"].get(i, [])
                if lst:
                    cf_pro_by_ss[ss[i]].append(lst[0][1])
        # ---- control 2
        phi, psi, _ = dih[i]
        if phi is None or psi is None:
            continue
        in_a = (ALPHA_PHI[0] <= phi <= ALPHA_PHI[1]
                and ALPHA_PSI[0] <= psi <= ALPHA_PSI[1])
        in_z = (ZETA_PHI[0] <= phi <= ZETA_PHI[1]
                and ZETA_PSI[0] <= psi <= ZETA_PSI[1])
        is_prepro = i + 1 < len(res) and res[i + 1]["resname"] == "PRO"
        for tag, cond in (("all", True), ("prepro", is_prepro)):
            if not cond:
                continue
            alpha[tag][1] += 1
            alpha[tag][0] += 1 if in_a else 0
            zeta[tag][1] += 1
            zeta[tag][0] += 1 if in_z else 0
        if hi:
            for tag, cond in (("all_hi", True), ("prepro_hi", is_prepro)):
                if not cond:
                    continue
                alpha[tag][1] += 1
                alpha[tag][0] += 1 if in_a else 0


def q(v):
    v = sorted(v)
    if not v:
        return None
    n = len(v)
    return {"n": n, "min": round(v[0], 3), "p25": round(v[n // 4], 3),
            "median": round(v[n // 2], 3), "p75": round(v[3 * n // 4], 3),
            "max": round(v[-1], 3),
            "frac_below_-0.5": round(sum(1 for x in v if x < -0.5) / n, 4),
            "frac_below_-2.0": round(sum(1 for x in v if x < -2.0) / n, 4)}


out = {
    "control_1_donor_energy_yardstick": {
        "measure": "strongest backbone N-H...O=C Kabsch-Sander energy in kcal/mol "
                   "per residue, at pLDDT >= 70, in the 46 predicted models; "
                   "real donors are every non-proline residue, counterfactual "
                   "donors are prolines given the amide hydrogen DSSP would place "
                   "if they were not prolines, on the UNRELAXED backbone",
        "real_non_proline_by_dssp": {k: q(v) for k, v in sorted(real_by_ss.items())},
        "counterfactual_proline_by_dssp": {k: q(v) for k, v in sorted(cf_pro_by_ss.items())},
    },
    "control_2_preproline": {
        "alpha_basin": {
            "definition": "phi in [%g,%g] and psi in [%g,%g]" % (ALPHA_PHI + ALPHA_PSI),
            "all_residues": {"in": alpha["all"][0], "n": alpha["all"][1],
                             "frac": round(alpha["all"][0] / alpha["all"][1], 4)},
            "preproline_residues": {"in": alpha["prepro"][0], "n": alpha["prepro"][1],
                                    "frac": round(alpha["prepro"][0] / alpha["prepro"][1], 4)},
            "all_residues_plddt70": {"in": alpha["all_hi"][0], "n": alpha["all_hi"][1],
                                     "frac": round(alpha["all_hi"][0] / alpha["all_hi"][1], 4)},
            "preproline_plddt70": {"in": alpha["prepro_hi"][0], "n": alpha["prepro_hi"][1],
                                   "frac": round(alpha["prepro_hi"][0] / alpha["prepro_hi"][1], 4)},
        },
        "zeta_basin": {
            "definition": "phi in [%g,%g] and psi in [%g,%g]" % (ZETA_PHI + ZETA_PSI),
            "all_residues": {"in": zeta["all"][0], "n": zeta["all"][1],
                             "frac": round(zeta["all"][0] / zeta["all"][1], 4)},
            "preproline_residues": {"in": zeta["prepro"][0], "n": zeta["prepro"][1],
                                    "frac": round(zeta["prepro"][0] / zeta["prepro"][1], 4)},
        },
    },
}
print(json.dumps(out, indent=1))
with open(os.path.join(os.path.dirname(PDBDIR.rstrip("/\\")), "out",
                       "Q2-controls.json"), "w") as fh:
    json.dump(out, fh, indent=1)
