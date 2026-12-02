#!/usr/bin/env python
"""CONTROL 3 -- the pre-proline depletion, with the composition confound held off.

Residues before a proline are 7-fold depleted of the alpha-helical Ramachandran
basin.  Before that can be called a pre-proline effect, the obvious alternative
has to be ruled out: residues before a proline are concentrated in loops,
because proline itself is, and loop residues are not in the alpha basin either.
So the comparison is repeated INSIDE each DSSP secondary-structure class, which
is the thing that differs most between the two groups.

Usage: python -P controls2.py <pdb_dir> <out_json>
"""
import glob
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ks_hbond as KS  # noqa: E402

PDBDIR, OUT = sys.argv[1], sys.argv[2]
PLDDT = 70.0
ALPHA = ((-160.0, -20.0), (-120.0, 50.0))
ZETA = ((-180.0, -90.0), (40.0, 100.0))

cells = defaultdict(lambda: {"n": 0, "alpha": 0, "zeta": 0})
for f in sorted(glob.glob(os.path.join(PDBDIR, "*.pdb"))):
    m = KS.analyse(f)
    res, ss, dih = m["residues"], m["ss"], m["dihedrals"]
    for i, r in enumerate(res):
        if r["bfactor"] is None or r["bfactor"] < PLDDT:
            continue
        phi, psi, _ = dih[i]
        if phi is None or psi is None:
            continue
        prepro = i + 1 < len(res) and res[i + 1]["resname"] == "PRO"
        # a proline itself cannot sit in the alpha basin the same way, and a
        # pre-proline that IS a proline is a polyproline case; keep it separate
        key = (ss[i], "pre_proline" if prepro else "other",
               "is_proline" if r["resname"] == "PRO" else "not_proline")
        c = cells[key]
        c["n"] += 1
        c["alpha"] += 1 if (ALPHA[0][0] <= phi <= ALPHA[0][1]
                            and ALPHA[1][0] <= psi <= ALPHA[1][1]) else 0
        c["zeta"] += 1 if (ZETA[0][0] <= phi <= ZETA[0][1]
                           and ZETA[1][0] <= psi <= ZETA[1][1]) else 0

rows = []
for ssc in sorted({k[0] for k in cells}):
    a = cells.get((ssc, "pre_proline", "not_proline"), {"n": 0, "alpha": 0, "zeta": 0})
    b = cells.get((ssc, "other", "not_proline"), {"n": 0, "alpha": 0, "zeta": 0})
    rows.append({
        "dssp": ssc,
        "preproline_n": a["n"], "preproline_in_alpha": a["alpha"],
        "preproline_frac_alpha": round(a["alpha"] / a["n"], 4) if a["n"] else None,
        "other_n": b["n"], "other_in_alpha": b["alpha"],
        "other_frac_alpha": round(b["alpha"] / b["n"], 4) if b["n"] else None,
        "ratio": (round((a["alpha"] / a["n"]) / (b["alpha"] / b["n"]), 3)
                  if a["n"] and b["n"] and b["alpha"] else None),
        "preproline_frac_zeta": round(a["zeta"] / a["n"], 4) if a["n"] else None,
        "other_frac_zeta": round(b["zeta"] / b["n"], 4) if b["n"] else None,
    })
out = {"measure": "residues at pLDDT >= 70 in the 46 predicted models, excluding "
                  "prolines themselves; alpha basin phi in [-160,-20] and psi in "
                  "[-120,50]; zeta basin phi in [-180,-90] and psi in [40,100]; "
                  "pre-proline means the NEXT residue is a proline",
       "by_dssp_class": rows}
print(json.dumps(out, indent=1))
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=1)
