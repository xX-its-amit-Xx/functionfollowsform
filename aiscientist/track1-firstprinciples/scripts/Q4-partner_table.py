"""Q4 - Buried charge and the partner: build partner_table.csv from the predicted models.

Usage:
  python -P Q4-partner_table.py <features_dir> <models_dir> <out_dir>

Reads  : <features_dir>/residue_features.csv   (the 19,578 missense rows; owned by the features stream)
         <models_dir>/AF-*.pdb                 (AlphaFold v6 predicted models, same version as the rsa/plddt columns)
         <models_dir>/_manifest.json
Writes : <out_dir>/Q4-partner_table.csv        one row per buried-charge-introduction row
         <out_dir>/Q4-salt_bridge_sweep.json   cut-off x pLDDT-floor sweep, fired-row counts
         <out_dir>/Q4-model_identity_check.json independent re-verification of residue identity in the model

EVERY structural number here is from a PREDICTED model and is labelled predicted.
No LFC column is read for any threshold or cut-off choice: the sweep counts rows, not hits.
"""
import csv
import json
import math
import os
import sys
from collections import Counter, defaultdict

features_dir, models_dir, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out_dir, exist_ok=True)

# ---------------------------------------------------------------- chemistry
# Formal side-chain charge at pH ~7.2, from first principles (carboxylate -1,
# ammonium +1, guanidinium +1). Histidine is treated as a WEAK/ambiguous partner,
# not a full charge: its side-chain pKa is near 6.0, so at pH 7.2 most of the
# population is neutral. It is reported in its own columns, never folded into the call.
CHARGED = {
    "ASP": (-1.0, ("OD1", "OD2")),
    "GLU": (-1.0, ("OE1", "OE2")),
    "LYS": (+1.0, ("NZ",)),
    "ARG": (+1.0, ("NE", "NH1", "NH2")),
}
WEAK = {"HIS": (+0.1, ("ND1", "NE2"))}

THREE = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU",
    "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE",
    "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}
ONE = {v: k for k, v in THREE.items()}

# charge of the ALT residue's side chain (the one the editor introduces)
ALT_CHARGE = {"D": -1.0, "E": -1.0, "K": +1.0, "R": +1.0}

# Water molecular volume in bulk, from molar mass and density only:
# 18.015 g/mol / 6.02214076e23 /mol = 2.9915e-23 g, at 1.000 g/cm^3 -> 2.9915e-23 cm^3 = 29.915 A^3.
WATER_VOLUME_A3 = 29.915
# Mean volume per protein heavy atom, DERIVED (see the companion .md): protein partial specific
# volume 0.73 cm^3/g (textbook value, UNVERIFIED in this session) x mean residue mass 110 Da
# / mean 7.8 heavy atoms per residue = 17.1 A^3. Used ONLY for the readability conversion column.
HEAVY_ATOM_VOLUME_A3 = 17.1

RADII = (6.0, 8.0, 10.0)
CUTOFFS = (3.0, 3.2, 3.5, 4.0, 4.5, 5.0, 6.0)
PLDDT_FLOORS = (0, 50, 70, 90)
HBOND_CUT = 3.5


def pdb_atoms(path):
    """Return per-residue dict: resseq -> {'name':resname, 'plddt':float, 'atoms':{atomname:(x,y,z)}}
    plus a flat list of heavy-atom coordinates. AlphaFold stores pLDDT in the B-factor column."""
    res = {}
    heavy = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln.startswith("ATOM"):
                continue
            alt = ln[16]
            if alt not in (" ", "A"):
                continue
            name = ln[12:16].strip()
            if name.startswith("H") or ln[76:78].strip() == "H":
                continue
            resname = ln[17:20].strip()
            resseq = int(ln[22:26])
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            b = float(ln[60:66])
            r = res.get(resseq)
            if r is None:
                r = res[resseq] = {"name": resname, "plddt": b, "atoms": {}}
            r["atoms"][name] = (x, y, z)
            heavy.append((x, y, z))
    return res, heavy


class Grid:
    """Uniform 10 A cell hash over heavy atoms, so a neighbour count is O(neighbours)."""

    def __init__(self, pts, cell=10.0):
        self.cell = cell
        self.g = defaultdict(list)
        for p in pts:
            self.g[(int(p[0] // cell), int(p[1] // cell), int(p[2] // cell))].append(p)

    def within(self, p, r):
        c = self.cell
        n = int(r // c) + 1
        cx, cy, cz = int(p[0] // c), int(p[1] // c), int(p[2] // c)
        r2 = r * r
        k = 0
        for i in range(cx - n, cx + n + 1):
            for j in range(cy - n, cy + n + 1):
                for m in range(cz - n, cz + n + 1):
                    for q in self.g.get((i, j, m), ()):
                        dx, dy, dz = q[0] - p[0], q[1] - p[1], q[2] - p[2]
                        if dx * dx + dy * dy + dz * dz <= r2:
                            k += 1
        return k


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def centroid(pts):
    n = len(pts)
    return (sum(p[0] for p in pts) / n, sum(p[1] for p in pts) / n, sum(p[2] for p in pts) / n)


def fnum(x):
    try:
        return float(x)
    except Exception:
        return None


# ---------------------------------------------------------------- the class
rows = list(csv.DictReader(open(os.path.join(features_dir, "residue_features.csv"),
                                newline="", encoding="utf-8")))
mis = [r for r in rows if r["is_stop_gain"] == "False" and r["alt_aa"] not in ("*", "")]
cls = [r for r in mis
       if r["alt_aa"] in ALT_CHARGE and fnum(r["rsa"]) is not None and fnum(r["rsa"]) < 0.25]
assert len(mis) == 19578, len(mis)
assert len(cls) == 786, len(cls)

manifest = {m["alphafold_entry"]: m for m in json.load(
    open(os.path.join(models_dir, "_manifest.json"), encoding="utf-8"))["models"]
    if m.get("alphafold_entry")}

# ---------------------------------------------------------------- per gene
by_gene = defaultdict(list)
for r in cls:
    by_gene[r["gene"]].append(r)

out = []
identity = {}
cache = {}
for gene in sorted(by_gene):
    grows = by_gene[gene]
    entry = grows[0]["alphafold_entry"]
    path = os.path.join(models_dir, entry + ".pdb") if entry else None
    if not entry or not os.path.exists(path):
        for r in grows:
            out.append({"gene": gene, "position": r["position"], "ref_aa": r["ref_aa"],
                        "alt_aa": r["alt_aa"], "editor": r["editor"], "cell_line": r["cell_line"],
                        "call": "no_model", "anchor_atom": "", "model_entry": entry or ""})
        identity[gene] = {"model": entry, "status": "NO_MODEL"}
        continue
    if entry not in cache:
        cache[entry] = pdb_atoms(path)
    res, heavy = cache[entry]
    grid = Grid(heavy)

    # ---- independent re-verification: does the model's residue match the screen's ref_aa?
    ok = bad = miss = 0
    for r in grows:
        cp = int(r["canonical_position"])
        rr = res.get(cp)
        if rr is None:
            miss += 1
        elif ONE.get(rr["name"]) == r["ref_aa"]:
            ok += 1
        else:
            bad += 1
    identity[gene] = {"model": entry, "rows": len(grows), "identity_ok": ok,
                      "identity_mismatch": bad, "residue_absent_from_model": miss,
                      "screen_sequence_id": grows[0]["screen_sequence_id"],
                      "af_sequence_equals_canonical": manifest.get(entry, {}).get(
                          "af_sequence_equals_canonical")}

    # ---- charged-group index for this model
    groups = []   # (resseq, resname, charge, [atom coords], plddt, 'strong'|'weak')
    for seq, rr in res.items():
        spec = CHARGED.get(rr["name"])
        kind = "strong"
        if spec is None:
            spec = WEAK.get(rr["name"])
            kind = "weak"
        if spec is None:
            continue
        q, names = spec
        pts = [rr["atoms"][n] for n in names if n in rr["atoms"]]
        if pts:
            groups.append((seq, rr["name"], q, pts, rr["plddt"], kind))
    # backbone termini carry a formal charge too (Barlow & Thornton counted them)
    if res:
        lo, hi = min(res), max(res)
        if "N" in res[lo]["atoms"]:
            groups.append((lo, "NTERM", +1.0, [res[lo]["atoms"]["N"]], res[lo]["plddt"], "strong"))
        for oxt in ("OXT", "O"):
            if oxt in res[hi]["atoms"]:
                groups.append((hi, "CTERM", -1.0, [res[hi]["atoms"][oxt]], res[hi]["plddt"], "strong"))
                break
    # all N/O atoms, for the hydrogen-bond donor/acceptor count
    polar = [(seq, n, p) for seq, rr in res.items() for n, p in rr["atoms"].items()
             if n[0] in ("N", "O")]

    for r in grows:
        cp = int(r["canonical_position"])
        rr = res.get(cp)
        rec = {"gene": gene, "position": r["position"], "canonical_position": cp,
               "ref_aa": r["ref_aa"], "alt_aa": r["alt_aa"], "editor": r["editor"],
               "cell_line": r["cell_line"], "n_guides": r["n_guides"],
               "rsa_predicted": r["rsa"], "plddt_site": r["plddt"],
               "model_entry": entry, "model_is_predicted": True,
               "screen_sequence_id": r["screen_sequence_id"]}
        if rr is None or ONE.get(rr["name"]) != r["ref_aa"]:
            rec["call"] = "model_residue_mismatch"
            rec["anchor_atom"] = ""
            out.append(rec)
            continue
        rec["plddt_site_from_model"] = round(rr["plddt"], 2)

        # ---- anchor: the reference residue's own charged group, or CA when there is none
        spec = CHARGED.get(rr["name"])
        if spec is not None and all(n in rr["atoms"] for n in spec[1]):
            q_ref, names = spec
            anchor_pts = [rr["atoms"][n] for n in names]
            rec["anchor_atom"] = "+".join(names)
            rec["anchor_is_reference_side_chain_charge"] = True
            rec["charge_ref_side_chain"] = q_ref
        else:
            # glycine (and any residue whose side-chain group is absent): no side chain to measure
            anchor_pts = [rr["atoms"]["CA"]] if "CA" in rr["atoms"] else []
            rec["anchor_atom"] = "CA"
            rec["anchor_is_reference_side_chain_charge"] = False
            rec["charge_ref_side_chain"] = 0.0
            q_ref = 0.0
        if not anchor_pts:
            rec["call"] = "anchor_atom_absent"
            out.append(rec)
            continue
        a_cen = centroid(anchor_pts)
        q_alt = ALT_CHARGE[r["alt_aa"]]
        rec["charge_alt_side_chain"] = q_alt

        # ---- burial depth as a continuum: protein heavy atoms within r of the anchor centroid
        for R in RADII:
            n = grid.within(a_cen, R)
            rec["n_heavy_atoms_within_%gA" % R] = n
        rec["waters_displaced_est_10A_derived"] = round(
            rec["n_heavy_atoms_within_10A"] * HEAVY_ATOM_VOLUME_A3 / WATER_VOLUME_A3, 1)

        # ---- hydrogen-bond donors/acceptors within 3.5 A of the anchor group
        hb = [(s, n) for (s, n, p) in polar
              if s != cp and min(dist(p, ap) for ap in anchor_pts) <= HBOND_CUT]
        rec["n_hbond_partners_3.5A"] = len(hb)
        rec["hbond_partners_3.5A"] = ";".join("%s%d:%s" % (ONE.get(res[s]["name"], "X"), s, n)
                                              for s, n in sorted(hb))

        # ---- charged partners, by the ACTUAL atom pair and by functional-group centroid
        found = []
        for (seq, name, q, pts, pl, kind) in groups:
            if seq == cp:
                continue
            dmin = min(dist(p, ap) for p in pts for ap in anchor_pts)
            if dmin > max(CUTOFFS):
                continue
            found.append({"seq": seq, "resname": name, "charge": q, "kind": kind,
                          "d_min_atom": round(dmin, 2),
                          "d_centroid": round(dist(centroid(pts), a_cen), 2),
                          "plddt": round(pl, 2)})
        found.sort(key=lambda d: d["d_min_atom"])

        def fmt(lst):
            return ";".join("%s%d(%s,q%+g,dmin%.2f,dcen%.2f,pLDDT%.1f)" % (
                ONE.get(d["resname"], d["resname"]), d["seq"], d["resname"], d["charge"],
                d["d_min_atom"], d["d_centroid"], d["plddt"]) for d in lst)

        for C in CUTOFFS:
            w = [d for d in found if d["d_min_atom"] <= C and d["kind"] == "strong"]
            rec["n_charged_partners_atom_%gA" % C] = len(w)
            rec["n_opposite_to_ref_atom_%gA" % C] = sum(1 for d in w if q_ref and d["charge"] * q_ref < 0)
            rec["n_same_as_alt_atom_%gA" % C] = sum(1 for d in w if d["charge"] * q_alt > 0)
            wc = [d for d in found if d["d_centroid"] <= C and d["kind"] == "strong"]
            rec["n_charged_partners_centroid_%gA" % C] = len(wc)

        p4 = [d for d in found if d["d_min_atom"] <= 4.0 and d["kind"] == "strong"]
        rec["partners_4A_atom"] = fmt(p4)
        rec["partners_4A_centroid"] = fmt([d for d in found if d["d_centroid"] <= 4.0 and d["kind"] == "strong"])
        rec["weak_his_partners_4A_atom"] = fmt([d for d in found if d["d_min_atom"] <= 4.0 and d["kind"] == "weak"])
        rec["nearest_charged_partner_any_distance"] = fmt(found[:1])
        rec["min_plddt_site_and_partners_4A"] = round(
            min([rr["plddt"]] + [d["plddt"] for d in p4]), 2)

        opp = [d for d in p4 if q_ref and d["charge"] * q_ref < 0]
        same_as_alt = [d for d in p4 if d["charge"] * q_alt > 0]
        rec["partner_opposite_to_ref_4A"] = fmt(opp)
        rec["partner_same_sign_as_alt_4A"] = fmt(same_as_alt)

        # ---- the call. Three named values, plus two that the data forces (see the .md).
        if not rec["anchor_is_reference_side_chain_charge"]:
            rec["call"] = "not_measurable_no_side_chain"
        elif not opp:
            rec["call"] = "no_partner_found"
        elif q_alt * q_ref < 0:
            rec["call"] = "charge_pair_reversed_into_repulsion"
        elif q_alt * q_ref > 0:
            rec["call"] = "charge_pair_retained_geometry_altered"
        else:
            rec["call"] = "charge_pair_destroyed"
        out.append(rec)

# ---------------------------------------------------------------- write
cols = []
for rec in out:
    for k in rec:
        if k not in cols:
            cols.append(k)
csv_path = os.path.join(out_dir, "Q4-partner_table.csv")
with open(csv_path, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    for rec in out:
        w.writerow(rec)
print("wrote", csv_path, len(out), "rows,", len(cols), "columns")

# ---------------------------------------------------------------- sweep
sweep = {"note": "fired-row counts only. No LFC is read anywhere in this file.",
         "class_rows": len(cls), "missense_rows": len(mis), "grid": {}}
meas = [r for r in out if r.get("anchor_is_reference_side_chain_charge")]
for C in CUTOFFS:
    for F in PLDDT_FLOORS:
        sub = [r for r in meas
               if fnum(r.get("min_plddt_site_and_partners_4A")) is not None
               and r["n_opposite_to_ref_atom_%gA" % C] > 0]
        subf = [r for r in sub if float(r["plddt_site_from_model"]) >= F]
        # pLDDT floor applied to the WEAKER of the two side chains, which is the honest floor
        subpair = [r for r in sub if float(r["min_plddt_site_and_partners_4A"]) >= F]
        rev = [r for r in subpair if r["ref_aa"] == "E" and r["alt_aa"] == "K"]
        sweep["grid"]["cut%.1fA_plddt%d" % (C, F)] = {
            "rows_with_opposite_partner": len(sub),
            "rows_site_plddt_ge_floor": len(subf),
            "rows_pair_min_plddt_ge_floor": len(subpair),
            "rows_reversed_into_repulsion_pair_floor": len(rev),
            "distinct_changes_pair_floor": len(set(
                (r["gene"], r["position"], r["ref_aa"], r["alt_aa"]) for r in subpair)),
            "genes_pair_floor": len(set(r["gene"] for r in subpair)),
        }
sweep["calls"] = dict(Counter(r["call"] for r in out))
sweep["calls_by_substitution"] = {("%s>%s" % k): dict(v) for k, v in
                                  ((k, Counter(r["call"] for r in out
                                               if (r["ref_aa"], r["alt_aa"]) == k))
                                   for k in sorted(set((r["ref_aa"], r["alt_aa"]) for r in out)))}
sweep["depth_quartiles_n_heavy_10A"] = {}
vals = sorted(r["n_heavy_atoms_within_10A"] for r in out if "n_heavy_atoms_within_10A" in r)
if vals:
    for name, f in (("min", 0.0), ("q1", 0.25), ("median", 0.5), ("q3", 0.75), ("max", 1.0)):
        sweep["depth_quartiles_n_heavy_10A"][name] = vals[min(len(vals) - 1, int(f * (len(vals) - 1)))]
    sweep["depth_quartiles_n_heavy_10A"]["n"] = len(vals)
with open(os.path.join(out_dir, "Q4-salt_bridge_sweep.json"), "w", encoding="utf-8") as fh:
    json.dump(sweep, fh, indent=1)
with open(os.path.join(out_dir, "Q4-model_identity_check.json"), "w", encoding="utf-8") as fh:
    json.dump(identity, fh, indent=1)
print(json.dumps(sweep["calls"], indent=1))
print(json.dumps(sweep["calls_by_substitution"], indent=1))
print("depth n_heavy_10A:", sweep["depth_quartiles_n_heavy_10A"])
