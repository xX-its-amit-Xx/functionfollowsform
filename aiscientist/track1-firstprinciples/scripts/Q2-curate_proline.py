#!/usr/bin/env python
"""Q2 curation: classify every proline-loss row by what the proline was doing,
using a real Kabsch-Sander backbone hydrogen-bond assignment.

Usage: python -P curate_proline.py <repo_root> <pdb_dir> <out_dir>

Writes <out_dir>/Q2-proline_classes.csv and <out_dir>/Q2-proline_stats.json.
Reads only our own curated CSVs plus the 46 downloaded predicted models.
"""
import csv
import json
import math
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ks_hbond as KS  # noqa: E402

REPO, PDBDIR, OUTDIR = sys.argv[1], sys.argv[2], sys.argv[3]

HB_CUT_MAIN = -0.5          # kcal/mol, the Kabsch-Sander default
HB_CUT_SWEEP = [-0.1, -0.3, -0.5, -1.0, -1.5, -2.0, -3.0]
PLDDT_FLOOR_MAIN = 70.0     # D-020
PLDDT_SWEEP = [0.0, 50.0, 70.0, 90.0]
CIS_OMEGA_MAX = 90.0        # |omega| below this is a cis peptide bond

# fatal thresholds: 5th percentile of non-targeting control guides per
# (editor, cell line), copied from features/baseline_results.json "_meta".
FATAL_CUT = {
    ("be3", "A375"): -0.88244, ("be3", "HA1E"): -0.63979,
    ("be3", "HAP1"): -0.83590, ("be3", "MELJUSO"): -0.83232,
    ("be3", "OVCAR8"): -0.89146, ("be4", "A375"): -0.93165,
}


def fnum(s):
    if s in ("", None, "None"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


# ------------------------------------------------------- load our curated rows
feat = []
with open(os.path.join(REPO, "features", "residue_features.csv"), newline="") as fh:
    for r in csv.DictReader(fh):
        if r["ref_aa"] != "P":
            continue
        if r["is_stop_gain"] == "True" or r["alt_aa"] in ("*", "X", ""):
            continue
        feat.append(r)
print("proline-loss rows (ref_aa==P, not stop-gain):", len(feat))
print("substitution types:", dict(Counter(r["ref_aa"] + ">" + r["alt_aa"] for r in feat)))

ann = defaultdict(dict)
with open(os.path.join(REPO, "features", "residue_annotation.csv"), newline="") as fh:
    for r in csv.DictReader(fh):
        ann[r["gene"]][int(r["position"])] = r

# ------------------------------------------------------- run the assignment
genes = sorted({r["gene"] for r in feat})
print("genes with proline-loss rows:", len(genes))
models = {}
for g in genes:
    p = os.path.join(PDBDIR, g + ".pdb")
    if not os.path.exists(p):
        models[g] = None
        print("  NO MODEL:", g)
        continue
    models[g] = KS.analyse(p, cutoff=HB_CUT_MAIN)
    print("  analysed %-10s %4d residues" % (g, len(models[g]["residues"])))


def run_bounds(ss, i):
    """Maximal block of identical secondary-structure code containing i."""
    a = b = i
    while a - 1 >= 0 and ss[a - 1] == ss[i]:
        a -= 1
    while b + 1 < len(ss) and ss[b + 1] == ss[i]:
        b += 1
    return a, b


def best_bond(lst, idx_of_interest=None):
    """(partner_index, energy) of the strongest bond in a sorted list, or None."""
    if not lst:
        return None, None
    return lst[0][0], lst[0][1]


def resid_label(res, k):
    r = res[k]
    return "%s%d" % (r["aa"], r["resseq"])


EXP_SS_KEYS = ("Helix", "Beta strand", "Turn")

out_rows = []
for r in feat:
    g, pos = r["gene"], int(r["position"])
    a = ann[g].get(pos)
    canon = None
    if a and a["canonical_position"] not in ("", None):
        canon = int(float(a["canonical_position"]))
    m = models.get(g)
    rec = {
        "gene": g, "position": pos, "canonical_position": canon,
        "ref_aa": r["ref_aa"], "alt_aa": r["alt_aa"],
        "substitution": r["ref_aa"] + ">" + r["alt_aa"],
        "editor": r["editor"], "cell_line": r["cell_line"],
        "n_guides": r["n_guides"], "lfc_mean": r["lfc_mean"],
        "uniprot_accession": r["uniprot_accession"],
        "screen_sequence_id": r["screen_sequence_id"],
        "alphafold_entry": r.get("alphafold_entry", ""),
        "pipeline_plddt": r.get("plddt", ""),
        "pipeline_rsa": r.get("rsa", ""),
        "pipeline_approx_ss": r.get("approx_secondary_structure", ""),
        "pipeline_phi_deg": a["phi_deg"] if a else "",
        "pipeline_psi_deg": a["psi_deg"] if a else "",
    }
    cut = FATAL_CUT.get((r["editor"], r["cell_line"]))
    lfc = fnum(r["lfc_mean"])
    rec["fatal_threshold_lfc"] = cut
    rec["is_fatal"] = ("" if (cut is None or lfc is None) else str(lfc < cut))

    # experimental (UniProt) secondary structure, the independent witness
    types = (r.get("uniprot_feature_types") or "").split(";")
    exp = [t for t in EXP_SS_KEYS if t in types]
    rec["uniprot_exp_ss"] = "|".join(exp)
    rec["has_uniprot_exp_ss"] = str(bool(exp))

    # ---- geometry
    defaults = dict(
        structure_usable="False", structure_note="", model_len="",
        model_resname="", plddt="", phi_deg="", psi_deg="", omega_deg="",
        psi_prev_deg="", phi_next_deg="", is_cis="",
        dssp_ss="", dssp_ss_prev="", dssp_ss_next="",
        helix_code="", helix_len="", pos_in_helix="",
        dist_from_helix_nterm="", dist_from_helix_cterm="",
        acceptor_partner="", acceptor_energy_kcal="", acceptor_ON_dist_A="",
        cf_donor_partner="", cf_donor_energy_kcal="", cf_donor_HO_dist_A="",
        cf_donor_NO_dist_A="", cf_donor_satisfied="",
        prev_donor_partner="", prev_donor_energy_kcal="",
        next_donor_partner="", next_donor_energy_kcal="",
        nturn4_acceptor="", nturn3_acceptor="",
        proline_class="no_structure", hbond_axis="", hinge_axis="",
    )
    rec.update(defaults)

    if m is None:
        rec["structure_note"] = "no AlphaFold DB model for this accession"
        out_rows.append(rec)
        continue
    res = m["residues"]
    by_seq = {x["resseq"]: k for k, x in enumerate(res)}
    rec["model_len"] = len(res)
    key = canon if canon is not None else pos
    if key not in by_seq:
        rec["structure_note"] = "canonical_position %s absent from model" % key
        out_rows.append(rec)
        continue
    i = by_seq[key]
    rec["model_resname"] = res[i]["resname"]
    if res[i]["aa"] != "P":
        rec["structure_note"] = ("model residue is %s, screen says P -- numbering "
                                 "does not authenticate" % res[i]["resname"])
        out_rows.append(rec)
        continue
    rec["structure_usable"] = "True"
    rec["plddt"] = res[i]["bfactor"]
    phi, psi, omega = m["dihedrals"][i]
    rec["phi_deg"] = None if phi is None else round(phi, 1)
    rec["psi_deg"] = None if psi is None else round(psi, 1)
    rec["omega_deg"] = None if omega is None else round(omega, 1)
    rec["psi_prev_deg"] = (None if i == 0 or m["dihedrals"][i - 1][1] is None
                           else round(m["dihedrals"][i - 1][1], 1))
    rec["phi_next_deg"] = (None if i + 1 >= len(res) or m["dihedrals"][i + 1][0] is None
                           else round(m["dihedrals"][i + 1][0], 1))
    rec["is_cis"] = "" if omega is None else str(abs(omega) < CIS_OMEGA_MAX)

    ss = m["ss"]
    rec["dssp_ss"] = ss[i]
    rec["dssp_ss_prev"] = ss[i - 1] if i > 0 else ""
    rec["dssp_ss_next"] = ss[i + 1] if i + 1 < len(ss) else ""
    if ss[i] in ("H", "G", "I"):
        a0, b0 = run_bounds(ss, i)
        rec["helix_code"] = ss[i]
        rec["helix_len"] = b0 - a0 + 1
        rec["pos_in_helix"] = i - a0 + 1
        rec["dist_from_helix_nterm"] = i - a0
        rec["dist_from_helix_cterm"] = b0 - i

    # the proline's own carbonyl as an ACCEPTOR (real, unmodified)
    donors = [(d, e) for d, lst in m["real_energies"].items()
              for (acc, e) in lst if acc == i]
    donors.sort(key=lambda t: t[1])
    if donors:
        d, e = donors[0]
        rec["acceptor_partner"] = resid_label(res, d)
        rec["acceptor_energy_kcal"] = round(e, 3)
        if "N" in res[d]["atoms"] and "O" in res[i]["atoms"]:
            rec["acceptor_ON_dist_A"] = round(
                KS.dist(res[d]["atoms"]["N"], res[i]["atoms"]["O"]), 2)

    # THE COUNTERFACTUAL: the amide hydrogen the substitution restores
    cf = m["cf_energies"].get(i, [])
    if cf:
        j, e = cf[0]
        rec["cf_donor_partner"] = resid_label(res, j)
        rec["cf_donor_energy_kcal"] = round(e, 3)
        rec["cf_donor_satisfied"] = str(e < HB_CUT_MAIN)
        # the H position in m["residues"] is the counterfactual one (force_all)
        h = res[i].get("H")
        if h and "O" in res[j]["atoms"]:
            rec["cf_donor_HO_dist_A"] = round(KS.dist(h, res[j]["atoms"]["O"]), 2)
        if "N" in res[i]["atoms"] and "O" in res[j]["atoms"]:
            rec["cf_donor_NO_dist_A"] = round(
                KS.dist(res[i]["atoms"]["N"], res[j]["atoms"]["O"]), 2)
    else:
        rec["cf_donor_satisfied"] = "False"

    for lab, k in (("prev", i - 1), ("next", i + 1)):
        if 0 <= k < len(res):
            p, e = best_bond(m["real_energies"].get(k, []))
            if p is not None:
                rec[lab + "_donor_partner"] = resid_label(res, p)
                rec[lab + "_donor_energy_kcal"] = round(e, 3)

    def nturn_acc(k):
        if i + k >= len(res):
            return "False"
        lst = m["real_energies"].get(i + k, [])
        return str(any(acc == i and e < HB_CUT_MAIN for acc, e in lst))
    rec["nturn4_acceptor"] = nturn_acc(4)
    rec["nturn3_acceptor"] = nturn_acc(3)

    # ---- the two mechanism axes, measured not assumed
    sat = rec["cf_donor_satisfied"] == "True"
    rec["hbond_axis"] = "donor_restored_and_satisfied" if sat else "donor_restored_unsatisfied"
    rec["hinge_axis"] = ("inside_hbonded_element" if ss[i] in ("H", "G", "I", "E", "B")
                         else "free_backbone")

    # ---- the class, in priority order.
    # The pLDDT floor comes FIRST and the cis call second.  An earlier version
    # had them the other way round and reported 306 cis-proline rows; 300 of
    # those 306 sat below pLDDT 70, where AlphaFold emits non-trans peptide
    # bonds at 16.5% for every residue type.  Ordering the gate first is the
    # difference between a finding and an artefact.
    plddt = rec["plddt"]
    if plddt is not None and plddt < PLDDT_FLOOR_MAIN:
        cls = "low_confidence_or_disordered"
    elif rec["is_cis"] == "True":
        cls = "cis_proline"
    elif ss[i] in ("H", "G", "I"):
        if rec["dist_from_helix_nterm"] <= 3 and not sat:
            cls = "helix_N_cap"
        else:
            cls = "helix_interior_kink"
    elif ss[i] in ("E", "B"):
        cls = "strand_or_ppii"
    elif (phi is not None and psi is not None
          and -180 <= phi <= -40 and (90 <= psi <= 180 or -180 <= psi <= -150)):
        cls = "strand_or_ppii"
    else:
        cls = "coil_turn_other"
    rec["proline_class"] = cls
    out_rows.append(rec)

# ------------------------------------------------------- write
os.makedirs(OUTDIR, exist_ok=True)
cols = list(out_rows[0].keys())
path = os.path.join(OUTDIR, "Q2-proline_classes.csv")
with open(path, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    for r in out_rows:
        w.writerow(r)
print("wrote", path, len(out_rows), "rows,", len(cols), "columns")

# ------------------------------------------------------- stats
def tally(rows, key):
    return dict(Counter(r[key] for r in rows))


def fatal_rate(rows):
    lab = [r["is_fatal"] for r in rows if r["is_fatal"] in ("True", "False")]
    if not lab:
        return None, 0
    return round(sum(1 for x in lab if x == "True") / len(lab), 4), len(lab)


stats = {
    "n_rows": len(out_rows),
    "n_distinct_changes": len({(r["gene"], r["position"], r["alt_aa"]) for r in out_rows}),
    "n_genes": len({r["gene"] for r in out_rows}),
    "substitutions": tally(out_rows, "substitution"),
    "hb_cutoff_kcal": HB_CUT_MAIN,
    "plddt_floor": PLDDT_FLOOR_MAIN,
    "cis_omega_max_deg": CIS_OMEGA_MAX,
    "class_counts": tally(out_rows, "proline_class"),
    "structure_usable": tally(out_rows, "structure_usable"),
    "structure_notes": tally(out_rows, "structure_note"),
    "dssp_ss_counts": tally(out_rows, "dssp_ss"),
    "pipeline_approx_ss_counts": tally(out_rows, "pipeline_approx_ss"),
    "cf_donor_satisfied": tally(out_rows, "cf_donor_satisfied"),
    "has_uniprot_exp_ss": tally(out_rows, "has_uniprot_exp_ss"),
    "uniprot_exp_ss_counts": tally(out_rows, "uniprot_exp_ss"),
    "is_cis": tally(out_rows, "is_cis"),
    "fatal_overall": fatal_rate(out_rows),
    "fatal_by_class": {},
    "fatal_by_hbond_axis": {},
    "fatal_by_substitution": {},
    "genes_without_model": sorted({r["gene"] for r in out_rows if r["structure_note"]
                                   .startswith("no AlphaFold")}),
}
for k in sorted(set(r["proline_class"] for r in out_rows)):
    sub = [r for r in out_rows if r["proline_class"] == k]
    fr, nn = fatal_rate(sub)
    stats["fatal_by_class"][k] = {"n_rows": len(sub), "n_labelled": nn,
                                  "fatal_rate": fr,
                                  "n_genes": len({r["gene"] for r in sub}),
                                  "n_distinct_changes": len({(r["gene"], r["position"],
                                                              r["alt_aa"]) for r in sub})}
for k in sorted(set(r["hbond_axis"] for r in out_rows)):
    sub = [r for r in out_rows if r["hbond_axis"] == k]
    fr, nn = fatal_rate(sub)
    stats["fatal_by_hbond_axis"][k] = {"n_rows": len(sub), "n_labelled": nn, "fatal_rate": fr}
for k in sorted(set(r["substitution"] for r in out_rows)):
    sub = [r for r in out_rows if r["substitution"] == k]
    fr, nn = fatal_rate(sub)
    stats["fatal_by_substitution"][k] = {"n_rows": len(sub), "n_labelled": nn, "fatal_rate": fr}

# agreement between our DSSP assignment and the UniProt experimental annotation
agree = {"helix": [0, 0], "strand": [0, 0], "turn": [0, 0]}
for r in out_rows:
    if r["structure_usable"] != "True" or not r["uniprot_exp_ss"]:
        continue
    e, d = r["uniprot_exp_ss"], r["dssp_ss"]
    if "Helix" in e:
        agree["helix"][1] += 1
        agree["helix"][0] += 1 if d in ("H", "G", "I") else 0
    if "Beta strand" in e:
        agree["strand"][1] += 1
        agree["strand"][0] += 1 if d in ("E", "B") else 0
    if "Turn" in e:
        agree["turn"][1] += 1
        agree["turn"][0] += 1 if d in ("T",) else 0
stats["dssp_vs_uniprot_experimental"] = {
    k: {"agree": v[0], "n": v[1], "frac": (round(v[0] / v[1], 4) if v[1] else None)}
    for k, v in agree.items()}

# same comparison for the DERIVED column, so the two can be ranked
agree2 = {"helix": [0, 0], "strand": [0, 0]}
for r in out_rows:
    if r["structure_usable"] != "True" or not r["uniprot_exp_ss"]:
        continue
    e, d = r["uniprot_exp_ss"], r["pipeline_approx_ss"]
    if "Helix" in e:
        agree2["helix"][1] += 1
        agree2["helix"][0] += 1 if d == "approx_helix" else 0
    if "Beta strand" in e:
        agree2["strand"][1] += 1
        agree2["strand"][0] += 1 if d == "approx_strand" else 0
stats["approxss_vs_uniprot_experimental"] = {
    k: {"agree": v[0], "n": v[1], "frac": (round(v[0] / v[1], 4) if v[1] else None)}
    for k, v in agree2.items()}

# phi/psi agreement with the pipeline: an internal check on my dihedral code
dev = []
for r in out_rows:
    a, b = fnum(str(r["phi_deg"])), fnum(str(r["pipeline_phi_deg"]))
    if a is not None and b is not None:
        d = abs(a - b)
        dev.append(min(d, 360 - d))
stats["phi_vs_pipeline"] = {
    "n": len(dev),
    "max_abs_deg": round(max(dev), 3) if dev else None,
    "n_over_1_deg": sum(1 for d in dev if d > 1.0),
}

# ---- sweeps
sweep = []
for cut in HB_CUT_SWEEP:
    nsat = nbond = 0
    for r in out_rows:
        e = fnum(str(r["cf_donor_energy_kcal"]))
        if r["structure_usable"] != "True":
            continue
        nbond += 1
        if e is not None and e < cut:
            nsat += 1
    sweep.append({"hb_cutoff_kcal": cut, "n_usable": nbond,
                  "n_cf_donor_satisfied": nsat,
                  "frac": round(nsat / nbond, 4) if nbond else None})
stats["cf_donor_sweep"] = sweep

pl = []
for floor in PLDDT_SWEEP:
    sub = [r for r in out_rows if r["structure_usable"] == "True"
           and r["plddt"] is not None and r["plddt"] >= floor]
    fr, nn = fatal_rate(sub)
    pl.append({"plddt_floor": floor, "n_rows": len(sub), "n_labelled": nn,
               "fatal_rate": fr,
               "n_genes": len({r["gene"] for r in sub})})
stats["plddt_sweep"] = pl

# class x fatal rate at pLDDT >= 70 only (the honest subset)
hon = {}
for k in sorted(set(r["proline_class"] for r in out_rows)):
    sub = [r for r in out_rows if r["proline_class"] == k
           and r["plddt"] is not None and r["plddt"] != "" and float(r["plddt"]) >= 70]
    fr, nn = fatal_rate(sub)
    hon[k] = {"n_rows": len(sub), "n_labelled": nn, "fatal_rate": fr,
              "n_genes": len({r["gene"] for r in sub})}
stats["fatal_by_class_plddt70"] = hon

# per-gene table for the biggest classes, to keep D-038's length confound visible
pg = {}
for g in sorted({r["gene"] for r in out_rows}):
    sub = [r for r in out_rows if r["gene"] == g]
    fr, nn = fatal_rate(sub)
    pg[g] = {"n_rows": len(sub), "n_labelled": nn, "fatal_rate": fr,
             "n_fatal": sum(1 for r in sub if r["is_fatal"] == "True"),
             "classes": tally(sub, "proline_class")}
stats["per_gene"] = pg

# pre-proline: psi(i-1) distribution for our prolines vs the whole 46 models
pre = [fnum(str(r["psi_prev_deg"])) for r in out_rows if r["structure_usable"] == "True"]
pre = [x for x in pre if x is not None]
allpsi, allpsi_prepro = [], []
for g, m in models.items():
    if m is None:
        continue
    res, dih = m["residues"], m["dihedrals"]
    for k in range(len(res) - 1):
        ps = dih[k][1]
        if ps is None:
            continue
        allpsi.append(ps)
        if res[k + 1]["resname"] == "PRO":
            allpsi_prepro.append(ps)


def basin(vals, lo, hi):
    return sum(1 for v in vals if lo <= v <= hi)


ZETA = (40.0, 100.0)
stats["preproline_psi"] = {
    "measure": "psi of residue i-1, degrees, from the 46 predicted models",
    "n_measured_proline_rows": len(pre),
    "rows_in_zeta_basin_40_100": basin(pre, *ZETA),
    "frac_rows_in_zeta": round(basin(pre, *ZETA) / len(pre), 4) if pre else None,
    "n_all_residues_with_psi": len(allpsi),
    "all_residues_in_zeta": basin(allpsi, *ZETA),
    "frac_all_in_zeta": round(basin(allpsi, *ZETA) / len(allpsi), 4) if allpsi else None,
    "n_preproline_positions_in_models": len(allpsi_prepro),
    "preproline_in_zeta": basin(allpsi_prepro, *ZETA),
    "frac_preproline_in_zeta": (round(basin(allpsi_prepro, *ZETA) / len(allpsi_prepro), 4)
                                if allpsi_prepro else None),
}

# cis-proline, over the whole models not just measured rows -- the denominator
ncis = ntot = 0
for g, m in models.items():
    if m is None:
        continue
    for k, r in enumerate(m["residues"]):
        if r["resname"] != "PRO":
            continue
        om = m["dihedrals"][k][2]
        if om is None:
            continue
        ntot += 1
        if abs(om) < CIS_OMEGA_MAX:
            ncis += 1
stats["cis_proline_whole_models"] = {
    "n_prolines_with_omega": ntot, "n_cis": ncis,
    "frac": round(ncis / ntot, 6) if ntot else None,
    "measure": "|omega| < 90 deg, omega = CA(i-1)-C(i-1)-N(i)-CA(i), over every "
               "proline in the 46 AlphaFold predicted models"}


# ---------------------------------------------------------------------------
# Whole-model censuses.  Every row count above multiplies each distinct amino
# acid change by the number of cell lines it was measured in (5 or 6), so a
# row count overstates the independent evidence roughly six-fold.  Each table
# below therefore carries BOTH the row count and the distinct-position count.
# ---------------------------------------------------------------------------

def npos(rows):
    return len({(r["gene"], r["position"]) for r in rows})


def nchg(rows):
    return len({(r["gene"], r["position"], r["alt_aa"]) for r in rows})


def strat(rows):
    """Row count, distinct positions, distinct changes, genes, fatal rate, and
    the fatal rate inside each substitution type -- because substitution type
    is the first thing that differs between any two of these groups."""
    fr, nn = fatal_rate(rows)
    d = {"n_rows": len(rows), "n_positions": npos(rows), "n_changes": nchg(rows),
         "n_genes": len({r["gene"] for r in rows}), "n_labelled": nn,
         "n_fatal": sum(1 for r in rows if r["is_fatal"] == "True"),
         "fatal_rate": fr, "by_substitution": {}, "by_cell_line": {}}
    for s in sorted({r["substitution"] for r in rows}):
        sub = [r for r in rows if r["substitution"] == s]
        f2, n2 = fatal_rate(sub)
        d["by_substitution"][s] = {"n_rows": len(sub), "n_positions": npos(sub),
                                   "n_fatal": sum(1 for r in sub if r["is_fatal"] == "True"),
                                   "fatal_rate": f2}
    for s in sorted({r["cell_line"] for r in rows}):
        sub = [r for r in rows if r["cell_line"] == s]
        f2, n2 = fatal_rate(sub)
        d["by_cell_line"][s] = {"n_rows": len(sub), "n_fatal":
                                sum(1 for r in sub if r["is_fatal"] == "True"),
                                "fatal_rate": f2}
    d["median_n_guides"] = (sorted(int(r["n_guides"]) for r in rows)[len(rows) // 2]
                            if rows else None)
    d["frac_single_guide"] = (round(sum(1 for r in rows if r["n_guides"] == "1")
                                    / len(rows), 4) if rows else None)
    return d


stats["class_stratified"] = {k: strat([r for r in out_rows if r["proline_class"] == k])
                             for k in sorted({r["proline_class"] for r in out_rows})}
stats["hbond_axis_stratified"] = {k: strat([r for r in out_rows if r["hbond_axis"] == k])
                                  for k in sorted({r["hbond_axis"] for r in out_rows})}
stats["dssp_ss_stratified"] = {k: strat([r for r in out_rows if r["dssp_ss"] == k])
                               for k in sorted({r["dssp_ss"] for r in out_rows})}

# cis peptide bonds per pLDDT band, prolines and all residues, whole models.
bands = (("plddt_lt_50", 0, 50), ("plddt_50_70", 50, 70),
         ("plddt_70_90", 70, 90), ("plddt_ge_90", 90, 1e9))
cis_band = {k: {"pro_n": 0, "pro_cis": 0, "all_n": 0, "all_cis": 0}
            for k, _, _ in bands}
for g, m in models.items():
    if m is None:
        continue
    for k, r in enumerate(m["residues"]):
        om = m["dihedrals"][k][2]
        if om is None:
            continue
        pl = r["bfactor"]
        if pl is None:
            continue
        for nm, lo, hi in bands:
            if lo <= pl < hi:
                cis_band[nm]["all_n"] += 1
                cis_band[nm]["all_cis"] += 1 if abs(om) < CIS_OMEGA_MAX else 0
                if r["resname"] == "PRO":
                    cis_band[nm]["pro_n"] += 1
                    cis_band[nm]["pro_cis"] += 1 if abs(om) < CIS_OMEGA_MAX else 0
                break
for v in cis_band.values():
    v["pro_frac"] = round(v["pro_cis"] / v["pro_n"], 5) if v["pro_n"] else None
    v["all_frac"] = round(v["all_cis"] / v["all_n"], 5) if v["all_n"] else None
stats["cis_by_plddt_band"] = cis_band

# peptide bond length census: proves the omega values are not a parsing artefact
bl = []
for g, m in models.items():
    if m is None:
        continue
    res = m["residues"]
    for k in range(1, len(res)):
        if "C" in res[k - 1]["atoms"] and "N" in res[k]["atoms"]:
            bl.append(KS.dist(res[k - 1]["atoms"]["C"], res[k]["atoms"]["N"]))
bl.sort()
stats["peptide_bond_length_A"] = {
    "n": len(bl), "min": round(bl[0], 3), "max": round(bl[-1], 3),
    "median": round(bl[len(bl) // 2], 3),
    "n_above_1.5": sum(1 for x in bl if x > 1.5),
    "why": "a cis omega could be a parsing artefact; a peptide bond of the right "
           "length everywhere says the backbone was read correctly"}

# Is a proline position depleted of helix relative to its own model?
ss_pro = Counter()
ss_all = Counter()
for g, m in models.items():
    if m is None:
        continue
    for k, r in enumerate(m["residues"]):
        if r["bfactor"] is None or r["bfactor"] < PLDDT_FLOOR_MAIN:
            continue
        ss_all[m["ss"][k]] += 1
        if r["resname"] == "PRO":
            ss_pro[m["ss"][k]] += 1
tp, ta = sum(ss_pro.values()), sum(ss_all.values())
stats["proline_ss_enrichment_plddt70"] = {
    "measure": "DSSP code of every residue at pLDDT >= 70 in the 46 predicted "
               "models; proline positions against all positions",
    "n_proline": tp, "n_all": ta,
    "codes": {c: {"pro": ss_pro.get(c, 0), "all": ss_all.get(c, 0),
                  "pro_frac": round(ss_pro.get(c, 0) / tp, 4) if tp else None,
                  "all_frac": round(ss_all.get(c, 0) / ta, 4) if ta else None,
                  "enrichment": (round((ss_pro.get(c, 0) / tp) / (ss_all.get(c, 0) / ta), 3)
                                 if tp and ss_all.get(c) else None)}
              for c in sorted(set(ss_all) | set(ss_pro))}}

# the counterfactual donor, per DSSP class: the sharpest internal check there is.
# A proline deep inside a helix should have the i-4 carbonyl available; a proline
# at a helix N-terminus should not.  If that does not come out, the whole
# counterfactual is not measuring what it claims to.
cf_by = {}
for c in sorted({r["dssp_ss"] for r in out_rows if r["structure_usable"] == "True"}):
    sub = [r for r in out_rows if r["dssp_ss"] == c and r["structure_usable"] == "True"]
    en = [fnum(str(r["cf_donor_energy_kcal"])) for r in sub]
    en = sorted(x for x in en if x is not None)
    cf_by[c] = {"n_rows": len(sub), "n_positions": npos(sub),
                "n_satisfied_at_-0.5": sum(1 for r in sub
                                           if r["cf_donor_satisfied"] == "True"),
                "frac_satisfied": round(sum(1 for r in sub
                                            if r["cf_donor_satisfied"] == "True")
                                        / len(sub), 4) if sub else None,
                "median_energy": round(en[len(en) // 2], 3) if en else None,
                "best_energy": round(en[0], 3) if en else None}
stats["cf_donor_by_dssp_class"] = cf_by

hx = [r for r in out_rows if r["helix_code"] != ""]
cf_by_pos = {}
for d in range(0, 8):
    sub = [r for r in hx if r["dist_from_helix_nterm"] == d]
    if not sub:
        continue
    cf_by_pos[d] = {"n_rows": len(sub), "n_positions": npos(sub),
                    "frac_cf_satisfied": round(sum(1 for r in sub if
                                                   r["cf_donor_satisfied"] == "True")
                                               / len(sub), 4),
                    "n_fatal": sum(1 for r in sub if r["is_fatal"] == "True"),
                    "fatal_rate": fatal_rate(sub)[0]}
stats["cf_donor_by_distance_from_helix_nterm"] = cf_by_pos

# agreement with the experimental annotation, BOTH directions, with base rates
def agree_both(call_fn, exp_key):
    called = [r for r in out_rows if r["structure_usable"] == "True" and call_fn(r)]
    expd = [r for r in out_rows if r["structure_usable"] == "True"
            and exp_key in r["uniprot_exp_ss"]]
    both = [r for r in called if exp_key in r["uniprot_exp_ss"]]
    withexp = [r for r in out_rows if r["structure_usable"] == "True"
               and r["uniprot_exp_ss"]]
    return {
        "n_rows_called": len(called), "n_positions_called": npos(called),
        "n_rows_experimental": len(expd), "n_positions_experimental": npos(expd),
        "n_rows_both": len(both), "n_positions_both": npos(both),
        "recall_of_experimental": round(len(both) / len(expd), 4) if expd else None,
        "precision_against_experimental_subset":
            (round(len(both) / len([r for r in called if r["uniprot_exp_ss"]]), 4)
             if [r for r in called if r["uniprot_exp_ss"]] else None),
        "base_rate_of_the_call_over_all_usable_rows":
            round(len(called) / len([r for r in out_rows
                                     if r["structure_usable"] == "True"]), 4),
        "n_rows_with_any_experimental_ss": len(withexp),
    }


stats["agreement_two_directions"] = {
    "dssp_helix_vs_uniprot_Helix": agree_both(
        lambda r: r["dssp_ss"] in ("H", "G", "I"), "Helix"),
    "approx_helix_vs_uniprot_Helix": agree_both(
        lambda r: r["pipeline_approx_ss"] == "approx_helix", "Helix"),
    "dssp_strand_vs_uniprot_Beta_strand": agree_both(
        lambda r: r["dssp_ss"] in ("E", "B"), "Beta strand"),
    "approx_strand_vs_uniprot_Beta_strand": agree_both(
        lambda r: r["pipeline_approx_ss"] == "approx_strand", "Beta strand"),
}

sp = os.path.join(OUTDIR, "Q2-proline_stats.json")
with open(sp, "w") as fh:
    json.dump(stats, fh, indent=1)
print("wrote", sp)
print(json.dumps({k: stats[k] for k in
                  ("class_counts", "phi_vs_pipeline", "cis_by_plddt_band",
                   "peptide_bond_length_A", "cf_donor_by_dssp_class",
                   "cf_donor_by_distance_from_helix_nterm")}, indent=1))
