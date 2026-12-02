#!/usr/bin/env python
"""Q1-diagnostics.py -- the checks that decide whether Q1's rule is physics or
a structure-prediction artefact.  Run AFTER Q1-build_rama.py.

Run:  python -P Q1-diagnostics.py <repo root> <rama data dir>

Writes Q1-diagnostics.json next to this file and prints a human-readable report.
Six checks:
  1  the phi histogram for glycine, which explains why the positive-phi cut-off
     sweep over 0/+20/+30/+45 is INERT (no rows live in 0 < phi <= 45).
  2  the Ramachandran outlier rate of our own PREDICTED backbone, stratified by
     pLDDT and by whether UniProt carries an EXPERIMENTAL secondary structure
     annotation at that position.  The Top8000 library it is scored against has
     ~0.05% outliers by construction, so this is the calibration number.
  3  the glycine-loss rows the phi>0 proxy MISSES (contour outlier at phi <= 0).
  4  glycine at positive phi inside an experimentally annotated beta strand.
  5  the density-threshold sweep: the real free constants are MolProbity's
     favoured (0.02) and allowed (0.0005/0.0010/0.0020) cut-offs, not the phi
     cut-off.
  6  the discrimination table at the left-handed alpha bin: what each of the 16
     installable amino acids scores where glycine is most comfortable.
"""
import csv
import json
import os
import sys
import importlib.util
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "q1contours", os.path.join(HERE, "Q1-rama_contours.py"))
RC = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(RC)

INTRODUCED = ["C", "D", "E", "F", "H", "I", "K", "L", "M", "N",
              "Q", "R", "S", "T", "W", "Y"]
EXP_SS_TAGS = ("Helix", "Beta strand", "Turn")


def fnum(s):
    if s in (None, "", "NA", "?"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def main(root, rama_dir):
    contours, _ = RC.load_contours(rama_dir)
    out = {}

    # ---- rows produced by Q1-build_rama.py --------------------------------
    with open(os.path.join(HERE, "Q1-rama_rows.csv"), newline="",
              encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    geo = [r for r in rows if r["verdict"] != "NO_GEOMETRY"]
    for r in geo:
        r["_phi"] = float(r["phi"]); r["_psi"] = float(r["psi"])
        r["_plddt"] = fnum(r["plddt"]); r["_rsa"] = fnum(r["rsa"])
    gly = [r for r in geo if r["ref_aa"] == "G"]

    # ---- check 1: the phi histogram for glycine --------------------------
    bands = [(-180, -150), (-150, -120), (-120, -90), (-90, -60), (-60, -30),
             (-30, 0), (0, 15), (15, 30), (30, 45), (45, 60), (60, 75),
             (75, 90), (90, 120), (120, 180)]
    hist = []
    for lo, hi in bands:
        n = sum(1 for r in gly if lo < r["_phi"] <= hi)
        hist.append({"phi_band": "(%d,%d]" % (lo, hi), "gly_rows": n})
    out["check1_gly_phi_histogram"] = {
        "measure": "glycine-reference missense rows carrying a predicted phi, n=%d" % len(gly),
        "bands": hist,
        "rows_0_to_45_exclusive_of_0": sum(1 for r in gly if 0 < r["_phi"] <= 45),
        "rows_45_to_90": sum(1 for r in gly if 45 < r["_phi"] <= 90),
        "why_the_sweep_is_inert": ("the positive-phi cut-off sweep over 0/+20/+30/+45 "
                                   "returns identical counts because this many rows sit "
                                   "in 0 < phi <= 45"),
    }

    # ---- check 2: our predicted backbone's own outlier rate --------------
    def band_of(p):
        if p is None:
            return "no_pLDDT"
        for lo, hi in ((0, 50), (50, 70), (70, 90), (90, 101)):
            if lo <= p < hi:
                return "%d-%d" % (lo, hi)
        return "other"

    by_plddt = defaultdict(Counter)
    by_expss = defaultdict(Counter)
    for r in geo:
        by_plddt[band_of(r["_plddt"])][r["ref_call"]] += 1
        has = any(t in (r["exp_ss"] or "") for t in EXP_SS_TAGS)
        by_expss["experimental_ss_present" if has else "no_experimental_ss"][r["ref_call"]] += 1

    def rate(c):
        t = sum(c.values())
        return {"n": t, "favoured": c["F"], "allowed": c["A"], "outlier": c["O"],
                "pct_outlier": round(100.0 * c["O"] / t, 3) if t else None,
                "pct_favoured": round(100.0 * c["F"] / t, 2) if t else None}

    allc = Counter(r["ref_call"] for r in geo)
    out["check2_our_backbone_outlier_rate"] = {
        "measure": ("MolProbity Top8000 call for the REFERENCE residue at its own "
                    "AlphaFold-PREDICTED phi/psi, over the %d missense rows that "
                    "carry phi and psi" % len(geo)),
        "reference_library_outlier_rate_by_construction": "about 0.05% (1 in 2000), Williams 2018",
        "all_rows": rate(allc),
        "by_plddt_band": {k: rate(v) for k, v in sorted(by_plddt.items())},
        "by_experimental_ss": {k: rate(v) for k, v in by_expss.items()},
    }

    # same over EVERY annotated position, not only measured ones
    pos_calls = Counter()
    pos_by_plddt = defaultdict(Counter)
    seqs = {}
    with open(os.path.join(root, "features", "reference_sequences.json"),
              encoding="utf-8") as fh:
        for g, rec in json.load(fh)["genes"].items():
            seqs[g] = rec["sequence"]
    n_pos = 0
    with open(os.path.join(root, "features", "residue_annotation.csv"),
              newline="", encoding="utf-8") as fh:
        for a in csv.DictReader(fh):
            phi, psi = fnum(a["phi_deg"]), fnum(a["psi_deg"])
            if phi is None or psi is None:
                continue
            pos = int(a["position"]); seq = seqs.get(a["gene"], "")
            nxt = seq[pos] if seq and pos < len(seq) else ""
            cat = RC.rama_category(a["ref_aa"], nxt, cis_peptide=False)
            c, _ = RC.call(contours, cat, phi, psi)
            pos_calls[c] += 1
            pos_by_plddt[band_of(fnum(a["plddt"]))][c] += 1
            n_pos += 1
    out["check2b_all_annotated_positions"] = {
        "measure": "every row of features/residue_annotation.csv carrying phi and psi, n=%d" % n_pos,
        "all": rate(pos_calls),
        "by_plddt_band": {k: rate(v) for k, v in sorted(pos_by_plddt.items())},
    }

    # ---- check 3: what the phi>0 proxy misses ----------------------------
    missed = [r for r in gly if r["alt_call"] == "O" and r["_phi"] <= 0]
    out["check3_contour_outliers_at_negative_phi"] = {
        "measure": "glycine-loss rows whose replacement residue is a Ramachandran OUTLIER but whose predicted phi is <= 0",
        "rows": len(missed),
        "of_all_gly_loss_contour_outliers": sum(1 for r in gly if r["alt_call"] == "O"),
        "distinct_changes": len({(r["gene"], r["position"], r["alt_aa"]) for r in missed}),
        "genes": dict(Counter(r["gene"] for r in missed)),
        "types": dict(Counter("G>" + r["alt_aa"] for r in missed)),
        "phi_psi_examples": [{"gene": r["gene"], "position": r["position"],
                              "alt": r["alt_aa"], "phi": r["_phi"], "psi": r["_psi"],
                              "plddt": r["_plddt"], "alt_density": r["alt_density"]}
                             for r in missed[:12]],
        "plddt_ge_70": sum(1 for r in missed if r["_plddt"] is not None and r["_plddt"] >= 70),
    }

    # ---- check 4: positive-phi glycine inside an experimental strand -----
    strand_pos = [r for r in gly if "Beta strand" in (r["exp_ss"] or "") and r["_phi"] > 0]
    out["check4_positive_phi_gly_in_experimental_strand"] = {
        "measure": ("glycine-reference rows whose UniProt feature list contains an "
                    "EXPERIMENTAL 'Beta strand' annotation AND whose predicted phi > 0"),
        "rows": len(strand_pos),
        "genes": dict(Counter(r["gene"] for r in strand_pos)),
        "distinct_positions": len({(r["gene"], r["position"]) for r in strand_pos}),
        "mean_plddt": (sum(r["_plddt"] for r in strand_pos if r["_plddt"] is not None)
                       / max(1, sum(1 for r in strand_pos if r["_plddt"] is not None))),
        "note": ("a UniProt secondary-structure feature is a RANGE; a position inside the "
                 "range is not necessarily in the hydrogen-bonded core of the strand. "
                 "Glycine is also the classic beta-bulge residue, where positive phi is "
                 "real. This count is a flag, not a contradiction."),
    }

    # ---- check 5: the density-threshold sweep ----------------------------
    fav_cuts = [0.002, 0.01, 0.02, 0.05, 0.1]
    allow_cuts = [0.0002, 0.0005, 0.001, 0.002, 0.005]
    sweep = []
    for fc in fav_cuts:
        for ac in allow_cuts:
            if ac > fc:
                continue
            fired = []
            for r in gly:
                d = float(r["alt_density"])
                if d < ac:
                    fired.append(r)
            nb = sum(1 for r in fired if r["_rsa"] is not None and r["_rsa"] < 0.25)
            nr = sum(1 for r in fired if r["_rsa"] is not None)
            fired_nf = [r for r in gly if float(r["alt_density"]) < fc]
            nb2 = sum(1 for r in fired_nf if r["_rsa"] is not None and r["_rsa"] < 0.25)
            nr2 = sum(1 for r in fired_nf if r["_rsa"] is not None)
            sweep.append({
                "favoured_cut": fc, "allowed_cut": ac,
                "alt_outlier_rows": len(fired),
                "alt_outlier_frac_buried": round(nb / nr, 4) if nr else None,
                "alt_not_favoured_rows": len(fired_nf),
                "alt_not_favoured_frac_buried": round(nb2 / nr2, 4) if nr2 else None,
            })
    out["check5_density_threshold_sweep"] = {
        "measure": "glycine-loss rows, n=%d, classified by the replacement residue's contour density" % len(gly),
        "molprobity_defaults": {"favoured": 0.02, "allowed_general": 0.0005,
                                "allowed_cispro": 0.0020, "allowed_other": 0.0010},
        "sweep": sweep,
    }

    # ---- check 6: discrimination at the left-handed alpha bin ------------
    tables = {}
    for label, (phi, psi) in {
            "left_handed_alpha_+61_+41": (61.0, 41.0),
            "gamma_turn_+75_-61": (75.0, -61.0),
            "right_handed_alpha_-61_-41": (-61.0, -41.0),
            "beta_strand_-121_+131": (-121.0, 131.0),
            "gly_bridge_+81_-171": (81.0, -171.0)}.items():
        row = {"phi": phi, "psi": psi}
        cg, dg = RC.call(contours, "glycine", phi, psi)
        row["G_reference"] = {"call": cg, "density": dg, "category": "glycine"}
        for aa in INTRODUCED:
            cat = RC.rama_category(aa, "", cis_peptide=False)
            c, d = RC.call(contours, cat, phi, psi)
            row[aa] = {"call": c, "density": round(d, 6), "category": cat}
        tables[label] = row
    out["check6_discrimination_at_named_bins"] = {
        "measure": "Top8000 contour density at one 2-degree bin, by the plot the residue belongs on",
        "note": "next residue assumed NOT proline; a pre-proline context changes the plot used",
        "bins": tables,
    }

    # ---- extra: how much of the glycine class the baseline already sees --
    out["check7_confound_direction"] = {}
    for label, sel in (
            ("all_gly_loss", gly),
            ("phi>0", [r for r in gly if r["_phi"] > 0]),
            ("phi>0_plddt>=70", [r for r in gly if r["_phi"] > 0 and r["_plddt"] is not None and r["_plddt"] >= 70]),
            ("alt_outlier", [r for r in gly if r["alt_call"] == "O"]),
            ("alt_outlier_plddt>=70", [r for r in gly if r["alt_call"] == "O" and r["_plddt"] is not None and r["_plddt"] >= 70]),
            ("refF_altO_plddt>=70", [r for r in gly if r["ref_call"] == "F" and r["alt_call"] == "O" and r["_plddt"] is not None and r["_plddt"] >= 70]),
            ("all_missense_with_geometry", geo)):
        nr = sum(1 for r in sel if r["_rsa"] is not None)
        nb = sum(1 for r in sel if r["_rsa"] is not None and r["_rsa"] < 0.25)
        out["check7_confound_direction"][label] = {
            "rows": len(sel), "rows_with_rsa": nr, "buried_rows": nb,
            "frac_buried": round(nb / nr, 4) if nr else None,
            "mean_plddt": round(sum(r["_plddt"] for r in sel if r["_plddt"] is not None)
                                / max(1, sum(1 for r in sel if r["_plddt"] is not None)), 2),
            "mean_protein_length": round(sum(float(r["protein_length"]) for r in sel) / len(sel), 1) if sel else None,
            "genes": len({r["gene"] for r in sel}),
        }

    with open(os.path.join(HERE, "Q1-diagnostics.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: python -P Q1-diagnostics.py <repo root> <rama data dir>")
    main(sys.argv[1], sys.argv[2])
