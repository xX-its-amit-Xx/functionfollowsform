#!/usr/bin/env python
"""Q1-build_rama.py -- build Q1-rama_table.csv, Q1-rama_rows.csv and the
numbers that go into Q1-rama_rule.md.

Run:  python -P Q1-build_rama.py <repo root> <dir holding rama8000-*.data>

Reads (all FULL, by computation):
  features/residue_annotation.csv   phi_deg, psi_deg, plddt, rsa, flags
  features/residue_features.csv     the 19,578 missense rows
  features/reference_sequences.json the sequence screen positions count along,
                                    used ONLY to find residue i+1 (pre-proline)
  <rama dir>/rama8000-*.data        Richardson lab Top8000 contours

Writes into aiscientist/track1-firstprinciples/:
  Q1-rama_table.csv   one row per (ref_aa, next_is_pro, phi_bin, psi_bin) that
                      occurs at a measured position, with the favoured/allowed/
                      outlier call for the reference residue AND for each of the
                      16 amino acids our cytosine base editors actually install.
  Q1-rama_rows.csv    one row per missense row, with both calls and the context
                      needed to audit them.
  Q1-rama_sweeps.json the constant sweeps and per-gene counts.

EVERY structural number here is COMPUTED from AlphaFold PREDICTED models.
Nothing in this file is an observed structure.
"""
import csv
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util

_spec = importlib.util.spec_from_file_location(
    "q1contours", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               "Q1-rama_contours.py"))
RC = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(RC)

# the 16 amino acids that appear as alt_aa in the curated missense rows.
# measure: distinct alt_aa over 19,578 rows of features/residue_features.csv
# with is_stop_gain == False.  A, G, P and V are absent (D-306).
INTRODUCED = ["C", "D", "E", "F", "H", "I", "K", "L", "M", "N",
              "Q", "R", "S", "T", "W", "Y"]

# D-300: four genes whose screen numbering is NOT UniProt canonical.
NON_CANONICAL = {
    "BRCA1": "P38398-7",
    "HNRNPU": "Q00839-2",
    "NF1": "P21359-2",
    "PELP1": "ENSP00000301396",
}

PHI_CUTS = [0.0, 20.0, 30.0, 45.0]
PLDDT_FLOORS = [0.0, 50.0, 70.0, 90.0]
BURIED_RSA = 0.25          # the project's existing definition of buried


def fnum(s):
    if s is None or s == "" or s == "NA" or s == "?":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def main(root, rama_dir):
    out_dir = os.path.join(root, "aiscientist", "track1-firstprinciples")
    contours, creport = RC.load_contours(rama_dir)

    # ---------- sequences, for residue i+1 only ----------------------------
    seqs = {}
    with open(os.path.join(root, "features", "reference_sequences.json"),
              encoding="utf-8") as fh:
        rs = json.load(fh)
    for gene, rec in rs["genes"].items():
        seqs[gene] = rec["sequence"]

    # ---------- mechanical assertion on the four non-canonical genes -------
    custody = {"non_canonical_check": {}, "contours": creport}
    for gene, acc in NON_CANONICAL.items():
        rec = rs["genes"].get(gene)
        if rec is None:
            custody["non_canonical_check"][gene] = "GENE ABSENT from reference_sequences.json"
            continue
        custody["non_canonical_check"][gene] = {
            "expected_sequence_id": acc,
            "sequence_id_in_file": rec.get("sequence_id"),
            "is_canonical_flag": rec.get("is_canonical"),
            "match": rec.get("sequence_id") == acc,
            "frac_exact": rec.get("frac_exact"),
        }

    # ---------- per-position annotation -----------------------------------
    ann = {}
    with open(os.path.join(root, "features", "residue_annotation.csv"),
              newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            ann[(r["gene"], int(r["position"]))] = r

    # ---------- missense rows ---------------------------------------------
    rows = []
    with open(os.path.join(root, "features", "residue_features.csv"),
              newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["is_stop_gain"] == "True":
                continue
            if r["alt_aa"] in ("*", "X", ""):
                continue
            rows.append(r)
    assert len(rows) == 19578, "missense row count changed: %d" % len(rows)

    # ---------- the (ref_aa, next_is_pro, phi_bin, psi_bin) key set --------
    # built over MEASURED POSITIONS, not the whole 180x180 grid: 648,000 grid
    # rows would be a table about the contours, not about our screen.
    keyset = {}
    per_row = []
    missing_phi = 0
    seq_mismatch = 0

    for r in rows:
        gene, pos = r["gene"], int(r["position"])
        a = ann.get((gene, pos))
        phi = psi = plddt = rsa = None
        next_aa = ""
        exp_ss = ""
        if a is not None:
            phi, psi = fnum(a["phi_deg"]), fnum(a["psi_deg"])
            plddt, rsa = fnum(a["plddt"]), fnum(a["rsa"])
            ft = a.get("uniprot_feature_types") or ""
            for tag, name in (("Helix", "Helix"), ("Beta strand", "Beta strand"),
                              ("Turn", "Turn")):
                if tag in ft:
                    exp_ss = name
                    break
        seq = seqs.get(gene, "")
        if seq and pos <= len(seq):
            if seq[pos - 1] != r["ref_aa"]:
                seq_mismatch += 1
            next_aa = seq[pos] if pos < len(seq) else ""
        next_is_pro = (next_aa == "P")

        if phi is None or psi is None:
            missing_phi += 1
            per_row.append(dict(r, phi="", psi="", plddt="", rsa="",
                                next_aa=next_aa, next_is_pro=next_is_pro,
                                ref_cat="", ref_call="", ref_density="",
                                alt_cat="", alt_call="", alt_density="",
                                exp_ss=exp_ss, verdict="NO_GEOMETRY"))
            continue

        ref_cat = RC.rama_category(r["ref_aa"], next_aa, cis_peptide=False)
        alt_cat = RC.rama_category(r["alt_aa"], next_aa, cis_peptide=False)
        ref_call, ref_d = RC.call(contours, ref_cat, phi, psi)
        alt_call, alt_d = RC.call(contours, alt_cat, phi, psi)

        pb, sb = RC.bin_centre(phi), RC.bin_centre(psi)
        key = (r["ref_aa"], next_is_pro, pb, sb)
        if key not in keyset:
            ent = {"ref_aa": r["ref_aa"], "next_is_pro": next_is_pro,
                   "phi_bin": pb, "psi_bin": sb,
                   "ref_category": ref_cat,
                   "ref_call": ref_call, "ref_density": ref_d,
                   "n_missense_rows": 0}
            for aa in INTRODUCED:
                cat = RC.rama_category(aa, next_aa, cis_peptide=False)
                c, d = RC.call(contours, cat, phi, psi)
                ent["call_" + aa] = c
                ent["density_" + aa] = d
                ent["category_" + aa] = cat
            keyset[key] = ent
        keyset[key]["n_missense_rows"] += 1

        per_row.append(dict(r, phi=phi, psi=psi, plddt=plddt, rsa=rsa,
                            next_aa=next_aa, next_is_pro=next_is_pro,
                            ref_cat=ref_cat, ref_call=ref_call, ref_density=ref_d,
                            alt_cat=alt_cat, alt_call=alt_call, alt_density=alt_d,
                            exp_ss=exp_ss,
                            verdict="%s->%s" % (ref_call, alt_call)))

    custody["missense_rows"] = len(rows)
    custody["rows_without_phi_psi"] = missing_phi
    custody["rows_with_phi_psi"] = len(rows) - missing_phi
    custody["ref_aa_vs_reference_sequence_mismatches"] = seq_mismatch
    custody["distinct_keys"] = len(keyset)

    # ---------- write Q1-rama_table.csv -----------------------------------
    cols = (["ref_aa", "next_is_pro", "phi_bin", "psi_bin", "ref_category",
             "ref_call", "ref_density", "n_missense_rows"]
            + ["call_" + a for a in INTRODUCED]
            + ["density_" + a for a in INTRODUCED]
            + ["category_" + a for a in INTRODUCED])
    with open(os.path.join(out_dir, "Q1-rama_table.csv"), "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for k in sorted(keyset):
            e = dict(keyset[k])
            for c in cols:
                if c.startswith("density_") or c == "ref_density":
                    e[c] = "%.6g" % e[c]
            w.writerow({c: e[c] for c in cols})

    # ---------- write Q1-rama_rows.csv ------------------------------------
    rcols = ["gene", "position", "ref_aa", "alt_aa", "cell_line", "editor",
             "n_guides", "lfc_mean", "phi", "psi", "plddt", "rsa",
             "next_aa", "next_is_pro", "ref_cat", "ref_call", "ref_density",
             "alt_cat", "alt_call", "alt_density", "verdict", "exp_ss",
             "approx_secondary_structure", "annotation_usable",
             "protein_length", "uniprot_accession"]
    with open(os.path.join(out_dir, "Q1-rama_rows.csv"), "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=rcols, extrasaction="ignore")
        w.writeheader()
        for e in per_row:
            if e.get("ref_density") not in ("", None):
                e = dict(e)
                e["ref_density"] = "%.6g" % e["ref_density"]
                e["alt_density"] = "%.6g" % e["alt_density"]
            w.writerow(e)

    # ---------- the sweeps -------------------------------------------------
    gly = [e for e in per_row if e["ref_aa"] == "G"]
    gly_geo = [e for e in gly if e["verdict"] != "NO_GEOMETRY"]

    sweeps = {"phi_cut_x_plddt_floor": [], "contour_rule": [],
              "per_gene": {}, "type_counts": {}}

    for phi_cut in PHI_CUTS:
        for floor in PLDDT_FLOORS:
            sel = [e for e in gly_geo
                   if e["phi"] > phi_cut
                   and (e["plddt"] is not None and e["plddt"] >= floor)]
            nb = sum(1 for e in sel if e["rsa"] is not None and e["rsa"] < BURIED_RSA)
            nrsa = sum(1 for e in sel if e["rsa"] is not None)
            genes = Counter(e["gene"] for e in sel)
            sweeps["phi_cut_x_plddt_floor"].append({
                "phi_cut_deg": phi_cut, "plddt_floor": floor,
                "fired_rows": len(sel),
                "distinct_changes": len({(e["gene"], e["position"], e["alt_aa"]) for e in sel}),
                "genes": len(genes),
                "rows_with_rsa": nrsa,
                "buried_rows": nb,
                "frac_buried": (nb / nrsa) if nrsa else None,
                "top_gene": genes.most_common(1)[0] if genes else None,
                "frac_in_top_gene": (genes.most_common(1)[0][1] / len(sel)) if sel else None,
                "mean_plddt": (sum(e["plddt"] for e in sel) / len(sel)) if sel else None,
                "alt_not_favoured": sum(1 for e in sel if e["alt_call"] != "F"),
                "alt_outlier": sum(1 for e in sel if e["alt_call"] == "O"),
            })

    # the contour rule, which replaces the phi cut-off entirely
    for floor in PLDDT_FLOORS:
        for mode in ("alt_outlier", "alt_not_favoured", "ref_F_alt_O", "ref_F_alt_not_F"):
            sel = []
            for e in gly_geo:
                if e["plddt"] is None or e["plddt"] < floor:
                    continue
                if mode == "alt_outlier" and e["alt_call"] == "O":
                    sel.append(e)
                elif mode == "alt_not_favoured" and e["alt_call"] != "F":
                    sel.append(e)
                elif mode == "ref_F_alt_O" and e["ref_call"] == "F" and e["alt_call"] == "O":
                    sel.append(e)
                elif mode == "ref_F_alt_not_F" and e["ref_call"] == "F" and e["alt_call"] != "F":
                    sel.append(e)
            nb = sum(1 for e in sel if e["rsa"] is not None and e["rsa"] < BURIED_RSA)
            nrsa = sum(1 for e in sel if e["rsa"] is not None)
            genes = Counter(e["gene"] for e in sel)
            sweeps["contour_rule"].append({
                "rule": mode, "plddt_floor": floor, "fired_rows": len(sel),
                "distinct_changes": len({(e["gene"], e["position"], e["alt_aa"]) for e in sel}),
                "genes": len(genes),
                "rows_with_rsa": nrsa, "buried_rows": nb,
                "frac_buried": (nb / nrsa) if nrsa else None,
                "frac_in_top_gene": (genes.most_common(1)[0][1] / len(sel)) if sel else None,
                "top_gene": genes.most_common(1)[0] if genes else None,
                "frac_phi_positive": (sum(1 for e in sel if e["phi"] > 0) / len(sel)) if sel else None,
                "mean_plddt": (sum(e["plddt"] for e in sel) / len(sel)) if sel else None,
            })

    # per-gene counts for the two headline settings
    for label, pred in (
            ("phi>0_plddt>=0", lambda e: e["phi"] > 0),
            ("phi>0_plddt>=70", lambda e: e["phi"] > 0 and e["plddt"] >= 70),
            ("alt_outlier_plddt>=70", lambda e: e["alt_call"] == "O" and e["plddt"] >= 70),
            ("alt_not_favoured_plddt>=70", lambda e: e["alt_call"] != "F" and e["plddt"] >= 70)):
        c = Counter(e["gene"] for e in gly_geo if e["plddt"] is not None and pred(e))
        sweeps["per_gene"][label] = c.most_common()

    # substitution-type breakdown of the contour call, all glycine-loss rows
    tc = defaultdict(Counter)
    for e in gly_geo:
        tc["G>" + e["alt_aa"]][e["alt_call"]] += 1
    sweeps["type_counts"] = {k: dict(v) for k, v in tc.items()}

    # the independent witness: UniProt EXPERIMENTAL secondary structure
    wit = defaultdict(Counter)
    for e in per_row:
        if e["verdict"] == "NO_GEOMETRY":
            continue
        if e["exp_ss"]:
            wit[e["exp_ss"]][e["ref_call"]] += 1
    sweeps["experimental_ss_vs_ref_call"] = {k: dict(v) for k, v in wit.items()}

    glywit = defaultdict(Counter)
    for e in gly_geo:
        if e["exp_ss"]:
            glywit[e["exp_ss"]]["phi>0" if e["phi"] > 0 else "phi<=0"] += 1
    sweeps["gly_experimental_ss_vs_phi_sign"] = {k: dict(v) for k, v in glywit.items()}

    # the whole-grid area comparison: how permissive is each category
    area = {}
    for cat in RC.CATEGORY_FILES:
        f = a = o = 0
        for i in range(RC.NBINS):
            for j in range(RC.NBINS):
                v, _ = RC.call(contours, cat, -180.0 + 2 * i + 1, -180.0 + 2 * j + 1)
                f += v == "F"; a += v == "A"; o += v == "O"
        area[cat] = {"favoured_bins": f, "allowed_bins": a, "outlier_bins": o,
                     "frac_favoured": f / 32400.0, "frac_allowed_or_better": (f + a) / 32400.0}
    sweeps["category_areas"] = area

    # overall verdict-transition census over all 17,490 geometry rows
    sweeps["verdict_census_all_missense"] = dict(
        Counter(e["verdict"] for e in per_row))
    sweeps["custody"] = custody

    with open(os.path.join(out_dir, "Q1-rama_sweeps.json"), "w",
              encoding="utf-8") as fh:
        json.dump(sweeps, fh, indent=1)

    print(json.dumps({k: sweeps[k] for k in
                      ("custody", "category_areas", "verdict_census_all_missense",
                       "type_counts", "experimental_ss_vs_ref_call",
                       "gly_experimental_ss_vs_phi_sign")}, indent=1))
    print("\nphi/pLDDT sweep:")
    for s in sweeps["phi_cut_x_plddt_floor"]:
        print(" phi>%4.0f pLDDT>=%3.0f  rows %5d  changes %4d  genes %3d  buried %6s  topgene %-10s %5s  altnotF %5d  altO %5d" % (
            s["phi_cut_deg"], s["plddt_floor"], s["fired_rows"], s["distinct_changes"],
            s["genes"],
            ("%.3f" % s["frac_buried"]) if s["frac_buried"] is not None else "n/a",
            s["top_gene"][0] if s["top_gene"] else "-",
            ("%.2f" % s["frac_in_top_gene"]) if s["frac_in_top_gene"] else "-",
            s["alt_not_favoured"], s["alt_outlier"]))
    print("\ncontour rule:")
    for s in sweeps["contour_rule"]:
        print(" %-18s pLDDT>=%3.0f rows %5d changes %4d genes %3d buried %6s phi>0 %5s topgene %-10s %5s" % (
            s["rule"], s["plddt_floor"], s["fired_rows"], s["distinct_changes"], s["genes"],
            ("%.3f" % s["frac_buried"]) if s["frac_buried"] is not None else "n/a",
            ("%.3f" % s["frac_phi_positive"]) if s["frac_phi_positive"] is not None else "n/a",
            s["top_gene"][0] if s["top_gene"] else "-",
            ("%.2f" % s["frac_in_top_gene"]) if s["frac_in_top_gene"] else "-"))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: python -P Q1-build_rama.py <repo root> <rama data dir>")
    main(sys.argv[1], sys.argv[2])
