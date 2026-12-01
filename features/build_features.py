#!/usr/bin/env python
"""Build `features/residue_features.csv`: one row per (gene, position, ref_aa, alt_aa),
joining the measured screen outcome to its structural, functional and chemical features.

This is the table the brief asks for, and it is the input to the baseline that has
to be beaten (D-014 point 2).

THREE THINGS IT REFUSES TO DO, each because doing them would quietly invent signal:

1. **It does not pool cell lines.** Essentiality depends on the cell line (D-016):
   a gene the cell has no other route around is lethal to lose, and which genes
   those are differs between a near-haploid leukaemia line and a melanoma line. So
   the log fold change is emitted PER CELL LINE, and a pooled column is provided
   only alongside, clearly named. A feature-to-outcome relationship must state
   which line it was fitted against.
2. **It does not mix editors.** be3 and be4 are different cytosine base editors
   with different editing windows and efficiencies, so a value from one is not
   interchangeable with the other. Editor is a column.
3. **It does not score stop-gains as chemistry.** A stop codon truncates the
   protein; "volume change" is meaningless for it. Its chemistry columns are null
   and `is_stop_gain` is true, so a baseline must handle it as its own category
   rather than silently treating a stop as a small substitution.

The fatal LABEL is not computed here. Thresholding is a modelling decision that
belongs to the evaluation (D-017), so this table carries continuous log fold
changes and the guide counts behind them, and `features/baseline.py` applies the
threshold and reports its sensitivity.

Usage:  python features/build_features.py
Reads:  C:\\Temp\\ffff\\curated\\guide_lfc.csv (read-only), features/residue_annotation.csv,
        features/reference_sequences.json, features/chemistry.py
Writes: features/residue_features.csv, features/residue_features_summary.json
"""
import csv
import json
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chemistry import substitution_chemistry, stop_gain_chemistry  # noqa: E402

SCREEN = r"C:\Temp\ffff\curated\guide_lfc.csv"
CHEM_KEYS = [
    "charge_ref", "charge_alt", "charge_delta", "charge_flip", "charge_lost",
    "charge_gained", "volume_ref_A3", "volume_alt_A3", "volume_delta_A3",
    "volume_increase_A3", "hydropathy_ref", "hydropathy_alt", "hydropathy_delta",
    "to_hydrophobic_from_polar_or_charged", "proline_introduced", "glycine_lost",
    "aromatic_lost", "is_stop_gain",
]
STRUCT_KEYS = ["canonical_position", "rsa", "plddt", "approx_secondary_structure",
               "annotation_usable", "uniprot_feature_types", "uniprot_feature_descriptions",
               "alphafold_entry", "alphafold_version"]


INTERFACE_KEYS = ["at_biological_interface", "at_self_interface", "at_ligand_site",
                  "at_metal_or_ion_site", "contacts_crystallisation_tool_only",
                  "n_partners_biological"]


def load_annotation():
    path = os.path.join(HERE, "residue_annotation.csv")
    ann = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            ann[(r["gene"], int(r["position"]))] = r
    return ann


def load_interfaces():
    """Interface residues from EXPERIMENTAL complexes (features/interfaces.py).
    This is the one feature class a monomer model cannot provide: an interface
    residue is exposed when the protein is alone and buried only once the partner
    binds, so burial computed on an AlphaFold model calls it tolerant (D-304)."""
    path = os.path.join(HERE, "interface_residues.csv")
    if not os.path.exists(path):
        print("NOTE: interface_residues.csv absent; run features/interfaces.py first. "
              "Interface columns will be empty.", file=sys.stderr)
        return {}
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            out[(r["gene"], int(r["position"]))] = r
    return out


def main():
    ann = load_annotation()
    ifc = load_interfaces()
    # PROTEIN LENGTH IS A CONFOUND AND IS CARRIED EXPLICITLY (D-310, ffff-cases's
    # D-210). It drives three things at once: AlphaFold confidence DOWN (long
    # proteins have disordered stretches), the number of targetable residues UP, and
    # therefore the number of replicated changes UP, which decides whether a gene's
    # label reliability can be established at all. It also drives ClinVar richness
    # up. So length produces apparent trade-offs between structure quality, label
    # reliability and disease annotation that are not trade-offs at all - one common
    # cause, several apparent inversions. Both this stream and the cases stream
    # published a spurious anti-correlation before controlling for it. Any per-gene
    # comparison in this project must report length alongside it; see
    # features/confound_check.py.
    refseqs = json.load(open(os.path.join(HERE, "reference_sequences.json")))["genes"]
    n_changes_per_gene = defaultdict(set)

    # 1. Collect per-change measurements, kept separate by cell line and editor.
    #    value lists hold one entry per GUIDE, so we can report how many guides
    #    stand behind each number - many changes rest on a single guide, which is
    #    the dominant source of noise in the labels (D-017).
    obs = defaultdict(list)           # (gene,pos,ref,alt,editor,cell_line) -> [LFC]
    controls = defaultdict(list)      # (editor,cell_line) -> [LFC] of non-targeting
    n_rows = 0
    with open(SCREEN, newline="") as f:
        for r in csv.DictReader(f):
            n_rows += 1
            try:
                lfc = float(r["LFC"])
            except (ValueError, KeyError):
                continue
            ed, cl = r["editor"], r["cell_line"]
            if r["category"] == "No Mutation":
                controls[(ed, cl)].append(lfc)
                continue
            if not r["first_edit_pos"]:
                continue
            try:
                pos = int(r["first_edit_pos"])
            except ValueError:
                continue
            ref, alt = r["first_edit_ref"], r["first_edit_alt"]
            if not ref or not alt:
                continue
            obs[(r["gene"], pos, ref, alt, ed, cl)].append(lfc)

    for (gene, pos, r_aa, a_aa, _ed, _cl) in obs:
        n_changes_per_gene[gene].add((pos, r_aa, a_aa))

    # 2. Emit one row per (change, editor, cell line)
    rows = []
    for (gene, pos, ref_aa, alt, ed, cl), vals in sorted(obs.items()):
        a = ann.get((gene, pos), {})
        chem = stop_gain_chemistry() if alt == "*" else substitution_chemistry(ref_aa, alt)
        row = {
            "gene": gene, "position": pos, "ref_aa": ref_aa, "alt_aa": alt,
            "editor": ed, "cell_line": cl,
            "lfc_mean": round(statistics.fmean(vals), 5),
            "lfc_min": round(min(vals), 5), "lfc_max": round(max(vals), 5),
            "n_guides": len(vals),
            "lfc_sd": round(statistics.stdev(vals), 5) if len(vals) > 1 else None,
            "uniprot_accession": a.get("uniprot_accession"),
            "screen_sequence_id": a.get("screen_sequence_id"),
            "ref_aa_matches_reference_sequence": (
                None if not a else a.get("ref_aa") == ref_aa),
        }
        # GUARD. A structural value is carried only if the residue it was computed
        # on is demonstrably the right residue: the amino acid in the model must
        # equal the amino acid the screen claims at that position. This is not
        # belt-and-braces. NF1's AlphaFold entry is AF-P21359-5-F1, a 593-residue
        # model of a DIFFERENT isoform (the 2839-residue canonical exceeds the
        # AlphaFold database's length limit), and 19 of its residues do not match.
        # Without this guard those 19 would carry a precise, plausible and wrong
        # solvent accessibility. Functional annotations are kept, since they are
        # keyed to the canonical sequence and do not depend on the model.
        struct_ok = a.get("annotation_usable") == "True"
        for k in STRUCT_KEYS:
            if k in ("rsa", "plddt", "approx_secondary_structure",
                     "alphafold_entry", "alphafold_version") and not struct_ok:
                row[k] = None
            else:
                row[k] = a.get(k)
        row["structure_withheld_identity_check_failed"] = bool(
            a.get("rsa") and not struct_ok)
        for k in CHEM_KEYS:
            row[k] = (chem or {}).get(k)
        row["chemistry_available"] = chem is not None and not chem.get("is_stop_gain")
        # Interface features come from experimental complexes and are keyed on the
        # same screen numbering, so they need no translation here.
        iv = ifc.get((gene, pos), {})
        for k in INTERFACE_KEYS:
            row[k] = iv.get(k)
        # the confound, carried on every row
        row["protein_length"] = (refseqs.get(gene) or {}).get("length")
        row["n_distinct_changes_in_gene"] = len(n_changes_per_gene[gene])
        rows.append(row)

    out = os.path.join(HERE, "residue_features.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # 3. Summary, with every count stated against its measure
    def frac(n, d):
        return round(n / d, 4) if d else None

    by_line = defaultdict(int)
    for r in rows:
        by_line[(r["editor"], r["cell_line"])] += 1
    distinct_changes = {(r["gene"], r["position"], r["ref_aa"], r["alt_aa"]) for r in rows}
    with_struct = [r for r in rows if r["rsa"] not in (None, "")]
    conf_struct = [r for r in with_struct if float(r["plddt"]) >= 70]
    mismatch = [r for r in rows if r["ref_aa_matches_reference_sequence"] is False]
    summary = {
        "screen_rows_read": n_rows,
        "screen_table": SCREEN,
        "rows_emitted": len(rows),
        "distinct_changes_gene_pos_ref_alt": len(distinct_changes),
        "rows_per_editor_cell_line": {f"{e}/{c}": n for (e, c), n in sorted(by_line.items())},
        "control_guides_per_editor_cell_line": {
            f"{e}/{c}": len(v) for (e, c), v in sorted(controls.items())},
        "rows_with_structural_annotation": len(with_struct),
        "frac_rows_with_structural_annotation": frac(len(with_struct), len(rows)),
        "rows_with_CONFIDENT_structure_plddt_ge_70": len(conf_struct),
        "frac_rows_with_confident_structure": frac(len(conf_struct), len(rows)),
        "rows_with_chemistry": sum(1 for r in rows if r["chemistry_available"]),
        "rows_stop_gain": sum(1 for r in rows if r["is_stop_gain"] is True),
        "rows_single_guide": sum(1 for r in rows if r["n_guides"] == 1),
        "frac_rows_single_guide": frac(sum(1 for r in rows if r["n_guides"] == 1), len(rows)),
        "reference_aa_mismatches": len(mismatch),
        "note_structure": "RSA and pLDDT come from an AlphaFold PREDICTED model; pLDDT below "
                          "70 means the local geometry is not reliable and the RSA derived "
                          "from it should not be used.",
        "note_pooling": "LFC is per (editor, cell_line). Do not pool: essentiality is "
                        "line-dependent (D-016).",
    }
    with open(os.path.join(HERE, "residue_features_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps(summary, indent=1))
    if mismatch:
        print(f"\nWARNING: {len(mismatch)} rows where the screen's reference amino acid "
              f"disagrees with the reference sequence. This should be zero after D-300.",
              file=sys.stderr)


if __name__ == "__main__":
    main()
