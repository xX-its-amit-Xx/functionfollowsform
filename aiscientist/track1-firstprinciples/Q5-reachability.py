"""Q5 unit 1 - the reachability arithmetic over all 380 ordered amino-acid substitutions.

WHAT THIS IS. One row per ordered amino-acid substitution ref->alt (20*19 = 380, stops
excluded). For each, computed from the standard genetic code (NCBI translation table 1,
entered here as the 64-codon string in the same order as itertools.product("TCAG", 3), the
layout used by the standard codon table):

  min_nt_changes        minimum Hamming distance between any codon of ref and any codon of alt
  reachable_cbe         some single C->T (sense) or G->A (antisense read) change makes ref->alt
  reachable_abe         some single A->G or T->C change makes it
  reachable_be_either   CBE or ABE
  reachable_single_nt   some single-nucleotide change of any kind makes it
  needs_codon_saturation  not reachable by any single-nucleotide change

CBE = cytosine base editor (our screens are be3 and be4, both CBE). It deaminates cytosine
so that the daughter strand reads thymine: C->T on the strand the editor binds, which is
G->A when that position is read on the sense strand. It cannot CREATE a cytosine, which is
why proline (every proline codon is CCN, i.e. begins with cytosine) is never introduced.

Then, separately and labelled as such, the OBSERVED counts from the panel table, so the
arithmetic and the data are in one place and visibly disagree where they disagree.

Run (from the repository root, data path passed as argument is not needed - the panel table
is a repository file, not downloaded data):
    python -P aiscientist/track1-firstprinciples/Q5-reachability.py

Writes: Q5-reachability_380.csv, Q5-reachability_summary.json  (same directory as this file)
"""
from __future__ import annotations

import csv
import json
import os
from collections import defaultdict
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PANEL = os.path.join(REPO, "features", "residue_features.csv")
GUIDES = r"C:\Temp\ffff\curated\guide_lfc.csv"  # bulk screen table, off-repository

BASES = "TCAG"
# Standard genetic code, codons in itertools.product("TCAG", repeat=3) order.
AA_STRING = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {"".join(c): AA_STRING[i] for i, c in enumerate(product(BASES, repeat=3))}

CBE_EDITS = {("C", "T"), ("G", "A")}
ABE_EDITS = {("A", "G"), ("T", "C")}
CHARGE = {"D": -1, "E": -1, "K": +1, "R": +1}

AAS = sorted(set(AA_STRING) - {"*"})
assert len(AAS) == 20, AAS
PAIRS = [(a, b) for a in AAS for b in AAS if a != b]
assert len(PAIRS) == 380

CODONS_OF = defaultdict(list)
for cod, aa in CODON.items():
    if aa != "*":
        CODONS_OF[aa].append(cod)


def min_nt_changes(a: str, b: str) -> int:
    """Minimum number of nucleotide substitutions over all (codon of a, codon of b) pairs.
    Measure: codon-pair Hamming distance, no reading-frame or indel moves considered."""
    best = 3
    for ca in CODONS_OF[a]:
        for cb in CODONS_OF[b]:
            d = sum(1 for x, y in zip(ca, cb) if x != y)
            if d < best:
                best = d
    return best


def min_edits_under_chemistry(a: str, b: str, allowed: set) -> int | None:
    """Minimum number of nucleotide substitutions taking some codon of a to some codon of b
    when EVERY changed position obeys the given chemistry (a set of (old, new) base pairs).
    Returns None if no codon pair can be connected under that chemistry at any edit count.

    Why this exists. A cytosine base editor deaminates every cytosine inside its ~5-base
    editing window, not one chosen cytosine ('bystander editing'). Two cytosines in the same
    codon are therefore edited together, and the resulting amino-acid substitution needs two
    nucleotide changes while still being pure C->T chemistry. The single-edit arithmetic
    (26 of 380) cannot see those, and the screen data contains three of them."""
    best = None
    for ca in CODONS_OF[a]:
        for cb in CODONS_OF[b]:
            diffs = [(x, y) for x, y in zip(ca, cb) if x != y]
            if diffs and all(d in allowed for d in diffs):
                if best is None or len(diffs) < best:
                    best = len(diffs)
    return best


def single_nt_sets() -> tuple[set, set, set]:
    """Which ordered pairs a single nucleotide change can make, by editor chemistry."""
    cbe, abe, any_nt = set(), set(), set()
    for cod, a in CODON.items():
        if a == "*":
            continue
        for i, old in enumerate(cod):
            for new in BASES:
                if new == old:
                    continue
                b = CODON[cod[:i] + new + cod[i + 1:]]
                if b == "*" or b == a:
                    continue
                any_nt.add((a, b))
                if (old, new) in CBE_EDITS:
                    cbe.add((a, b))
                if (old, new) in ABE_EDITS:
                    abe.add((a, b))
    return cbe, abe, any_nt


def observed_from_panel() -> tuple[dict, dict, int, int]:
    """Observed missense substitutions in the panel feature table.
    Measure: rows of features/residue_features.csv with is_stop_gain == False; one row is
    gene x position x ref -> alt x editor x cell line, so a change measured in three cell
    lines contributes three rows. Also returns distinct (gene, position, ref, alt) changes.
    No label or log fold change is read here - counts only."""
    rows = defaultdict(int)
    changes = defaultdict(set)
    n_missense = n_total = 0
    with open(PANEL, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            n_total += 1
            if r["is_stop_gain"] != "False":
                continue
            n_missense += 1
            key = (r["ref_aa"], r["alt_aa"])
            rows[key] += 1
            changes[key].add((r["gene"], r["position"], r["ref_aa"], r["alt_aa"]))
    return rows, {k: len(v) for k, v in changes.items()}, n_missense, n_total


def observed_from_guides() -> tuple[dict, int]:
    """Observed first-edit substitutions in the raw guide table, if present.
    Measure: rows of guide_lfc.csv with a non-empty first_edit_ref/alt that are not stop
    gains; multi-edit guides are counted by their FIRST edit only, so a substitution present
    only as a second edit on a guide is invisible to this count. This is the measure under
    which D-015 reported '32 distinct substitutions', and it is NOT the same measure as the
    panel count above."""
    if not os.path.exists(GUIDES):
        return {}, 0
    rows = defaultdict(int)
    n = 0
    with open(GUIDES, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            ref, alt = (r["first_edit_ref"] or "").strip(), (r["first_edit_alt"] or "").strip()
            if not ref or not alt or ref == alt:
                continue
            n += 1
            if ref in AAS and alt in AAS:
                rows[(ref, alt)] += 1
    return rows, n


def main() -> None:
    cbe, abe, any_nt = single_nt_sets()
    be_either = cbe | abe
    panel_rows, panel_changes, n_missense, n_total = observed_from_panel()
    guide_rows, n_edited_guide_rows = observed_from_guides()

    out = []
    for a, b in PAIRS:
        d = min_nt_changes(a, b)
        cbe_min = min_edits_under_chemistry(a, b, CBE_EDITS)
        abe_min = min_edits_under_chemistry(a, b, ABE_EDITS)
        rec = {
            "ref_aa": a,
            "alt_aa": b,
            "min_nt_changes": d,
            "cbe_min_edits_same_codon": cbe_min if cbe_min is not None else "",
            "reachable_cbe_bystander": cbe_min is not None,
            "abe_min_edits_same_codon": abe_min if abe_min is not None else "",
            "reachable_abe_bystander": abe_min is not None,
            "reachable_cbe": (a, b) in cbe,
            "reachable_abe": (a, b) in abe,
            "reachable_be_either": (a, b) in be_either,
            "reachable_single_nt": (a, b) in any_nt,
            "needs_codon_saturation": (a, b) not in any_nt,
            "charge_ref": CHARGE.get(a, 0),
            "charge_alt": CHARGE.get(b, 0),
            "is_charge_reversal": a in CHARGE and b in CHARGE
            and CHARGE[a] * CHARGE[b] < 0,
            "introduces_proline": b == "P",
            "panel_rows_observed": panel_rows.get((a, b), 0),
            "panel_distinct_changes_observed": panel_changes.get((a, b), 0),
            "guide_first_edit_rows_observed": guide_rows.get((a, b), 0),
        }
        out.append(rec)

    # consistency assertions: the arithmetic must agree with itself
    assert all(r["min_nt_changes"] == 1 for r in out if r["reachable_single_nt"])
    assert all(r["min_nt_changes"] >= 2 for r in out if r["needs_codon_saturation"])
    for r in out:
        if r["reachable_cbe"] or r["reachable_abe"]:
            assert r["reachable_single_nt"], r

    csv_path = os.path.join(HERE, "Q5-reachability_380.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    n_cbe = sum(r["reachable_cbe"] for r in out)
    n_abe_added = sum(r["reachable_be_either"] for r in out)
    n_snv = sum(r["reachable_single_nt"] for r in out)
    n_codon = sum(r["needs_codon_saturation"] for r in out)

    cbe_bystander = {(r["ref_aa"], r["alt_aa"]) for r in out if r["reachable_cbe_bystander"]}
    cbe_by_min = {
        (r["ref_aa"], r["alt_aa"]): r["cbe_min_edits_same_codon"]
        for r in out
        if r["reachable_cbe_bystander"]
    }
    obs_panel_pairs = {k for k, v in panel_rows.items() if v > 0}
    obs_guide_pairs = {k for k, v in guide_rows.items() if v > 0}
    summary = {
        "_measure": {
            "genetic_code": "NCBI translation table 1, entered in this script; stops excluded",
            "panel_table": os.path.relpath(PANEL, REPO).replace("\\", "/"),
            "panel_row_unit": "gene x position x ref->alt x editor x cell line",
            "guide_table": GUIDES,
            "guide_row_unit": "one sgRNA row, counted by its FIRST recorded edit only",
            "labels_read": "none - no log fold change or fatal call is read by this script",
        },
        "n_ordered_substitutions": len(PAIRS),
        "reachable_cbe_ours": n_cbe,
        "reachable_cbe_plus_abe": n_abe_added,
        "reachable_any_single_nt": n_snv,
        "needs_codon_saturation": n_codon,
        "reachable_cbe_bystander_same_codon": len(cbe_bystander),
        "reachable_cbe_bystander_beyond_single_edit": sorted(
            f"{a}->{b}" for a, b in cbe_bystander - cbe
        ),
        "observed_pairs_needing_cbe_bystander_to_explain": sorted(
            f"{a}->{b} ({cbe_by_min[(a, b)]} edits)"
            for a, b in (obs_panel_pairs | obs_guide_pairs) - cbe
            if (a, b) in cbe_bystander
        ),
        "observed_pairs_explained_by_no_cbe_chemistry_at_all": sorted(
            f"{a}->{b}" for a, b in (obs_panel_pairs | obs_guide_pairs) - cbe_bystander
        ),
        "cbe_bystander_substitutions_never_observed_in_panel": sorted(
            f"{a}->{b}" for a, b in cbe_bystander - obs_panel_pairs
        ),
        "unreachable_complement_by_measure": {
            "380_minus_single_edit_arithmetic_26": len(PAIRS) - n_cbe,
            "380_minus_cbe_chemistry_incl_bystander_32": len(PAIRS) - len(cbe_bystander),
            "380_minus_observed_in_panel_28": len(PAIRS) - len(obs_panel_pairs),
        },
        "bystander_pair_row_counts": {
            f"{a}->{b}": {
                "panel_rows": panel_rows.get((a, b), 0),
                "panel_distinct_changes": panel_changes.get((a, b), 0),
                "guide_first_edit_rows": guide_rows.get((a, b), 0),
            }
            for a, b in sorted(cbe_bystander - cbe)
        },
        "panel_missense_rows": n_missense,
        "panel_total_rows": n_total,
        "panel_distinct_substitutions_observed": len(obs_panel_pairs),
        "panel_substitutions_observed_not_cbe_reachable": sorted(
            f"{a}->{b}" for a, b in obs_panel_pairs - cbe
        ),
        "panel_cbe_reachable_substitutions_never_observed": sorted(
            f"{a}->{b}" for a, b in cbe - obs_panel_pairs
        ),
        "guide_edited_rows_with_aa_change": n_edited_guide_rows,
        "guide_distinct_substitutions_observed": len(obs_guide_pairs),
        "guide_substitutions_observed_not_cbe_reachable": sorted(
            f"{a}->{b}" for a, b in obs_guide_pairs - cbe
        ),
        "proline_introduced_panel_rows": sum(
            v for (a, b), v in panel_rows.items() if b == "P"
        ),
        "charge_reversals_possible": sum(r["is_charge_reversal"] for r in out),
        "charge_reversals_cbe_reachable": sorted(
            f"{r['ref_aa']}->{r['alt_aa']}"
            for r in out
            if r["is_charge_reversal"] and r["reachable_cbe"]
        ),
        "charge_reversals_abe_only": sorted(
            f"{r['ref_aa']}->{r['alt_aa']}"
            for r in out
            if r["is_charge_reversal"] and r["reachable_abe"] and not r["reachable_cbe"]
        ),
        "charge_reversals_needing_codon_saturation": sorted(
            f"{r['ref_aa']}->{r['alt_aa']}"
            for r in out
            if r["is_charge_reversal"] and r["needs_codon_saturation"]
        ),
        "ek_panel_rows": panel_rows.get(("E", "K"), 0),
        "ek_guide_rows": guide_rows.get(("E", "K"), 0),
    }
    json_path = os.path.join(HERE, "Q5-reachability_summary.json")
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=1, sort_keys=False)
    print(json.dumps(summary, indent=1))
    print("wrote", csv_path)
    print("wrote", json_path)


if __name__ == "__main__":
    main()
