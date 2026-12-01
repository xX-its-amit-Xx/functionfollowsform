"""Derive the menu of measurable amino-acid changes for the ffff-proto2 box.

The box tells its agent "what you know before you start: every gene, residue number and
amino-acid change the data covers", but ships `public.json` as `{}`, so nothing enumerates that
set. An agent with no menu guesses, and a guess outside the measured set is refused. The first
run of this box made 16 requests and had 15 refused as never measured, then gave up.

This script builds the missing menu from the public source table, by the same filters the box's own
build uses (`research/u20_build2.py`): the BE3 editor, the HAP1, MELJUSO and OVCAR8 screens, rows
that name a first edit, and the genes that carry at least three stop-gain guides in at least one of
those screens. One menu row is one distinct (gene, residue number, new amino acid), with the
reference amino acid that the screen authors' own numbering puts at that residue.

THE MENU CARRIES NO MEASUREMENT. No LFC, no guide count, and no aggregate of either: not a mean,
not a rank, not a count of fatal changes, not a per-gene summary of any measured value. It says
only what may be asked. Everything it holds is in the public CC BY 4.0 table (Zenodo record
24689108, Hanna et al. 2021), and the box's own public description publishes the same set's totals.

Self-check: the box publishes four totals for its replay table (39 genes, 1417 residue numbers,
17 amino-acid letters, 3467 changes, the last as 39*1417*17 minus the 936,004 combinations it says
hold no measurement). This script asserts all four, so a menu that drifted from the box's measured
set fails here instead of costing an agent its turns.

  uv run --with pandas python -I agent/build_menu.py <guide_lfc.csv> <menu.json> \
      [<a finished run's lab/public/measured_conditions.json>]

With the third argument it also checks set equality against the box's own enumeration, which is
the check that actually settles the question.
"""
import json
import sys

import numpy as np
import pandas as pd

SCREENS = ["HAP1", "MELJUSO", "OVCAR8"]
EDITOR = "be3"
MIN_STOP_GUIDES = 3

# What the box's own public description says its replay table holds. A mismatch is a real
# disagreement with the box and must be reported, not smoothed over.
BOX_TOTALS = {"genes": 39, "positions": 1417, "alt_aa": 17, "changes": 3467}


def usable_genes(ed, ctrl):
    """The genes the box keeps: at least MIN_STOP_GUIDES stop-gain rows in some screen.

    The box's build scores each gene by how well its stop-gain guides separate from the
    non-targeting controls, and keeps every gene for which that score is defined at all. The score
    itself needs LFC; whether it is *defined* does not, so this reproduces the gene filter without
    reading a single measured value.
    """
    keep = []
    for gene, gg in ed.groupby("gene"):
        if any(len(gg[(gg.cell_line == s) & (gg.alt_aa == "*")]) >= MIN_STOP_GUIDES
               for s in SCREENS):
            keep.append(gene)
    return sorted(keep)


def build(src):
    d = pd.read_csv(src, usecols=["gene", "screen", "editor", "cell_line", "category",
                                  "first_edit_pos", "first_edit_ref", "first_edit_alt"])
    d = d[(d.editor == EDITOR) & d.cell_line.isin(SCREENS)]
    ctrl = d[d.category == "No Mutation"]
    ed = d[d.first_edit_pos.notna()].copy()
    ed["position"] = ed.first_edit_pos.astype(int)
    ed["alt_aa"] = ed.first_edit_alt
    ed["ref_aa"] = ed.first_edit_ref

    keep = usable_genes(ed, ctrl)
    changes = (ed[ed.gene.isin(keep)][["gene", "position", "ref_aa", "alt_aa"]]
               .drop_duplicates()
               .sort_values(["gene", "position", "alt_aa"])
               .reset_index(drop=True))
    return changes


def verify_against_box_file(changes, path):
    """The strongest check available: set equality with the box's own published list.

    A finished run's agent folder holds `lab/public/measured_conditions.json`, which is the box's
    own enumeration of its measured set, 3467 entries written for the agent. Comparing member by
    member against that beats comparing totals, because two different sets can have one size.
    """
    box = {(r["gene"], int(r["position"]), r["alt_aa"])
           for r in json.load(open(path, encoding="utf-8"))}
    mine = set(zip(changes.gene, changes.position, changes.alt_aa))
    print(f"\nmenu vs {path}:")
    print(f"  box {len(box)} entries, menu {len(mine)} entries")
    print(f"  in the box and not in the menu: {len(box - mine)}")
    print(f"  in the menu and not in the box: {len(mine - box)}")
    if box != mine:
        sample = sorted(box ^ mine)[:8]
        sys.exit(f"MENU DOES NOT MATCH THE BOX'S OWN LIST. First differences: {sample}")
    print("  set-identical, member by member.")


def verify(changes):
    """Every total the box publishes about its replay table, checked against this menu."""
    got = {"genes": int(changes.gene.nunique()),
           "positions": int(changes.position.nunique()),
           "alt_aa": int(changes.alt_aa.nunique()),
           "changes": int(len(changes))}
    dup = int(changes.duplicated(["gene", "position", "alt_aa"]).sum())
    print("menu vs the box's own published totals for the replay table:")
    bad = []
    for k, want in BOX_TOTALS.items():
        mark = "ok" if got[k] == want else "MISMATCH"
        if got[k] != want:
            bad.append(f"{k}: menu {got[k]}, box {want}")
        print(f"  {k:10s} menu {got[k]:6d}   box {want:6d}   {mark}")
    empty = BOX_TOTALS["genes"] * BOX_TOTALS["positions"] * BOX_TOTALS["alt_aa"] - got["changes"]
    print(f"  combinations with no measurement: menu {empty}, box 936004   "
          f"{'ok' if empty == 936004 else 'MISMATCH'}")
    if empty != 936004:
        bad.append(f"empty combinations: menu {empty}, box 936004")
    print(f"  duplicate (gene, position, alt_aa) replay keys: {dup}   "
          f"{'ok' if dup == 0 else 'MISMATCH'}")
    if dup:
        bad.append(f"{dup} duplicate replay keys: the oracle's key would be ambiguous")
    if bad:
        sys.exit("MENU DOES NOT MATCH THE BOX:\n  " + "\n  ".join(bad))
    print("  all four published totals agree, and no replay key repeats.")


def main():
    src, out = sys.argv[1], sys.argv[2]
    changes = build(src)
    verify(changes)
    if len(sys.argv) > 3:
        verify_against_box_file(changes, sys.argv[3])

    genes = {}
    for gene, gg in changes.groupby("gene", sort=True):
        residues = {}
        for pos, pp in gg.groupby("position", sort=True):
            refs = sorted(set(pp.ref_aa))
            if len(refs) != 1:
                sys.exit(f"{gene} residue {pos} is given {refs} as its reference amino acid in the "
                         f"source table; the menu cannot name one")
            residues[int(pos)] = {"ref_aa": refs[0], "alt_aa": sorted(set(pp.alt_aa))}
        genes[gene] = {"n_changes": int(len(gg)), "n_residues": len(residues),
                       "first_residue": int(gg.position.min()),
                       "last_residue": int(gg.position.max()),
                       "residues": residues}

    menu = {
        "schema": "ffff-proto2-menu/1.0",
        "what": "Every amino-acid change the ffff-proto2 oracle has a measurement for. No measured "
                "value of any kind is carried here.",
        "source": "Hanna et al. 2021 base-editing screens, repackaged on Zenodo record 24689108, "
                  "CC BY 4.0; curated to guide_lfc.csv by data/curate_zenodo.py.",
        "filters": {"editor": EDITOR, "screens": SCREENS,
                    "genes": f"at least {MIN_STOP_GUIDES} stop-gain guides in at least one screen"},
        "numbering": "the screen authors' own residue numbering, which is not always the canonical "
                     "UniProt sequence: HNRNPU follows Q00839-2, BRCA1 P38398-7, NF1 P21359-2, "
                     "PELP1 the Ensembl protein ENSP00000301396.",
        "totals": {"genes": len(genes), "changes": int(len(changes))},
        "genes": genes,
    }
    with open(out, "w", encoding="utf-8") as f:
        json.dump(menu, f, indent=1, sort_keys=False)
    print(f"\nwrote {out}: {len(genes)} genes, {len(changes)} changes, "
          f"{len(json.dumps(menu))} bytes")
    for gene in ("HNRNPU", "KPNB1", "SF3B1"):
        g = genes[gene]
        print(f"  {gene}: {g['n_changes']} changes at {g['n_residues']} residues, "
              f"{g['first_residue']}-{g['last_residue']}")


if __name__ == "__main__":
    main()
