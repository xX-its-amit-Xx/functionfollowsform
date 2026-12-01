#!/usr/bin/env python
"""Does the screen table's protein numbering agree with UniProt canonical numbering?

THE TEST. Every edited row of the screen table claims "at protein position p of
gene G the reference amino acid is X". UniProt gives us the canonical sequence S
for G. If the numbering frames agree, then S[p-1] == X for every row. If they do
not, the whole table is keyed to a different isoform and every structural or
functional feature we attach by position lands on the wrong residue.

The check is run three ways, because a mismatch has three different causes and
they are fixed differently:
  1. EXACT: S[p-1] == ref, no shift. Frames agree.
  2. OFFSET: some constant k makes S[p-1+k] == ref for (nearly) all of a gene's
     positions. Cause: a different isoform or a different start codon. Fixable by
     adding k, once k is confirmed against the sequence.
  3. NEITHER: no single shift works. Cause: a different isoform with internal
     insertions/deletions, or a different protein altogether. Needs a real
     sequence alignment per gene, not a shift.

Usage:  python features/check_positions.py
Reads:  features/_screen_positions.json, features/uniprot_map.json
Writes: features/position_check.json, features/position_check.md
"""
import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
AA3 = set("ACDEFGHIKLMNPQRSTVWY")
SHIFTS = list(range(-40, 41))


def verdict_for_gene(seq, pairs):
    """pairs: list of (position, ref_aa). Returns dict of per-shift agreement."""
    usable = [(p, r) for p, r in pairs if r in AA3]
    skipped = len(pairs) - len(usable)
    best = {}
    for k in SHIFTS:
        ok = inrange = 0
        for p, r in usable:
            i = p - 1 + k
            if 0 <= i < len(seq):
                inrange += 1
                if seq[i] == r:
                    ok += 1
        best[k] = (ok, inrange)
    exact_ok, exact_n = best[0]
    # pick the shift with most matches; prefer 0 on a tie
    bk = max(best, key=lambda k: (best[k][0], k == 0, -abs(k)))
    return {
        "n_pairs": len(pairs),
        "n_usable": len(usable),
        "n_skipped_nonstandard_ref": skipped,
        "exact_matches": exact_ok,
        "exact_in_range": exact_n,
        "exact_frac": round(exact_ok / len(usable), 4) if usable else None,
        "best_shift": bk,
        "best_shift_matches": best[bk][0],
        "best_shift_frac": round(best[bk][0] / len(usable), 4) if usable else None,
        "max_position": max((p for p, _ in usable), default=None),
        "uniprot_length": len(seq),
        "positions_beyond_length": sum(1 for p, _ in usable if p > len(seq)),
    }


def main():
    pos = json.load(open(os.path.join(HERE, "_screen_positions.json")))
    umap = json.load(open(os.path.join(HERE, "uniprot_map.json")))
    res = {"_meta": umap["_meta"], "genes": {}}
    for g in sorted(pos):
        ent = umap["genes"].get(g, {})
        seq = ent.get("sequence")
        if not seq:
            res["genes"][g] = {"error": ent.get("error", "no sequence")}
            continue
        v = verdict_for_gene(seq, [(p, r) for p, r in pos[g]])
        v["accession"] = ent["accession"]
        res["genes"][g] = v
    # roll-up
    gs = {g: v for g, v in res["genes"].items() if "exact_frac" in v}
    clean = [g for g, v in gs.items() if v["exact_frac"] == 1.0]
    near = [g for g, v in gs.items() if 0.98 <= v["exact_frac"] < 1.0]
    shifted = [g for g, v in gs.items()
               if v["exact_frac"] < 0.98 and v["best_shift"] != 0 and v["best_shift_frac"] >= 0.95]
    broken = [g for g in gs if g not in clean and g not in near and g not in shifted]
    tot_pairs = sum(v["n_usable"] for v in gs.values())
    tot_ok = sum(v["exact_matches"] for v in gs.values())
    res["_summary"] = {
        "n_genes": len(gs),
        "total_usable_pairs": tot_pairs,
        "total_exact_matches": tot_ok,
        "overall_exact_frac": round(tot_ok / tot_pairs, 4) if tot_pairs else None,
        "genes_exact_100pct": sorted(clean),
        "genes_exact_98_to_100pct": sorted(near),
        "genes_fixable_by_constant_shift": {g: gs[g]["best_shift"] for g in sorted(shifted)},
        "genes_needing_alignment": sorted(broken),
    }
    with open(os.path.join(HERE, "position_check.json"), "w") as f:
        json.dump(res, f, indent=1)

    s = res["_summary"]
    L = ["# UniProt position check for the 47 screen genes", "",
         f"Source: {res['_meta']['source']}; query `{res['_meta']['query']}`; "
         f"fetched {res['_meta']['fetched_utc']}; release `{res['_meta']['release'] or 'not reported'}`.",
         f"Screen table: `C:\\Temp\\ffff\\curated\\guide_lfc.csv` (read FULL, by script).", "",
         "## The question",
         "Every edited row claims a reference amino acid at a protein position. If the table's numbering is the",
         "UniProt canonical numbering, then `sequence[position-1] == reference_amino_acid` for every row. If not,",
         "every feature we attach by position lands on the wrong residue.", "",
         "## Result", "",
         f"- Genes checked: **{s['n_genes']} of 47**",
         f"- Distinct (position, reference amino acid) pairs: **{s['total_usable_pairs']}**",
         f"- Agreeing with UniProt canonical numbering with no shift: **{s['total_exact_matches']} "
         f"({s['overall_exact_frac']:.2%})**",
         f"- Genes at 100%: **{len(s['genes_exact_100pct'])}**",
         f"- Genes at 98-100% (a few stragglers): **{len(s['genes_exact_98_to_100pct'])}** "
         f"{s['genes_exact_98_to_100pct'] or ''}",
         f"- Genes fixable by one constant offset: **{len(s['genes_fixable_by_constant_shift'])}** "
         f"{s['genes_fixable_by_constant_shift'] or ''}",
         f"- Genes needing a real alignment: **{len(s['genes_needing_alignment'])}** "
         f"{s['genes_needing_alignment'] or ''}", "",
         "## Per gene", "",
         "| gene | UniProt | length | pairs | exact | exact % | best shift | at best shift | positions past end |",
         "|---|---|---|---|---|---|---|---|---|"]
    for g in sorted(gs):
        v = gs[g]
        L.append(f"| {g} | {v['accession']} | {v['uniprot_length']} | {v['n_usable']} | "
                 f"{v['exact_matches']} | {v['exact_frac']:.2%} | {v['best_shift']:+d} | "
                 f"{v['best_shift_frac']:.2%} | {v['positions_beyond_length']} |")
    bad = {g: v for g, v in res["genes"].items() if "error" in v}
    if bad:
        L += ["", "## Unmapped", ""] + [f"- {g}: {v['error']}" for g, v in bad.items()]
    with open(os.path.join(HERE, "position_check.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(json.dumps(s, indent=1))


if __name__ == "__main__":
    main()
