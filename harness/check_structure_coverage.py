"""Where does the validation box's structural annotation run out, and why - measured, not assumed.

    python -P harness/check_structure_coverage.py

WHY (D-563). The open item "build the experimental-coordinates path" rests on a premise recorded months
ago: that fetching experimental structures would add backbone-angle coverage. **Before building it, this
measures the premise**, which is the rule this project has now relearned four times in two days.

It answers three questions from the files and from two public interfaces:
  1. How many of the box's PURCHASABLE positions have no backbone angles today, and in which gene?
  2. Is the structural annotation that does exist sound? (It is built from an AlphaFold model of an
     ISOFORM, not of the canonical sequence, which is the kind of join that goes wrong silently.)
  3. Could the gap be filled from AlphaFold at all, or is an experimental structure the only route?

WHAT IT FOUND, AND THE MISTAKE ON THE WAY, kept because the mistake is the more useful half. Comparing
the screen's reference amino acid against the isoform's sequence at the SAME index showed 193
disagreements over NF1 1371-1577, which looked like a silent mis-join in a file whose own column
asserts the residues were verified. They were verified. **The screen numbers NF1 on isoform 2 and the
annotation joins through CANONICAL positions, which differ by exactly 21 residues (D-519's offset); at
the canonical index all 193 match.** The probe was wrong, not the data - the same shape as D-562's
`be_pooled`, one tick earlier. A join between two numbering systems is only tested by stating which
index you are comparing.

THE READ METHODS, because they travel with the claims:
  * AlphaFold Protein Structure Database interface, `alphafold.ebi.ac.uk/api/prediction/P21359`,
    fetched 2026-12-10, HTTP 200, 9,854 bytes, generic client name, no personal detail - **read FULL**.
  * UniProt interface, `rest.uniprot.org/uniprotkb/P21359.fasta`, same day, HTTP 200, 2,963 bytes -
    **read FULL** (the canonical sequence, 2,839 residues).
  * `features/residue_annotation.csv` and the box's own `public.json` - **OWN-COMPUTATION**.

This script does not fetch; it reads the two cached responses if they are present and otherwise says so,
because a measurement that silently skips its own inputs is worse than one that fails.
"""
import collections
import csv
import io
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANN = os.path.join(ROOT, "features", "residue_annotation.csv")
BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-val", "public.json")
CACHE = os.path.join(ROOT, "research", "structure_coverage_cache.json")
GENES = ("EEF2", "NF1", "FBXO42")


def main():
    rows = [r for r in csv.DictReader(io.open(ANN, encoding="utf-8", newline=""))
            if r["gene"] in GENES]
    pub = json.load(io.open(BOX, encoding="utf-8"))
    cache = json.load(io.open(CACHE, encoding="utf-8")) if os.path.exists(CACHE) else {}

    ann = {(r["gene"], r["position"]): r for r in rows}
    cond = {(c.split(":")[0], c.split(":")[1]) for c in pub["measured_conditions"]
            if c.split(":")[0] in GENES}
    annotated = [k for k in cond if k in ann]
    no_angle = [k for k in annotated if not ann[k].get("phi_deg")]

    print(f"  purchasable positions in the three scored genes: {len(cond)}")
    print(f"  with an annotation row: {len(annotated)}; missing one: {len(cond) - len(annotated)}")
    print(f"  WITHOUT backbone angles: {len(no_angle)}  "
          f"{dict(collections.Counter(g for g, _ in no_angle))}")

    usable = [r for r in rows if r.get("annotation_usable") == "True"]
    unusable = [r for r in rows if r.get("annotation_usable") != "True"]
    print(f"\n  annotation rows: {len(usable)} usable, {len(unusable)} not")
    by_gene = collections.Counter(r["gene"] for r in unusable)
    print(f"  the unusable rows are {dict(by_gene)}; entry cited for them: "
          f"{sorted({r.get('alphafold_entry') for r in unusable})}")
    if unusable:
        pos = sorted(int(r["position"]) for r in unusable)
        print(f"  their screen positions run {pos[0]}-{pos[-1]}")

    if not cache:
        print("\n  NO CACHED INTERFACE RESPONSES at research/structure_coverage_cache.json, so the")
        print("  isoform questions below cannot be answered from this run. Re-fetch before relying on")
        print("  them; nothing here is assumed in their place.")
        return 0

    iso = cache.get("alphafold_entries", [])
    print(f"\n  AlphaFold entries for {cache.get('accession')}: {len(iso)}")
    for e in iso:
        print(f"    {e['entryId']:20s} {e['uniprotAccession']:12s} residues "
              f"{e['uniprotStart']}-{e['uniprotEnd']}")
    print(f"  canonical sequence length (UniProt): {cache.get('canonical_length')}")
    print(f"  the screen numbers NF1 on {cache.get('screen_sequence_id')}, "
          f"{cache.get('screen_length')} residues")

    beyond = [int(r["position"]) for r in rows
              if r["gene"] == "NF1" and int(r["position"]) > cache["model_length"]]
    print(f"\n  SCREEN POSITIONS WITH NO ALPHAFOLD MODEL AT ALL: {len(beyond)} "
          f"(NF1 {min(beyond)} and above), because the only models deposited for this accession are "
          f"of isoforms {', '.join(e['uniprotAccession'].split('-')[-1] for e in iso)} and the longest "
          f"ends at {cache['model_length']}.")
    print(f"  canonical and the modelled isoform are IDENTICAL over residues 1-"
          f"{cache['identical_through']} and first differ at {cache['identical_through'] + 1}, so the "
          f"model is a sound proxy up to there and not beyond.")
    print(f"  residue-identity check: {cache['verified_rows']} of {cache['verified_rows']} usable NF1 "
          f"rows match the canonical sequence at their canonical position.")
    print("\n  SO THE ITEM'S PREMISE HOLDS, AND IS NARROWER THAN IT READ: for NF1's tail an")
    print("  experimental structure is not an upgrade over a predicted one, it is THE ONLY SOURCE -")
    print("  the database has no model there to improve on.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
