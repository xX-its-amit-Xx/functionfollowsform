#!/usr/bin/env python
"""Translate screen protein positions into UniProt CANONICAL positions, per gene.

WHY this is needed. Two kinds of coordinate live in this project:
  - the SCREEN's positions, which count along whatever sequence the screen's
    authors used (verified gene by gene in D-300), and
  - CANONICAL positions, which is what every annotation source speaks: UniProt
    sequence features, AlphaFold models, ClinVar protein consequences.
For 43 of 47 genes these are the same sequence, so the translation is the identity.
For four they are not, and a feature read at the wrong coordinate lands on a
different residue while looking perfectly valid.

HOW the map is derived. Not by hand and not by a guessed offset: the screen's
sequence and the canonical sequence are aligned with difflib's sequence matcher,
which returns blocks of exact equality separated by insertions, deletions and
replacements. Inside an equal block the translation is one constant offset. Across
a block boundary the offset changes. Residues that fall inside an inserted or
replaced stretch have NO canonical counterpart and are mapped to None, which is
the honest answer: they exist on the screen's sequence and nowhere in the
canonical numbering, so no canonical annotation can speak about them.

What the alignment finds (all single internal indels, which is why no constant
offset could ever have worked):
  BRCA1  1884 aa: positions 1-1452 identical; 1453-1474 (22 aa) REPLACE canonical
         1453 (1 aa), so they have no canonical counterpart; 1475-1884 map to
         canonical -21.
  HNRNPU  806 aa: 1-211 identical; 212-806 map to canonical +19 (the canonical
         carries 19 extra residues at 212-230 that this isoform lacks).
  NF1    2818 aa: 1-1370 identical; 1371-2818 map to canonical +21 (the canonical
         carries the 21-residue exon-23a insertion at 1371-1391).
  PELP1  1180 aa: 1-50 have no canonical counterpart (extra N-terminal residues
         from an upstream start codon); 51-1180 map to canonical -50.

Usage:  python features/position_map.py
Reads:  features/reference_sequences.json  (+ UniProt canonical FASTA)
Writes: features/position_map.json
"""
import difflib
import json
import os
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
UA = "python-urllib/position-map"


def canonical_seq(acc):
    url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "text/x-fasta"})
    with urllib.request.urlopen(req, timeout=90) as r:
        t = r.read().decode("utf-8")
    return "".join(l.strip() for l in t.splitlines() if l.strip() and not l.startswith(">"))


def build_map(screen_seq, canon_seq):
    """Return (map list where index i holds the canonical position for screen
    position i+1, or None; blocks description)."""
    m = [None] * len(screen_seq)
    blocks = []
    sm = difflib.SequenceMatcher(None, screen_seq, canon_seq, autojunk=False)
    for op, i1, i2, j1, j2 in sm.get_opcodes():
        if op == "equal":
            for k in range(i2 - i1):
                m[i1 + k] = j1 + k + 1
            blocks.append({"op": "equal", "screen": [i1 + 1, i2], "canonical": [j1 + 1, j2],
                           "offset": j1 - i1})
        else:
            if i2 > i1:
                blocks.append({"op": op, "screen": [i1 + 1, i2],
                               "canonical": [j1 + 1, j2] if j2 > j1 else None,
                               "offset": None,
                               "note": "screen residues with no canonical counterpart"})
            else:
                blocks.append({"op": op, "screen": None, "canonical": [j1 + 1, j2],
                               "offset": None,
                               "note": "canonical residues absent from the screen's sequence"})
    return m, blocks


def main():
    ref = json.load(open(os.path.join(HERE, "reference_sequences.json")))
    out = {"_meta": {
        "purpose": "screen protein position -> UniProt canonical position, per gene",
        "method": "difflib.SequenceMatcher alignment of the screen's reference sequence "
                  "against the UniProt canonical sequence; equal blocks give a constant "
                  "offset, inserted/replaced stretches map to null",
        "null_means": "this screen position has NO counterpart in canonical numbering; "
                      "no canonical-numbered annotation (UniProt features, AlphaFold, "
                      "ClinVar protein consequence) can be read for it",
        "built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }, "genes": {}}
    for g in sorted(ref["genes"]):
        ent = ref["genes"][g]
        acc = ent["uniprot_accession"]
        if ent["is_canonical"]:
            out["genes"][g] = {
                "uniprot_accession": acc, "identity": True,
                "screen_length": ent["length"], "canonical_length": ent["length"],
                "n_unmapped": 0, "blocks": [{"op": "equal",
                                             "screen": [1, ent["length"]],
                                             "canonical": [1, ent["length"]], "offset": 0}],
                "map": None,  # identity: canonical position == screen position
            }
            print(f"{g}: identity")
            continue
        can = canonical_seq(acc)
        m, blocks = build_map(ent["sequence"], can)
        unmapped = [i + 1 for i, v in enumerate(m) if v is None]
        out["genes"][g] = {
            "uniprot_accession": acc, "identity": False,
            "screen_sequence_id": ent["sequence_id"],
            "screen_length": len(ent["sequence"]), "canonical_length": len(can),
            "n_unmapped": len(unmapped),
            "unmapped_screen_positions": unmapped,
            "blocks": blocks,
            "map": m,
        }
        print(f"{g}: {len(ent['sequence'])} -> canonical {len(can)}, "
              f"{len(unmapped)} screen positions have no canonical counterpart "
              f"({unmapped[0]}..{unmapped[-1]})" if unmapped else f"{g}: mapped, none unmapped")
        time.sleep(0.3)

    # how many of the screen's ACTUAL measured positions are affected
    pos = json.load(open(os.path.join(HERE, "_screen_positions.json")))
    lost = {}
    for g, v in out["genes"].items():
        if v["identity"]:
            continue
        un = set(v.get("unmapped_screen_positions") or [])
        hit = sorted(p for p, _ in pos[g] if p in un)
        if hit:
            lost[g] = hit
    out["_summary"] = {
        "genes_with_identity_map": sum(1 for v in out["genes"].values() if v["identity"]),
        "genes_needing_translation": [g for g, v in out["genes"].items() if not v["identity"]],
        "measured_changes_with_no_canonical_position": lost,
        "n_measured_changes_lost": sum(len(v) for v in lost.values()),
    }
    with open(os.path.join(HERE, "position_map.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out["_summary"], indent=1))


if __name__ == "__main__":
    main()
