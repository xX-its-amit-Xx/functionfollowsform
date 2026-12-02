#!/usr/bin/env python
"""Mechanical check: does the AlphaFold PDB residue numbering agree with the
screen's canonical_position and reference amino acid, gene by gene?

Fails loudly rather than returning a shifted answer (the Q5 requirement,
applied here before any geometry is trusted).

Usage: python -P check_numbering.py <repo_root> <pdb_dir>
"""
import csv
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ks_hbond import read_pdb_backbone  # noqa: E402

repo, pdbdir = sys.argv[1], sys.argv[2]

ann = defaultdict(dict)
meta = {}
with open(os.path.join(repo, "features", "residue_annotation.csv"), newline="") as fh:
    for r in csv.DictReader(fh):
        g = r["gene"]
        ann[g][int(r["position"])] = r
        meta.setdefault(g, (r["uniprot_accession"], r["screen_sequence_id"],
                            r["screen_numbering_is_canonical"], r["alphafold_entry"]))

print("gene\tacc\tscreen_seq\tcanon?\taf_entry\tmodel_len\tann_rows\t"
      "n_checked\tn_resseq_eq_pos\tn_resseq_eq_canon\tn_aa_match\tmax_pos")
bad = []
for g in sorted(ann):
    p = os.path.join(pdbdir, g + ".pdb")
    if not os.path.exists(p):
        print("%s\t%s\t%s\t%s\t%s\tNO MODEL" % ((g,) + meta[g]))
        bad.append((g, "no model"))
        continue
    res = read_pdb_backbone(p)
    by_seq = {r["resseq"]: r for r in res}
    rows = ann[g]
    n = eqp = eqc = aam = 0
    for pos, r in rows.items():
        cp = r["canonical_position"]
        if cp in ("", None):
            continue
        cp = int(float(cp))
        n += 1
        if pos in by_seq:
            eqp += 1
        if cp in by_seq:
            eqc += 1
            if by_seq[cp]["aa"] == r["ref_aa"]:
                aam += 1
    print("%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d"
          % (g, meta[g][0], meta[g][1], meta[g][2], meta[g][3],
             len(res), len(rows), n, eqp, eqc, aam, max(rows)))
    if n and aam / n < 0.999:
        bad.append((g, "aa mismatch %d/%d" % (aam, n)))

print("\nGENES FAILING THE 99.9%% IDENTITY CHECK: %r" % (bad,))
