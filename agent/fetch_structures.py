"""Per-residue pLDDT and burial for every menu gene, from public UniProt and AlphaFold DB files.

Why: the rule search has only three proteins with structural features, so selecting a rule on two
and reading it on the third is all the cross-validation it gets. The box measures 36 more genes
for free, and with the same features for them the rule can be selected leave-one-GENE-out.

Burial is the number of C-alpha atoms within 10 Angstrom of the residue's C-alpha in the AlphaFold
model (a contact number), computed here with numpy, so no structure package is needed. It is
compared against the shipped RSA files on the three targets before it is trusted.

Numbering: a gene is kept only if the box's reference amino acids match the UniProt canonical
sequence at 95% or more of its menu residues; mismatched residues are dropped and counted.

  python -I agent/fetch_structures.py agent/out/menu.json <download-dir> <out.json>
"""
import json
import os
import subprocess
import sys
import time
import urllib.parse

import numpy as np


def curl(url, dest, tries=4):
    """Fetch once, politely: a pause between requests and a backoff on failure."""
    if os.path.isfile(dest) and os.path.getsize(dest) > 0:
        return True
    for i in range(tries):
        time.sleep(1.0 + 3 * i)
        r = subprocess.run(["curl", "-sfL", "--max-time", "180", "-o", dest, url])
        if r.returncode == 0 and os.path.isfile(dest) and os.path.getsize(dest) > 0:
            return True
        if os.path.exists(dest):
            os.remove(dest)
    return False


def box_to_canonical(gene, seq, res):
    """A map from the box's residue number to the canonical one, or None if none fits 95%.

    HNRNPU is the known isoform case (canonical 213-231 absent in the box's isoform 2). Otherwise a
    single constant offset is tried, which covers an N-terminally shorter isoform.
    """
    def score(f):
        ok = sum(1 for p, r in res.items()
                 if 1 <= f(int(p)) <= len(seq) and seq[f(int(p)) - 1] == r["ref_aa"])
        return ok / len(res)
    cands = [lambda p, o=o: p + o for o in range(-80, 81)]
    if gene == "HNRNPU":
        cands.insert(0, lambda p: p if p < 213 else p + 19)
    best = max(cands, key=score)
    return (best, score(best)) if score(best) >= 0.95 else (None, score(best))


def uniprot(gene, d):
    q = urllib.parse.quote(f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true")
    dest = os.path.join(d, f"{gene}.uniprot.json")
    if not curl(f"https://rest.uniprot.org/uniprotkb/search?query={q}"
                f"&fields=accession,sequence,gene_primary&format=json", dest):
        return None, None
    res = json.load(open(dest, encoding="utf-8")).get("results", [])
    res = [r for r in res if any(g.get("geneName", {}).get("value") == gene
                                 for g in r.get("genes", []))] or res
    if not res:
        return None, None
    return res[0]["primaryAccession"], res[0]["sequence"]["value"]


def alphafold(acc, d):
    meta = os.path.join(d, f"{acc}.af.json")
    if not curl(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", meta):
        return None
    entries = json.load(open(meta, encoding="utf-8"))
    ent = next((e for e in entries if e.get("uniprotAccession") == acc), entries[0] if entries else None)
    if not ent or not ent.get("pdbUrl"):
        return None
    pdb = os.path.join(d, f"{acc}.pdb")
    return pdb if curl(ent["pdbUrl"], pdb) else None


def parse_ca(pdb):
    ca = {}
    for line in open(pdb, encoding="utf-8", errors="replace"):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            i = int(line[22:26])
            ca[i] = (float(line[30:38]), float(line[38:46]), float(line[46:54]), float(line[60:66]))
    return ca


def main():
    menu = json.load(open(sys.argv[1], encoding="utf-8"))
    d = sys.argv[2]
    os.makedirs(d, exist_ok=True)
    out = {}
    for gene in sorted(menu["genes"]):
        acc, seq = uniprot(gene, d)
        if not acc:
            print(f"{gene:9s} no UniProt entry")
            continue
        res = menu["genes"][gene]["residues"]
        f, share = box_to_canonical(gene, seq, res)
        if f is None:
            print(f"{gene:9s} {acc} numbering matches at best {share:.0%}; skipped")
            continue
        pdb = alphafold(acc, d)
        if not pdb:
            print(f"{gene:9s} {acc} no single-model AlphaFold file; skipped")
            continue
        ca = parse_ca(pdb)
        idx = sorted(ca)
        xyz = np.array([ca[i][:3] for i in idx])
        cn = ((np.linalg.norm(xyz[:, None] - xyz[None], axis=2) < 10.0).sum(axis=1) - 1)
        burial = dict(zip(idx, cn.tolist()))
        am = {}
        amf = os.path.join(d, f"{acc}.am.csv")
        if curl(f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-aa-substitutions.csv", amf):
            for line in open(amf, encoding="utf-8"):
                parts = line.strip().split(",")
                if len(parts) >= 2 and parts[0][:1].isalpha() and parts[0][1:-1].isdigit():
                    try:
                        am[parts[0]] = float(parts[1])
                    except ValueError:
                        pass
        keep = {}
        for p, r in res.items():
            c = f(int(p))
            if not (1 <= c <= len(seq)) or seq[c - 1] != r["ref_aa"] or c not in ca:
                continue
            keep[p] = {"canonical": c, "plddt": ca[c][3], "contacts": burial[c],
                       "am": {a: am.get(f"{r['ref_aa']}{c}{a}") for a in r["alt_aa"] if a != "*"}}
        out[gene] = {"uniprot": acc, "length": len(seq), "numbering_match": round(share, 3),
                     "alphamissense": bool(am), "residues": keep}
        print(f"{gene:9s} {acc} {len(seq)} aa, numbering {share:.0%}, {len(keep)} residues, "
              f"AlphaMissense {'yes' if am else 'no'}")
    json.dump(out, open(sys.argv[3], "w"), indent=0)
    print(f"wrote {sys.argv[3]}: {len(out)} genes")


if __name__ == "__main__":
    main()
