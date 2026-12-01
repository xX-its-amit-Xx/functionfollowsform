#!/usr/bin/env python
"""For genes whose screen positions do NOT fit the UniProt canonical sequence,
test every UniProt isoform and every RefSeq protein, and report which sequence
the screen's numbering actually uses.

WHY a shift is not enough: NF1's exact matches sit at 45% with no shift and 60%
at shift +21. That pattern - part of the protein matching one frame and the rest
matching a frame 21 residues along - is the signature of an INTERNAL insertion,
not a different start codon. A constant offset cannot repair it; only the actual
alternative sequence can. NF1 exon 23a encodes a 21-residue insertion, which is
exactly the observed shift, so the hypothesis is testable: fetch the isoform that
contains it and the match should go to ~100%.

Usage:  python features/resolve_isoforms.py GENE [GENE ...]
Reads:  features/_screen_positions.json
Writes: features/isoform_resolution.json
Sources: UniProt REST (isoform FASTA), NCBI E-utilities (RefSeq protein FASTA).
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
AA = set("ACDEFGHIKLMNPQRSTVWY")
UA = "python-urllib/isoform-position-check"


def get(url, accept="text/plain"):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": accept})
    with urllib.request.urlopen(req, timeout=90) as r:
        return r.read().decode("utf-8")


def parse_fasta(text):
    out, hdr, buf = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if hdr is not None:
                out.append((hdr, "".join(buf)))
            hdr, buf = line[1:], []
        elif line.strip():
            buf.append(line.strip())
    if hdr is not None:
        out.append((hdr, "".join(buf)))
    return out


def uniprot_isoforms(symbol):
    """All reviewed human entries for the symbol, INCLUDING isoform sequences."""
    url = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode({
        "query": f"(gene:{symbol}) AND (organism_id:9606) AND (reviewed:true)",
        "format": "fasta", "includeIsoform": "true"})
    return parse_fasta(get(url))


def refseq_proteins(symbol):
    """RefSeq human protein sequences for the symbol, via NCBI E-utilities."""
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    term = f'{symbol}[Gene Name] AND "Homo sapiens"[Organism] AND srcdb_refseq[Properties]'
    es = get(base + "esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "protein", "term": term, "retmax": "25", "retmode": "json"}))
    ids = json.loads(es).get("esearchresult", {}).get("idlist", [])
    if not ids:
        return []
    time.sleep(0.4)
    fa = get(base + "efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "protein", "id": ",".join(ids), "rettype": "fasta", "retmode": "text"}))
    return parse_fasta(fa)


def score(seq, pairs):
    usable = [(p, r) for p, r in pairs if r in AA]
    ok = sum(1 for p, r in usable if 0 <= p - 1 < len(seq) and seq[p - 1] == r)
    return ok, len(usable)


def main():
    pos = json.load(open(os.path.join(HERE, "_screen_positions.json")))
    genes = sys.argv[1:] or ["BRCA1", "HNRNPU", "NF1", "PELP1"]
    out = {"_meta": {"fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                     "sources": ["UniProt REST stream, includeIsoform=true",
                                 "NCBI E-utilities esearch+efetch, db=protein, srcdb_refseq"]},
           "genes": {}}
    for g in genes:
        pairs = [(p, r) for p, r in pos[g]]
        cands = []
        for src, fetcher in (("uniprot", uniprot_isoforms), ("refseq", refseq_proteins)):
            try:
                for hdr, seq in fetcher(g):
                    ok, n = score(seq, pairs)
                    cands.append({"source": src, "id": hdr.split()[0], "header": hdr[:140],
                                  "length": len(seq), "matches": ok, "n": n,
                                  "frac": round(ok / n, 4) if n else None})
            except Exception as exc:  # noqa: BLE001
                cands.append({"source": src, "error": repr(exc)})
            time.sleep(0.4)
        good = [c for c in cands if c.get("frac") is not None]
        good.sort(key=lambda c: -c["frac"])
        out["genes"][g] = {"n_pairs": len(pairs), "best": good[0] if good else None,
                           "candidates": good[:12],
                           "errors": [c for c in cands if "error" in c]}
        b = good[0] if good else None
        print(f"{g}: best = {b['id'] if b else 'NONE'} ({b['source'] if b else '-'}) "
              f"len={b['length'] if b else '-'} match={b['frac']:.2%}" if b else f"{g}: NONE",
              file=sys.stderr)
    with open(os.path.join(HERE, "isoform_resolution.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote features/isoform_resolution.json", file=sys.stderr)


if __name__ == "__main__":
    main()
