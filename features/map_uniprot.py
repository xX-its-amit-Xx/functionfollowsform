#!/usr/bin/env python
"""Map the 47 screen gene symbols to UniProt human reviewed (Swiss-Prot) entries
and cache each canonical sequence, so screen positions can be checked against
UniProt numbering.

WHY this exists: every row of the screen table is keyed (gene, protein position,
reference amino acid, substituted amino acid). Nothing in the released data says
which protein isoform's numbering those positions use. If the numbering is not
UniProt canonical, every structural or functional feature we attach to a position
is attached to the WRONG residue, silently. So the check is: does the reference
amino acid the data claims at position p equal the amino acid at index p-1 of the
UniProt canonical sequence?

Usage:  python features/map_uniprot.py
Writes: features/uniprot_map.json   (gene -> accession, length, sequence, candidates)
Source: UniProt REST API, https://rest.uniprot.org/ . Release recorded in the output.
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "uniprot_map.json")
POSJSON = os.path.join(HERE, "_screen_positions.json")
API = "https://rest.uniprot.org/uniprotkb/search"
UA = "python-urllib/uniprot-position-check"  # generic: no user identity sent


def fetch(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode("utf-8")), r.headers.get("X-UniProt-Release", "")


def lookup(symbol):
    q = f'(gene:{symbol}) AND (organism_id:9606) AND (reviewed:true)'
    url = (API + "?" + urllib.parse.urlencode({
        "query": q,
        "fields": "accession,id,gene_primary,gene_names,protein_name,length,sequence",
        "format": "json",
        "size": "25",
    }))
    data, rel = fetch(url)
    cands = []
    for e in data.get("results", []):
        genes = e.get("genes") or []
        primary = (genes[0].get("geneName", {}) or {}).get("value") if genes else None
        all_names = []
        for g in genes:
            if g.get("geneName"):
                all_names.append(g["geneName"]["value"])
            for syn in g.get("synonyms", []) or []:
                all_names.append(syn.get("value"))
        cands.append({
            "accession": e["primaryAccession"],
            "entry": e.get("uniProtkbId"),
            "primary_gene": primary,
            "gene_names": all_names,
            "protein_name": (((e.get("proteinDescription") or {}).get("recommendedName") or {})
                             .get("fullName") or {}).get("value"),
            "length": (e.get("sequence") or {}).get("length"),
            "sequence": (e.get("sequence") or {}).get("value"),
        })
    return cands, rel


def choose(symbol, cands):
    """Prefer an entry whose PRIMARY gene name matches the symbol exactly."""
    exact = [c for c in cands if (c["primary_gene"] or "").upper() == symbol.upper()]
    pool = exact or cands
    # tie-break: longest canonical sequence (the full-length reviewed entry)
    pool = sorted(pool, key=lambda c: -(c["length"] or 0))
    return (pool[0] if pool else None), len(exact)


def main():
    genes = sorted(json.load(open(POSJSON)).keys())
    out = {"_meta": {"source": "UniProt REST (rest.uniprot.org/uniprotkb/search)",
                     "query": "(gene:SYMBOL) AND (organism_id:9606) AND (reviewed:true)",
                     "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                     "release": ""}, "genes": {}}
    for i, g in enumerate(genes, 1):
        try:
            cands, rel = lookup(g)
        except Exception as exc:  # noqa: BLE001 - report, do not guess
            out["genes"][g] = {"error": repr(exc)}
            print(f"[{i}/{len(genes)}] {g}: ERROR {exc}", file=sys.stderr)
            continue
        if rel and not out["_meta"]["release"]:
            out["_meta"]["release"] = rel
        pick, n_exact = choose(g, cands)
        if pick is None:
            out["genes"][g] = {"error": "no reviewed human entry found"}
            print(f"[{i}/{len(genes)}] {g}: NO HIT", file=sys.stderr)
            continue
        out["genes"][g] = {
            "accession": pick["accession"],
            "entry": pick["entry"],
            "protein_name": pick["protein_name"],
            "length": pick["length"],
            "sequence": pick["sequence"],
            "primary_gene": pick["primary_gene"],
            "n_reviewed_hits": len(cands),
            "n_exact_primary_matches": n_exact,
            "ambiguous": n_exact != 1,
            "other_accessions": [c["accession"] for c in cands if c["accession"] != pick["accession"]],
        }
        print(f"[{i}/{len(genes)}] {g} -> {pick['accession']} len={pick['length']} "
              f"(hits={len(cands)}, exact={n_exact})", file=sys.stderr)
        time.sleep(0.2)
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
