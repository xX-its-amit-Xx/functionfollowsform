#!/usr/bin/env python
"""Q2 / Track 2: resolve each gene's Ensembl gene ID from UniProt, and refetch Compara by ID.

WHY THIS FILE EXISTS - a failure the authentication gate caught
  The obvious way to get orthologues is /homology/symbol/human/<GENE>.  Run that
  for our 47 genes and one of them comes back as a different protein: the symbol
  "FAS" resolved to ENSG00000169710, which is FASN (fatty acid synthase, 2,511
  residues), not the death receptor FAS/CD95 (ENSG00000026103, UniProt P25445,
  335 residues) that the screen measured.  Every conservation number computed for
  "FAS" from that fetch would have been a number about a lipid enzyme, and it
  would have looked completely normal.  A gene symbol is a label, not an
  identifier; UniProt's own cross-reference is the identifier.

WHAT IT DOES
  For each gene, reads the authoritative UniProt accession from
  features/reference_sequences.json, asks UniProt REST for that entry's Ensembl
  cross-references, and refetches Compara orthologues keyed to the Ensembl GENE
  ID.  Writes the result alongside the symbol-based fetch so the two can be
  compared rather than one quietly replacing the other.

WHAT IT CANNOT FIX
  Compara aligns ONE representative protein per gene.  If that representative is
  a short isoform (SF3B1's is 895 residues against the screen's 1,304), fetching
  by ID changes nothing: the missing residues have no column in any Compara
  alignment and must be reported as having none.
"""
import argparse
import json
import os
import time

import requests

HERE = os.path.dirname(os.path.abspath(__file__))
REF_SEQ_JSON = os.path.join(HERE, "..", "..", "features", "reference_sequences.json")
UA = "msa-depth-curation/1.0 (python-requests)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=r"C:/Temp/ffff-track2/raw/compara_byid")
    ap.add_argument("--symbol-dir", default=r"C:/Temp/ffff-track2/raw/compara")
    ap.add_argument("--refseq", default=REF_SEQ_JSON)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    ref = json.load(open(args.refseq, encoding="utf-8"))["genes"]
    s = requests.Session()
    s.headers.update({"User-Agent": UA})

    xref = {}
    for gene in sorted(ref):
        acc = ref[gene]["uniprot_accession"]
        p = os.path.join(args.outdir, f"_xref_{acc}.json")
        if os.path.exists(p):
            d = json.load(open(p, encoding="utf-8"))
        else:
            r = s.get(
                f"https://rest.uniprot.org/uniprotkb/{acc}.json",
                params={"fields": "xref_ensembl,gene_names"},
                timeout=180,
            )
            r.raise_for_status()
            d = r.json()
            json.dump(d, open(p, "w", encoding="utf-8"))
            time.sleep(0.2)
        genes_ids, prot_ids = set(), set()
        for xr in d.get("uniProtKBCrossReferences", []):
            if xr.get("database") != "Ensembl":
                continue
            for prop in xr.get("properties", []):
                if prop.get("key") == "GeneId":
                    genes_ids.add(prop["value"].split(".")[0])
                if prop.get("key") == "ProteinId":
                    prot_ids.add(prop["value"].split(".")[0])
        xref[gene] = {
            "uniprot_accession": acc,
            "ensembl_gene_ids": sorted(genes_ids),
            "ensembl_protein_ids": sorted(prot_ids),
        }
        print(gene, acc, sorted(genes_ids), flush=True)

    # compare against what the symbol fetch actually used
    report = {}
    for gene in sorted(ref):
        sp = os.path.join(args.symbol_dir, f"{gene}.json")
        used = None
        if os.path.exists(sp):
            d = json.load(open(sp, encoding="utf-8"))
            data = d.get("data") or []
            homs = data[0].get("homologies", []) if data else []
            if homs:
                used = homs[0]["source"]["id"]
        want = xref[gene]["ensembl_gene_ids"]
        agree = used in want if (used and want) else None
        report[gene] = {
            "ensembl_gene_id_used_by_symbol_fetch": used,
            "ensembl_gene_ids_from_uniprot": want,
            "symbol_fetch_agrees_with_uniprot": agree,
        }
        if agree is False:
            print(f"  MISMATCH {gene}: symbol fetch used {used}, UniProt says {want}", flush=True)

    # refetch by gene ID wherever the symbol fetch disagreed or is missing
    params = {
        "type": "orthologues",
        "sequence": "protein",
        "aligned": 1,
        "compara": "vertebrates",
        "format": "full",
        "cigar_line": 0,
    }
    s2 = requests.Session()
    s2.headers.update({"Content-Type": "application/json", "User-Agent": UA})
    for gene, rep in report.items():
        if rep["symbol_fetch_agrees_with_uniprot"] is not False:
            continue
        for gid in rep["ensembl_gene_ids_from_uniprot"]:
            out = os.path.join(args.outdir, f"{gene}.json")
            if os.path.exists(out) and os.path.getsize(out) > 200:
                break
            # Ensembl REST 116 route is /homology/id/:species/:id
            r = s2.get(f"https://rest.ensembl.org/homology/id/human/{gid}", params=params, timeout=900)
            if r.status_code != 200:
                print(f"  refetch {gene} {gid}: HTTP {r.status_code}", flush=True)
                continue
            json.dump(r.json(), open(out, "w", encoding="utf-8"))
            print(f"  refetched {gene} by {gid}", flush=True)
            time.sleep(0.5)
            break

    json.dump(
        {
            "checked_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "xref": xref,
            "symbol_vs_uniprot": report,
        },
        open(os.path.join(args.outdir, "_id_resolution.json"), "w", encoding="utf-8"),
        indent=1,
    )
    print("done", flush=True)


if __name__ == "__main__":
    main()
