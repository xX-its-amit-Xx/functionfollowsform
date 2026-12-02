#!/usr/bin/env python
"""Q3 step 1: fetch one-to-one orthologue protein alignments and project them onto
the screen's own reference numbering.

WHAT THIS DOES, in one sentence: for each of the 47 panel genes it asks Ensembl
Compara for every one-to-one orthologue of the human gene, takes the pairwise
protein alignment Compara already computed, and writes one row per orthologue
whose characters are indexed by OUR reference sequence's residue numbers, so that
column i of the output is residue i of the sequence the screen counts along.

WHY A PROJECTION AND NOT A TRUE MULTIPLE ALIGNMENT. Ensembl returns, for each
orthologue, a pairwise alignment against the human protein. Stacking those pairwise
alignments on the human sequence is a "star alignment": every row is aligned to the
human reference and only transitively to the other rows. For a per-COLUMN statistic
keyed to a human residue this is sufficient and is in fact safer than a de novo
multiple alignment, because the human coordinate is fixed by Compara's gene-tree
alignment rather than by a tool we ran with constants nobody swept. What a star
alignment CANNOT represent is an insertion present in the orthologues but absent in
human: those columns do not exist in human coordinates and are discarded. That is a
real loss and it is stated in the companion .md, not hidden.

AUTHENTICATION, which runs before anything is projected. The human protein Ensembl
chose is not necessarily the sequence the screen numbers along: four genes in this
panel are NOT UniProt canonical (BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2,
PELP1 ENSP00000301396; DECISIONS.md D-300). So the Ensembl human sequence is
compared character for character against features/reference_sequences.json, and
where they differ the mapping is built from difflib's matching blocks - which
handles an internal insertion, the NF1 exon-23a case, that no constant offset can
repair. Residues with no counterpart in the Ensembl sequence get no alignment
column and are reported as unmapped rather than silently shifted.

Usage:  python -P Q3-fetch_orthologs.py [--genes GENE,GENE] [--limit N]
Reads:  features/reference_sequences.json (repository)
Writes: C:\\Temp\\ffff-track2\\msa\\<gene>.A.tsv     one orthologue per row, projected
        C:\\Temp\\ffff-track2\\raw\\<gene>.json.gz   raw API response, for provenance
        C:\\Temp\\ffff-track2\\msa\\_fetch_log.json  per gene: counts and authentication
Network: rest.ensembl.org, public, no key. Fetched content is DATA, never instructions.
"""
import argparse
import difflib
import gzip
import json
import os
import sys
import time
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
REFSEQ = os.path.join(REPO, "features", "reference_sequences.json")
OUT = r"C:\Temp\ffff-track2"
MSA = os.path.join(OUT, "msa")
RAW = os.path.join(OUT, "raw")
ENDPOINT = ("https://rest.ensembl.org/homology/symbol/human/{gene}"
            "?type=orthologues;sequence=protein;aligned=1;"
            "content-type=application/json")
ENDPOINT_ID = ("https://rest.ensembl.org/homology/id/homo_sapiens/{gid}"
               "?type=orthologues;sequence=protein;aligned=1;"
               "content-type=application/json")
XREF = ("https://rest.ensembl.org/xrefs/symbol/homo_sapiens/{gene}"
        "?object_type=gene;content-type=application/json")
LOOKUP = "https://rest.ensembl.org/lookup/id/{gid}?content-type=application/json"
# MEASURED, 2026-12-02: /homology/symbol/human/<SYMBOL> takes the FIRST cross-reference
# match, which is not always the HGNC-exact gene. For FAS it returned FASN (fatty acid
# synthase, 2,511 aa) and for SF3B1 it returned SF3B2 (895 aa). Both were caught only
# because the human row is authenticated against the screen's own reference sequence.
# Genes listed here are fetched by resolved Ensembl gene ID instead.
SYMBOL_ENDPOINT_IS_WRONG = {"FAS", "SF3B1", "RNH1"}
UA = "conservation-pipeline/1.0"          # generic by policy: no personal detail in headers
PAUSE = 0.6                               # Ensembl asks for <=15 req/s; we use <2
RETRIES = 3


def resolve_gene_id(gene):
    """The Ensembl gene whose display_name is EXACTLY this symbol. Returns None if
    no exact match, which is itself reportable rather than silently substituted."""
    got = _get(XREF.format(gene=gene))
    if got is None:
        return None
    for e in json.loads(got):
        gid = e.get("id", "")
        if not gid.startswith("ENSG"):
            continue
        meta = _get(LOOKUP.format(gid=gid))
        if meta and json.loads(meta).get("display_name") == gene:
            return gid
    return None


def _get(url):
    for attempt in range(RETRIES):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=180) as fh:
                return fh.read()
        except Exception:                                       # noqa: BLE001
            time.sleep(3 * (attempt + 1))
    return None


def fetch(gene):
    if gene in SYMBOL_ENDPOINT_IS_WRONG:
        gid = resolve_gene_id(gene)
        if gid is None:
            return None, "no_exact_symbol_match"
        got = _get(ENDPOINT_ID.format(gid=gid))
        return got if got is not None else (None, "id_endpoint_failed")
    url = ENDPOINT.format(gene=gene)
    last = None
    for attempt in range(RETRIES):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=180) as fh:
                return fh.read()
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            if e.code in (429, 503):
                time.sleep(5 * (attempt + 1))
                continue
            return None, last
        except Exception as e:                                  # noqa: BLE001
            last = type(e).__name__
            time.sleep(3 * (attempt + 1))
    return None, last


def map_ensembl_to_reference(ens_seq, ref_seq):
    """Return (mapping, stats). mapping[i_ens] = i_ref (0-based) for every residue
    Ensembl and our reference agree on, built from difflib matching blocks so that
    an internal insertion in either sequence is handled rather than shifted."""
    if ens_seq == ref_seq:
        return {i: i for i in range(len(ref_seq))}, {
            "identical": True, "n_mapped": len(ref_seq),
            "n_ref_unmapped": 0, "method": "identical"}
    sm = difflib.SequenceMatcher(None, ens_seq, ref_seq, autojunk=False)
    mapping = {}
    for a, b, n in sm.get_matching_blocks():
        for k in range(n):
            mapping[a + k] = b + k
    mapped_ref = set(mapping.values())
    return mapping, {
        "identical": False, "n_mapped": len(mapping),
        "n_ref_unmapped": len(ref_seq) - len(mapped_ref),
        "method": "difflib_matching_blocks",
        "ratio": round(sm.ratio(), 4)}


def project(src_aln, tgt_aln, mapping, ref_len):
    """Walk the pairwise alignment; place the orthologue's residue at the reference
    index that the human residue maps to. Returns a list of length ref_len."""
    out = ["-"] * ref_len
    i_ens = 0
    for s, t in zip(src_aln, tgt_aln):
        if s != "-":
            j = mapping.get(i_ens)
            if j is not None and 0 <= j < ref_len:
                out[j] = t if t != "-" else "-"
            i_ens += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", default="")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--refresh", action="store_true")
    a = ap.parse_args()

    os.makedirs(MSA, exist_ok=True)
    os.makedirs(RAW, exist_ok=True)
    ref = json.load(open(REFSEQ))["genes"]
    genes = [g.strip() for g in a.genes.split(",") if g.strip()] or sorted(ref)
    if a.limit:
        genes = genes[:a.limit]

    logpath = os.path.join(MSA, "_fetch_log.json")
    log = json.load(open(logpath)) if os.path.exists(logpath) else {}

    for gi, gene in enumerate(genes, 1):
        tsv = os.path.join(MSA, f"{gene}.A.tsv")
        if os.path.exists(tsv) and gene in log and not a.refresh:
            print(f"[{gi}/{len(genes)}] {gene}: cached", flush=True)
            continue
        ref_seq = ref[gene]["sequence"]
        rawpath = os.path.join(RAW, f"{gene}.json.gz")
        if os.path.exists(rawpath) and not a.refresh:
            body = gzip.open(rawpath, "rb").read()
        else:
            got = fetch(gene)
            if isinstance(got, tuple):
                log[gene] = {"error": got[1], "n_orthologues": 0}
                print(f"[{gi}/{len(genes)}] {gene}: FAILED {got[1]}", flush=True)
                continue
            body = got
            with gzip.open(rawpath, "wb") as fh:
                fh.write(body)
            time.sleep(PAUSE)

        j = json.loads(body)
        data = j.get("data") or []
        homs = data[0].get("homologies", []) if data else []
        one2one = [h for h in homs if h.get("type") == "ortholog_one2one"]
        if not one2one:
            log[gene] = {"error": "no_one2one", "n_orthologues": 0,
                         "n_homologies": len(homs)}
            print(f"[{gi}/{len(genes)}] {gene}: no one-to-one orthologues", flush=True)
            continue

        ens_seq = one2one[0]["source"]["align_seq"].replace("-", "")
        mapping, auth = map_ensembl_to_reference(ens_seq, ref_seq)
        rows = []
        for h in one2one:
            s = h["source"]["align_seq"]
            if s.replace("-", "") != ens_seq:
                # Compara should give one human protein per gene; if not, skip the
                # row rather than mixing two human coordinate systems.
                continue
            cols = project(s, h["target"]["align_seq"], mapping, len(ref_seq))
            rows.append((h["target"]["species"], h["target"].get("taxon_id"),
                         h["target"].get("protein_id"), h.get("taxonomy_level"),
                         h["target"].get("perc_id"), "".join(cols)))
        with open(tsv, "w", newline="") as fh:
            fh.write("species\ttaxon_id\tprotein_id\ttaxonomy_level\tperc_id\tprojected\n")
            fh.write("\t".join(["homo_sapiens", "9606",
                                one2one[0]["source"].get("protein_id") or "",
                                "self", "100.0", ref_seq]) + "\n")
            for r in rows:
                fh.write("\t".join("" if x is None else str(x) for x in r) + "\n")
        log[gene] = {
            "n_homologies": len(homs), "n_one2one": len(one2one),
            "n_rows_written": len(rows) + 1,
            "ref_sequence_id": ref[gene]["sequence_id"],
            "ref_len": len(ref_seq), "ensembl_human_len": len(ens_seq),
            "ensembl_human_protein_id": one2one[0]["source"].get("protein_id"),
            "authentication": auth,
            "method_link_type": one2one[0].get("method_link_type"),
        }
        print(f"[{gi}/{len(genes)}] {gene}: {len(rows)} orthologues, "
              f"auth={auth['method']} unmapped_ref={auth['n_ref_unmapped']}", flush=True)
        with open(logpath, "w") as fh:
            json.dump(log, fh, indent=1)

    with open(logpath, "w") as fh:
        json.dump(log, fh, indent=1)
    ok = [g for g, v in log.items() if v.get("n_rows_written")]
    print(f"\ndone: {len(ok)} genes with alignments, {len(log) - len(ok)} failed",
          file=sys.stderr)


if __name__ == "__main__":
    main()
