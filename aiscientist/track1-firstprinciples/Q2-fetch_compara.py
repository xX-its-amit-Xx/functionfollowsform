#!/usr/bin/env python
"""Q2 / Track 2, Alignment A: fetch Ensembl Compara one-to-one orthologues per gene.

WHAT THIS DOES
  For each of the 47 screen genes, asks the Ensembl REST API for the Compara
  orthologues of the human gene, WITH the pairwise protein alignment of each
  orthologue against the human representative protein.  Writes one raw JSON per
  gene so the fetch is resumable and auditable, and records the Compara release.

WHY COMPARA AND NOT A BLAST HIT LIST
  Compara orthology is called from a reconciled gene tree, so every row carries a
  known species and a known orthology class (one2one / one2many).  That is what
  makes a per-clade count, and any later phylogenetic control, possible at all.
  A BLAST hit list gives sequences without species identity you can trust.

WHAT IT DOES NOT DO
  It does not build the alignment, does not authenticate the human row, and does
  not judge depth.  Those are Q2-authenticate_msa.py and Q2-build_depth.py.

Resumable: a gene whose output file already exists and parses is skipped.
Usage:  python Q2-fetch_compara.py [--outdir C:/Temp/ffff-track2/raw/compara]
"""
import argparse
import json
import os
import sys
import time

import requests

REF_SEQ_JSON = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "features", "reference_sequences.json"
)
ENSEMBL = "https://rest.ensembl.org"
# A generic client name on purpose: no personal or project identity goes to an outside service.
UA = "msa-depth-curation/1.0 (python-requests)"


def ensembl_session():
    s = requests.Session()
    s.headers.update({"Content-Type": "application/json", "User-Agent": UA})
    return s


def get_release(s):
    r = s.get(f"{ENSEMBL}/info/comparas", timeout=120)
    r.raise_for_status()
    comparas = {c["name"]: c["release"] for c in r.json()["comparas"]}
    r2 = s.get(f"{ENSEMBL}/info/software", timeout=120)
    r2.raise_for_status()
    return {
        "ensembl_rest_release": r2.json()["release"],
        "compara_vertebrates_release": comparas.get("vertebrates"),
        "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }


def fetch_gene(s, gene, outpath, tries=4):
    params = {
        "type": "orthologues",
        "sequence": "protein",
        "aligned": 1,
        "compara": "vertebrates",
        "format": "full",
        "cigar_line": 0,
    }
    url = f"{ENSEMBL}/homology/symbol/human/{gene}"
    last = None
    for attempt in range(tries):
        try:
            r = s.get(url, params=params, timeout=900)
            if r.status_code == 429:
                wait = float(r.headers.get("Retry-After", 5))
                time.sleep(wait + 1)
                continue
            r.raise_for_status()
            d = r.json()
            with open(outpath, "w", encoding="utf-8") as f:
                json.dump(d, f)
            return d
        except Exception as e:  # network / 5xx: retry with backoff
            last = e
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"{gene}: fetch failed after {tries} tries: {last}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=r"C:/Temp/ffff-track2/raw/compara")
    ap.add_argument("--refseq", default=REF_SEQ_JSON)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    genes = sorted(json.load(open(args.refseq, encoding="utf-8"))["genes"].keys())
    s = ensembl_session()
    rel = get_release(s)
    with open(os.path.join(args.outdir, "_release.json"), "w", encoding="utf-8") as f:
        json.dump(rel, f, indent=1)
    print("release:", rel, flush=True)

    log = {}
    for i, gene in enumerate(genes, 1):
        out = os.path.join(args.outdir, f"{gene}.json")
        if os.path.exists(out) and os.path.getsize(out) > 200:
            try:
                json.load(open(out, encoding="utf-8"))
                print(f"[{i}/{len(genes)}] {gene} cached", flush=True)
                continue
            except Exception:
                pass
        t0 = time.time()
        d = fetch_gene(s, gene, out)
        hom = d.get("data", [{}])[0].get("homologies", []) if d.get("data") else []
        n121 = sum(1 for h in hom if h.get("type") == "ortholog_one2one")
        log[gene] = {"n_homologies": len(hom), "n_one2one": n121, "secs": round(time.time() - t0, 1)}
        print(f"[{i}/{len(genes)}] {gene} n={len(hom)} one2one={n121} {log[gene]['secs']}s", flush=True)
        time.sleep(0.4)  # be a polite client of a public API

    with open(os.path.join(args.outdir, "_fetch_log.json"), "w", encoding="utf-8") as f:
        json.dump({"release": rel, "genes": log}, f, indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    sys.exit(main())
