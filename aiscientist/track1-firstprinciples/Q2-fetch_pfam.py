#!/usr/bin/env python
"""Q2 / Track 2, Alignment B: fetch Pfam domain alignments per gene from InterPro.

WHAT THIS DOES, per gene
  1. Asks InterPro which Pfam entries match the gene's UniProt accession, and at
     which residue ranges.  Those ranges are UNIPROT-CANONICAL numbered, which is
     why step 3 exists.
  2. For each matched Pfam entry, caches: the entry metadata (counters.proteins =
     how many UniProt proteins the family matches; entry_annotations =
     how many sequences the seed and the full alignment hold), the HMM header
     (LENG = match-state count, NSEQ = seed sequences, EFFN = hmmbuild's own
     effective sequence count), and the SEED alignment in Stockholm format.
  3. Also fetches the UniProt CANONICAL fasta for every accession, because for
     BRCA1, HNRNPU, NF1 and PELP1 the screen's reference sequence is NOT the
     canonical one, so every InterPro coordinate has to be translated onto the
     screen reference before anything is computed from it.

WHY THE SEED AND NOT THE FULL ALIGNMENT
  Stated because it bounds everything downstream.  Pfam's full (UniProt)
  alignments run to 10^5-10^6 sequences per family (PF00010: 191,834), which this
  shared, disk-limited machine cannot hold for 47 genes, and which are
  overwhelmingly redundant.  The seed is small (10^1-10^2), hand-curated and
  deliberately diverse, so it is the better instrument for an effective-depth
  statement - but it is a DIFFERENT instrument from the full alignment, and its
  sequence count is not the family's sequence count.  Both numbers are recorded;
  the one we used is the seed.

WHAT IT DOES NOT DO
  No authentication, no depth, no judgement.  Fetch and cache only.

Resumable.  Usage: python Q2-fetch_pfam.py [--outdir C:/Temp/ffff-track2/raw/pfam]
"""
import argparse
import gzip
import json
import os
import re
import sys
import time

import requests

HERE = os.path.dirname(os.path.abspath(__file__))
REF_SEQ_JSON = os.path.join(HERE, "..", "..", "features", "reference_sequences.json")
INTERPRO = "https://www.ebi.ac.uk/interpro/api"
INTERPRO_WWW = "https://www.ebi.ac.uk/interpro/wwwapi"
UNIPROT = "https://rest.uniprot.org"
UA = "msa-depth-curation/1.0 (python-requests)"


def sess():
    s = requests.Session()
    s.headers.update({"User-Agent": UA})
    return s


def get(s, url, tries=4, **kw):
    last = None
    for a in range(tries):
        try:
            r = s.get(url, timeout=600, **kw)
            if r.status_code == 404:
                return None
            if r.status_code in (429, 503):
                time.sleep(float(r.headers.get("Retry-After", 5)) + 1)
                continue
            r.raise_for_status()
            return r
        except Exception as e:
            last = e
            time.sleep(3 * (a + 1))
    raise RuntimeError(f"GET {url} failed: {last}")


def maybe_gunzip(raw):
    try:
        return gzip.decompress(raw)
    except Exception:
        return raw


def parse_hmm_header(txt):
    out = {}
    for key, cast in (("LENG", int), ("NSEQ", int), ("EFFN", float)):
        m = re.search(rf"^{key}\s+(\S+)", txt, re.M)
        if m:
            out[key.lower()] = cast(m.group(1))
    m = re.search(r"^ACC\s+(\S+)", txt, re.M)
    if m:
        out["hmm_acc"] = m.group(1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=r"C:/Temp/ffff-track2/raw/pfam")
    ap.add_argument("--refseq", default=REF_SEQ_JSON)
    args = ap.parse_args()
    seeddir = os.path.join(args.outdir, "seed")
    os.makedirs(seeddir, exist_ok=True)
    os.makedirs(os.path.join(args.outdir, "canonical"), exist_ok=True)

    ref = json.load(open(args.refseq, encoding="utf-8"))["genes"]
    s = sess()
    manifest = {
        "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "interpro_api": INTERPRO,
        "genes": {},
        "pfam": {},
    }

    # --- UniProt canonical fasta per accession (needed for coordinate translation)
    for gene in sorted(ref):
        acc = ref[gene]["uniprot_accession"]
        p = os.path.join(args.outdir, "canonical", f"{acc}.fasta")
        if not (os.path.exists(p) and os.path.getsize(p) > 50):
            r = get(s, f"{UNIPROT}/uniprotkb/{acc}.fasta")
            if r is None:
                print(f"WARN {gene} {acc}: no UniProt fasta", flush=True)
                continue
            open(p, "w", encoding="utf-8").write(r.text)
        print(f"canonical {gene} {acc} ok", flush=True)

    # --- Pfam matches per gene
    for i, gene in enumerate(sorted(ref), 1):
        acc = ref[gene]["uniprot_accession"]
        mp = os.path.join(args.outdir, f"{gene}.matches.json")
        if os.path.exists(mp) and os.path.getsize(mp) > 20:
            d = json.load(open(mp, encoding="utf-8"))
        else:
            r = get(s, f"{INTERPRO}/entry/pfam/protein/uniprot/{acc}/")
            d = r.json() if r is not None else {"count": 0, "results": []}
            json.dump(d, open(mp, "w", encoding="utf-8"))
            time.sleep(0.3)
        hits = []
        for res in d.get("results", []):
            md = res["metadata"]
            prot = res["proteins"][0]
            frags = [
                (f["start"], f["end"])
                for loc in prot.get("entry_protein_locations", [])
                for f in loc.get("fragments", [])
            ]
            hits.append(
                {
                    "pfam_acc": md["accession"],
                    "pfam_name": md["name"],
                    "ranges_uniprot_canonical": frags,
                }
            )
        manifest["genes"][gene] = {"uniprot_accession": acc, "pfam_hits": hits}
        print(f"[{i}/{len(ref)}] {gene} {acc} pfam={[h['pfam_acc'] for h in hits]}", flush=True)

        for h in hits:
            pa = h["pfam_acc"]
            if pa in manifest["pfam"]:
                continue
            meta_p = os.path.join(args.outdir, f"{pa}.meta.json")
            hmm_p = os.path.join(args.outdir, f"{pa}.hmm.txt")
            seed_p = os.path.join(seeddir, f"{pa}.seed.sto")
            if not os.path.exists(meta_p):
                r = get(s, f"{INTERPRO}/entry/pfam/{pa}/")
                json.dump(r.json(), open(meta_p, "w", encoding="utf-8"))
                time.sleep(0.3)
            meta = json.load(open(meta_p, encoding="utf-8"))["metadata"]
            if not os.path.exists(hmm_p):
                r = get(s, f"{INTERPRO_WWW}/entry/pfam/{pa}/?annotation=hmm")
                open(hmm_p, "wb").write(maybe_gunzip(r.content))
                time.sleep(0.3)
            if not os.path.exists(seed_p):
                r = get(s, f"{INTERPRO_WWW}/entry/pfam/{pa}/?annotation=alignment:seed")
                open(seed_p, "wb").write(maybe_gunzip(r.content))
                time.sleep(0.3)
            hh = parse_hmm_header(open(hmm_p, encoding="utf-8", errors="replace").read(4000))
            manifest["pfam"][pa] = {
                "name": meta["name"]["name"] if isinstance(meta.get("name"), dict) else meta.get("name"),
                "match_state_count_hmm_LENG": hh.get("leng"),
                "seed_sequence_count_hmm_NSEQ": hh.get("nseq"),
                "hmmbuild_effective_sequences_EFFN": hh.get("effn"),
                "hmm_accession_versioned": hh.get("hmm_acc"),
                "n_seqs_seed_alignment": meta.get("entry_annotations", {}).get("alignment:seed"),
                "n_seqs_full_alignment": meta.get("entry_annotations", {}).get("alignment:full"),
                "n_uniprot_proteins_matched": meta.get("counters", {}).get("proteins"),
                "n_taxa_matched": meta.get("counters", {}).get("taxa"),
                "seed_path": seed_p,
            }
            print(f"    {pa} LENG={hh.get('leng')} seed={hh.get('nseq')} full={manifest['pfam'][pa]['n_seqs_full_alignment']}", flush=True)

    json.dump(manifest, open(os.path.join(args.outdir, "_manifest.json"), "w", encoding="utf-8"), indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    sys.exit(main())
