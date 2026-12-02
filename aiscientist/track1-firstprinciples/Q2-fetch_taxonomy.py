#!/usr/bin/env python
"""Q2 / Track 2: fetch the NCBI lineage of every species that appears in Alignment A.

Why: "number of distinct clades" is one of the four depth numbers, and a clade
label guessed from a species name is a guess.  Ensembl's /taxonomy/classification
endpoint returns the taxon's ancestors, so the clade is READ from the taxonomy
rather than assigned by eye.  The clade label is still a COMPUTED label - it is
the first match of an ordered list of clade names (Q2-msa_lib.CLADE_ORDER)
against the lineage - and is marked as such everywhere it is used.

Resumable, one file per taxon id.
Usage: python Q2-fetch_taxonomy.py [--compara C:/Temp/ffff-track2/raw/compara]
"""
import argparse
import json
import os
import time

import requests

UA = "msa-depth-curation/1.0 (python-requests)"
ENSEMBL = "https://rest.ensembl.org"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--compara", default=r"C:/Temp/ffff-track2/raw/compara")
    ap.add_argument("--outdir", default=r"C:/Temp/ffff-track2/raw/taxonomy")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    taxa = {}
    for fn in sorted(os.listdir(args.compara)):
        if not fn.endswith(".json") or fn.startswith("_"):
            continue
        d = json.load(open(os.path.join(args.compara, fn), encoding="utf-8"))
        data = d.get("data") or []
        for h in (data[0].get("homologies", []) if data else []):
            t = h.get("target", {})
            if t.get("taxon_id"):
                taxa[int(t["taxon_id"])] = t.get("species")
    print("distinct taxa:", len(taxa), flush=True)

    s = requests.Session()
    s.headers.update({"Content-Type": "application/json", "User-Agent": UA})
    out = {}
    for i, (tid, sp) in enumerate(sorted(taxa.items()), 1):
        p = os.path.join(args.outdir, f"{tid}.json")
        if os.path.exists(p) and os.path.getsize(p) > 20:
            out[str(tid)] = json.load(open(p, encoding="utf-8"))
            continue
        lin = None
        for attempt in range(4):
            try:
                r = s.get(f"{ENSEMBL}/taxonomy/classification/{tid}", params={"simple": 1}, timeout=180)
                if r.status_code in (429, 503):
                    time.sleep(float(r.headers.get("Retry-After", 5)) + 1)
                    continue
                if r.status_code == 400 or r.status_code == 404:
                    lin = []
                    break
                r.raise_for_status()
                lin = [x.get("scientific_name") for x in r.json()]
                break
            except Exception:
                time.sleep(2 * (attempt + 1))
        rec = {"taxon_id": tid, "species": sp, "lineage": lin or []}
        json.dump(rec, open(p, "w", encoding="utf-8"))
        out[str(tid)] = rec
        if i % 25 == 0:
            print(f"[{i}/{len(taxa)}] {sp}", flush=True)
        time.sleep(0.2)

    json.dump(
        {"fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "taxa": out},
        open(os.path.join(args.outdir, "_taxonomy.json"), "w", encoding="utf-8"),
        indent=1,
    )
    print("done", len(out), flush=True)


if __name__ == "__main__":
    main()
