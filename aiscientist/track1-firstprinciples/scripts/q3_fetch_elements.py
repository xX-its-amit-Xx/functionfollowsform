"""Fetch UniProt experimentally derived secondary-structure elements (Helix, Beta strand, Turn)
with start/end for every accession in the panel. Writes one JSON per accession and a tidy CSV.

Usage: python -P q3_fetch_elements.py <repo_root> <outdir>
Network: rest.uniprot.org only. No identifying information is sent.
"""
import json, os, sys, time, urllib.request, csv, glob

ROOT, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)

meta = {}
for p in glob.glob(ROOT + "/features/cache/*.json"):
    gene = os.path.splitext(os.path.basename(p))[0]
    log = json.load(open(p))["log"]
    meta[gene] = {"acc": log["accession"],
                  "canonical": log.get("screen_numbering_is_canonical"),
                  "screen_sequence_id": log.get("screen_sequence_id"),
                  "canonical_length": log.get("canonical_length")}

rows = []
for gene, m in sorted(meta.items()):
    acc = m["acc"]
    cache = os.path.join(OUT, f"up_{acc}.json")
    if not os.path.exists(cache):
        url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
        req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
        with urllib.request.urlopen(req, timeout=60) as fh:
            open(cache, "wb").write(fh.read())
        time.sleep(0.3)
    j = json.load(open(cache, encoding="utf-8"))
    for f in j.get("features", []):
        t = f.get("type")
        if t not in ("Helix", "Beta strand", "Turn"):
            continue
        loc = f.get("location", {})
        s = (loc.get("start") or {}).get("value")
        e = (loc.get("end") or {}).get("value")
        if s is None or e is None:
            continue
        ev = f.get("evidences") or []
        rows.append({"gene": gene, "uniprot_accession": acc,
                     "screen_numbering_is_canonical": m["canonical"],
                     "element_type": t, "start": s, "end": e,
                     "length": e - s + 1,
                     "evidence_codes": ";".join(sorted({x.get("evidenceCode", "") for x in ev})),
                     "evidence_sources": ";".join(sorted({str(x.get("source", "")) for x in ev})),
                     "description": f.get("description") or ""})

with open(os.path.join(OUT, "elements.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
json.dump(meta, open(os.path.join(OUT, "acc_meta.json"), "w"), indent=1)
print("accessions", len(meta), "elements", len(rows))
