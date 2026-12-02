"""Q4 — fetch the AlphaFold predicted models whose per-residue values the feature table already uses.

Usage: python -P Q4-fetch_models.py <features_cache_dir> <out_dir>

Downloads exactly the pdb_url recorded in features/cache/<GENE>.json's log, so the coordinates
are from the SAME model version (v6) that produced the rsa and plddt columns. Skip-if-done.
No identity is sent: generic urllib User-Agent, URL contains only an AlphaFold entry id.
"""
import json
import glob
import os
import sys
import time
import urllib.request

cache_dir = sys.argv[1]
out_dir = sys.argv[2]
os.makedirs(out_dir, exist_ok=True)

manifest = []
for f in sorted(glob.glob(os.path.join(cache_dir, "*.json"))):
    gene = os.path.basename(f)[:-5]
    log = json.load(open(f, encoding="utf-8"))["log"]
    af = log.get("alphafold") or {}
    url = af.get("pdb_url")
    rec = {
        "gene": gene,
        "uniprot_accession": log.get("accession"),
        "screen_sequence_id": log.get("screen_sequence_id"),
        "alphafold_entry": af.get("alphafold_entry"),
        "alphafold_version": af.get("alphafold_version"),
        "model_created": af.get("model_created"),
        "pdb_url": url,
        "af_sequence_equals_canonical": log.get("alphafold_sequence_equals_canonical"),
        "local_file": None,
        "status": None,
    }
    if not url:
        rec["status"] = "NO_MODEL"
        manifest.append(rec)
        continue
    dest = os.path.join(out_dir, af["alphafold_entry"] + ".pdb")
    rec["local_file"] = dest
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        rec["status"] = "cached"
        manifest.append(rec)
        continue
    try:
        req = urllib.request.Request(url)
        with urllib.request.urlopen(req, timeout=120) as r:
            body = r.read()
        with open(dest, "wb") as fh:
            fh.write(body)
        rec["status"] = "downloaded:%d" % len(body)
        time.sleep(0.3)
    except Exception as e:  # noqa: BLE001
        rec["status"] = "ERROR:%s" % e
    manifest.append(rec)
    print(rec["gene"], rec["status"], flush=True)

with open(os.path.join(out_dir, "_manifest.json"), "w", encoding="utf-8") as fh:
    json.dump({"fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               "source": "AlphaFold Protein Structure Database, model v6 pdb files",
               "models": manifest}, fh, indent=1)
print("manifest written;", sum(1 for m in manifest if m["status"] and m["status"].startswith(("downloaded", "cached"))), "models available")
