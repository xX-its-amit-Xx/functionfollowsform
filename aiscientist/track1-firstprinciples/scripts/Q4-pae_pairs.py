"""Q4 - Predicted aligned error for the salt-bridge PAIRS, which is the right confidence for a pair.

Usage: python -P Q4-pae_pairs.py <partner_table.csv> <work_dir> <out_json>

pLDDT is a PER-RESIDUE confidence. A salt bridge is a statement about the RELATIVE position of two
residues, so the quantity that bounds it is AlphaFold's predicted aligned error, PAE(i,j): the
expected error in residue j's position when the prediction and the true structure are aligned on
residue i. It is NOT in the .pdb files we hold; it is a separate file in the AlphaFold database.

This script downloads only the PAE file for each model that has a 4 A pair, pulls out the needed
(i, j) entries, and DELETES the large file again, so nothing big is left on disk.
Downloaded JSON is read as data in its own directory, never executed.
"""
import csv
import json
import os
import re
import sys
import time
import urllib.request

tbl, work, out_json = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(work, exist_ok=True)

rows = list(csv.DictReader(open(tbl, newline="", encoding="utf-8")))
need = {}
for r in rows:
    s = r.get("partners_4A_atom", "")
    if not s:
        continue
    i = int(r["canonical_position"])
    for m in re.finditer(r"[A-Z](\d+)\(", s):
        need.setdefault(r["model_entry"], set()).add((i, int(m.group(1))))

result = {"source": "AlphaFold Protein Structure Database, predicted_aligned_error_v6.json",
          "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
          "read": "FULL (the whole PAE matrix was parsed; only the needed cells are kept)",
          "definition_note": "PAE(i,j) = expected positional error at residue j when aligned on i, "
                             "in Angstrom. Asymmetric, so both orders are reported.",
          "pairs": {}, "models": {}}

for entry, pairs in sorted(need.items()):
    url = "https://alphafold.ebi.ac.uk/files/%s-predicted_aligned_error_v6.json" % entry
    dest = os.path.join(work, entry + ".pae.json")
    try:
        with urllib.request.urlopen(urllib.request.Request(url), timeout=300) as r:
            body = r.read()
        with open(dest, "wb") as fh:
            fh.write(body)
        d = json.loads(body.decode("utf-8"))
        obj = d[0] if isinstance(d, list) else d
        key = next(k for k in ("predicted_aligned_error", "pae", "distance") if k in obj)
        M = obj[key]
        n = len(M)
        result["models"][entry] = {"status": "ok", "matrix_n": n, "bytes": len(body),
                                   "max_pae_reported": obj.get("max_predicted_aligned_error")}
        for (i, j) in sorted(pairs):
            v = {}
            if 1 <= i <= n and 1 <= j <= n:
                v["pae_i_to_j_A"] = M[i - 1][j - 1]
                v["pae_j_to_i_A"] = M[j - 1][i - 1]
                v["pae_max_A"] = max(M[i - 1][j - 1], M[j - 1][i - 1])
            else:
                v["error"] = "index outside matrix (n=%d)" % n
            result["pairs"]["%s:%d-%d" % (entry, i, j)] = v
        print(entry, "n=%d" % n, "pairs=%d" % len(pairs), flush=True)
    except Exception as e:  # noqa: BLE001
        result["models"][entry] = {"status": "ERROR:%s" % e}
        print(entry, "ERROR", e, flush=True)
    finally:
        if os.path.exists(dest):
            os.remove(dest)
    time.sleep(0.3)

vals = [v["pae_max_A"] for v in result["pairs"].values() if "pae_max_A" in v]
if vals:
    vals.sort()
    result["summary"] = {
        "n_pairs": len(vals), "min": vals[0], "median": vals[len(vals) // 2], "max": vals[-1],
        "n_pae_max_le_2A": sum(1 for v in vals if v <= 2.0),
        "n_pae_max_le_4A": sum(1 for v in vals if v <= 4.0),
        "n_pae_max_gt_8A": sum(1 for v in vals if v > 8.0),
    }
with open(out_json, "w", encoding="utf-8") as fh:
    json.dump(result, fh, indent=1)
print(json.dumps(result.get("summary", {}), indent=1))
