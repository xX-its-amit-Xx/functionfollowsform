"""Fetch MobiDB records for the 47 panel accessions. Writes one JSON per accession
into the directory given as argv[1]. Accession list read from argv[2] (one per line).
Run with: python -P fetch_mobidb.py <outdir> <acclist>
"""
import json
import os
import sys
import time
import urllib.request

OUT = sys.argv[1]
ACCS = [l.strip() for l in open(sys.argv[2]) if l.strip()]
os.makedirs(OUT, exist_ok=True)
for acc in ACCS:
    dest = os.path.join(OUT, acc + ".json")
    if os.path.exists(dest) and os.path.getsize(dest) > 200:
        print("skip", acc)
        continue
    url = "https://mobidb.org/api/download?acc=%s&format=json" % acc
    req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0",
                                               "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=60) as fh:
            body = fh.read()
        json.loads(body)
        with open(dest, "wb") as out:
            out.write(body)
        print("ok", acc, len(body))
    except Exception as exc:
        print("FAIL", acc, type(exc).__name__, exc)
    time.sleep(0.4)
