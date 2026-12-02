"""Paced fetch of per-REACTION participants, so gene -> reaction is exact
(UniProt accession), not a string match on a display name."""
import json
import os
import time
import urllib.request

base = os.path.dirname(os.path.abspath(__file__))
d = os.path.join(base, 'raw', 'rxnpart')
os.makedirs(d, exist_ok=True)
stids = []
for line in open(os.path.join(base, 'reactions.tsv'), encoding='utf-8'):
    s = line.split('\t')[0]
    if s not in stids:
        stids.append(s)
print('reactions:', len(stids))
fails = []
for i, stid in enumerate(stids):
    p = os.path.join(d, stid + '.json')
    if os.path.exists(p) and os.path.getsize(p) > 2:
        continue
    url = 'https://reactome.org/ContentService/data/participants/' + stid
    try:
        req = urllib.request.Request(url, headers={'Accept': 'application/json',
                                                   'User-Agent': 'research-client/1.0'})
        with urllib.request.urlopen(req, timeout=30) as r:
            body = r.read()
        json.loads(body)
        open(p, 'wb').write(body)
    except Exception as e:
        fails.append((stid, str(e)[:50]))
    time.sleep(1.1)
    if i % 25 == 0:
        print(i, flush=True)
print('failures', len(fails), fails[:5])
