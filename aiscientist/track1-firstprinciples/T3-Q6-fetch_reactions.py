"""Paced re-fetch of Reactome reaction records that returned HTTP 429."""
import json
import os
import sys
import time
import urllib.request

base = os.path.dirname(os.path.abspath(__file__))
rxn_dir = os.path.join(base, 'raw', 'rxn')
todo = []
for line in open(os.path.join(base, 'reactions.tsv'), encoding='utf-8'):
    stid = line.split('\t')[0]
    p = os.path.join(rxn_dir, stid + '.json')
    ok = False
    if os.path.exists(p) and os.path.getsize(p) > 500:
        try:
            d = json.load(open(p, encoding='utf-8'))
            ok = isinstance(d, dict) and 'stId' in d
        except Exception:
            ok = False
    if not ok:
        todo.append(stid)
print('to refetch:', len(todo))
fails = []
for i, stid in enumerate(todo):
    url = 'https://reactome.org/ContentService/data/query/enhanced/' + stid
    try:
        req = urllib.request.Request(url, headers={'Accept': 'application/json',
                                                   'User-Agent': 'research-client/1.0'})
        with urllib.request.urlopen(req, timeout=30) as r:
            body = r.read()
        json.loads(body)
        open(os.path.join(rxn_dir, stid + '.json'), 'wb').write(body)
    except Exception as e:
        fails.append((stid, str(e)[:60]))
    time.sleep(1.2)
    if i % 20 == 0:
        print(i, 'done', flush=True)
print('remaining failures:', len(fails), fails[:10])
