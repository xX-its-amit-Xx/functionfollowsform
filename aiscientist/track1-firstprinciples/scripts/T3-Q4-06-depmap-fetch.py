import json, os, time, urllib.request, sys
SP = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
m = json.load(open(os.path.join(SP, 'sym2ensg.json'), encoding='utf-8'))
API = "https://api.platform.opentargets.org/api/v4/graphql"
Q = ("query($id:String!){target(ensemblId:$id){id approvedSymbol isEssential "
     "depMapEssentiality{tissueName screens{depmapId cellLineName geneEffect expression}}}}")
WANT = {'ACH-002475': 'HAP1', 'ACH-000881': 'MELJUSO', 'ACH-000696': 'OVCAR8',
        'ACH-001310': 'HA1E', 'ACH-000219': 'A375'}

cachef = os.path.join(SP, 'depmap_partners.json')
out = json.load(open(cachef, encoding='utf-8')) if os.path.exists(cachef) else {}
items = sorted(m.items())
for i, (sym, ensg) in enumerate(items):
    if sym in out:
        continue
    body = json.dumps({'query': Q, 'variables': {'id': ensg}}).encode()
    req = urllib.request.Request(API, data=body,
                                 headers={'Content-Type': 'application/json',
                                          'User-Agent': 'research-script/1.0'})
    try:
        d = json.loads(urllib.request.urlopen(req, timeout=120).read().decode())
    except Exception as e:
        print("FAIL", sym, ensg, e, flush=True)
        out[sym] = {'ensg': ensg, 'error': str(e)}
        continue
    t = (d.get('data') or {}).get('target')
    if not t:
        out[sym] = {'ensg': ensg, 'error': 'no target node', 'raw_errors': d.get('errors')}
        print("NOTARGET", sym, ensg, flush=True)
        continue
    de = t.get('depMapEssentiality') or []
    vals = {}
    tissue = {}
    for tis in de:
        for s in tis.get('screens') or []:
            if s.get('depmapId') in WANT:
                ln = WANT[s['depmapId']]
                vals.setdefault(ln, []).append(s.get('geneEffect'))
                tissue[ln] = tis.get('tissueName')
    nlines_total = sum(len(tis.get('screens') or []) for tis in de)
    out[sym] = {'ensg': ensg, 'isEssential': t.get('isEssential'),
                'n_depmap_screens_total': nlines_total,
                'gene_effect': {k: (sorted(set(x for x in v if x is not None)) or [None]) for k, v in vals.items()},
                'tissue': tissue}
    if i % 20 == 0:
        print(i, sym, out[sym]['gene_effect'], flush=True)
        json.dump(out, open(cachef, 'w'), indent=0)
    time.sleep(0.15)
json.dump(out, open(cachef, 'w'), indent=0)
have = [s for s, v in out.items() if v.get('gene_effect')]
print("done. symbols queried:", len(out), " with >=1 of our 5 lines:", len(have))
nolines = [s for s, v in out.items() if not v.get('gene_effect')]
print("symbols with NO DepMap gene effect in any of our 5 lines:", len(nolines), nolines)
