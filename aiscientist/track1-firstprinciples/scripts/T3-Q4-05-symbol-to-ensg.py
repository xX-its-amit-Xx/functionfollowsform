import csv, json, os, urllib.request
SP = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
rows = list(csv.DictReader(open(os.path.join(SP, 'partner_human.csv'), newline='', encoding='utf-8')))
syms = sorted(set(r['gene_symbol'] for r in rows if r['gene_symbol']))
print("symbols:", len(syms))
body = json.dumps({"symbols": syms}).encode()
req = urllib.request.Request("https://rest.ensembl.org/lookup/symbol/homo_sapiens",
                             data=body,
                             headers={'Content-Type': 'application/json',
                                      'Accept': 'application/json',
                                      'User-Agent': 'research-script/1.0'})
res = json.loads(urllib.request.urlopen(req, timeout=120).read().decode())
m = {k: v['id'] for k, v in res.items() if isinstance(v, dict) and v.get('id')}
print("resolved ENSG:", len(m))
missing = [s for s in syms if s not in m]
print("unresolved symbols:", missing)
json.dump(m, open(os.path.join(SP, 'sym2ensg.json'), 'w'), indent=0)
