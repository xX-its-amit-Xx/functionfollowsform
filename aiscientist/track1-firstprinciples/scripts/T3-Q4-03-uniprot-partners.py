import csv, json, os, time, urllib.request, urllib.parse, re, sys

SP = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
rows = list(csv.DictReader(open(os.path.join(SP, 'partners.csv'), newline='', encoding='utf-8')))
accs = []
skipped = []
for r in rows:
    a = r['accession']
    if re.fullmatch(r'[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}', a):
        accs.append(a)
    else:
        skipped.append((r['partner'], a, r['n_residue_mentions']))
print("UniProt-shaped accessions:", len(accs))
print("NOT UniProt-shaped (cannot be looked up):")
for s in skipped:
    print("   ", s)

FIELDS = "accession,id,gene_primary,organism_id,organism_name,protein_name,xref_ensembl"
out = {}
B = 50
for i in range(0, len(accs), B):
    chunk = accs[i:i+B]
    q = " OR ".join("accession:%s" % a for a in chunk)
    url = ("https://rest.uniprot.org/uniprotkb/search?format=tsv&size=500&fields=%s&query=%s"
           % (FIELDS, urllib.parse.quote(q)))
    req = urllib.request.Request(url, headers={'User-Agent': 'research-script/1.0'})
    txt = urllib.request.urlopen(req, timeout=90).read().decode('utf-8')
    lines = txt.strip().split('\n')
    hdr = lines[0].split('\t')
    for ln in lines[1:]:
        v = ln.split('\t')
        d = dict(zip(hdr, v))
        out[d['Entry']] = d
    print("batch", i, "cum", len(out), flush=True)
    time.sleep(0.4)

missing = [a for a in accs if a not in out]
print("resolved:", len(out), "missing:", missing)
json.dump(out, open(os.path.join(SP, 'uniprot_partners.json'), 'w'), indent=0)
json.dump(skipped, open(os.path.join(SP, 'partners_no_accession.json'), 'w'), indent=1)
print("header keys:", list(next(iter(out.values())).keys()))
