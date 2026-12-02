import csv, json, os, re, urllib.request, urllib.parse, collections
SP = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
FEAT = r"D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\features\interface_residues.csv"

# every (name, accession) pair that actually occurs
iface = list(csv.DictReader(open(FEAT, newline='', encoding='utf-8')))
accs = set()
for r in iface:
    if r['at_biological_interface'] != 'True':
        continue
    for a in [x.strip() for x in r['biological_partner_accessions'].split(';') if x.strip()]:
        accs.add(a)
UP_RE = r'[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}'
accs = {a for a in accs if re.fullmatch(UP_RE, a)}
up = json.load(open(os.path.join(SP, 'uniprot_partners.json'), encoding='utf-8'))
need = sorted(accs - set(up))
print("extra accessions to fetch:", need)
if need:
    FIELDS = "accession,id,gene_primary,organism_id,organism_name,protein_name,xref_ensembl"
    q = " OR ".join("accession:%s" % a for a in need)
    url = ("https://rest.uniprot.org/uniprotkb/search?format=tsv&size=500&fields=%s&query=%s"
           % (FIELDS, urllib.parse.quote(q)))
    req = urllib.request.Request(url, headers={'User-Agent': 'research-script/1.0'})
    lines = urllib.request.urlopen(req, timeout=90).read().decode('utf-8').strip().split('\n')
    hdr = lines[0].split('\t')
    for ln in lines[1:]:
        d = dict(zip(hdr, ln.split('\t')))
        up[d['Entry']] = d
        print("  ", d['Entry'], d['Gene Names (primary)'], d['Organism (ID)'], d['Organism'].split(' (')[0])
    json.dump(up, open(os.path.join(SP, 'uniprot_partners.json'), 'w'), indent=0)
print("uniprot cache now:", len(up))
newhuman = [a for a in need if up.get(a, {}).get('Organism (ID)') == '9606']
print("new HUMAN accessions:", [(a, up[a]['Gene Names (primary)']) for a in newhuman])
