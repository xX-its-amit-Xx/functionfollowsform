import csv, json, os, re, collections
SP = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
up = json.load(open(os.path.join(SP, 'uniprot_partners.json'), encoding='utf-8'))
pt = list(csv.DictReader(open(os.path.join(SP, 'partners.csv'), newline='', encoding='utf-8')))
mention = {r['accession']: int(r['n_residue_mentions']) for r in pt}
name = {r['accession']: r['partner'] for r in pt}

org = collections.Counter()
for a, d in up.items():
    org[(d['Organism (ID)'], d['Organism'].split(' (')[0])] += 1
print("organisms:")
for k, v in org.most_common():
    print("  ", k, v)

human = {a: d for a, d in up.items() if d['Organism (ID)'] == '9606'}
nonhuman = {a: d for a, d in up.items() if d['Organism (ID)'] != '9606'}
print("human partners:", len(human), " non-human:", len(nonhuman))
print("residue-mentions carried by non-human partners:", sum(mention.get(a, 0) for a in nonhuman))
print("residue-mentions carried by human partners:", sum(mention.get(a, 0) for a in human))
print("\nNON-HUMAN partner list (name, acc, organism, mentions):")
for a, d in sorted(nonhuman.items(), key=lambda x: -mention.get(x[0], 0)):
    print("  %-55s %-12s %-30s %s" % (name.get(a, '?')[:55], a, d['Organism'].split(' (')[0][:30], mention.get(a, 0)))

def ensg(d):
    m = re.findall(r'(ENSG\d+)', d.get('Ensembl', '') or '')
    return m[0] if m else ''

rowsout = []
for a, d in human.items():
    rowsout.append({'partner_name': name.get(a, ''), 'accession': a,
                    'gene_symbol': d['Gene Names (primary)'],
                    'ensembl_gene': ensg(d),
                    'n_residue_mentions': mention.get(a, 0)})
no_ensg = [r for r in rowsout if not r['ensembl_gene']]
print("\nhuman partners with no ENSG in UniProt xref:", len(no_ensg))
for r in no_ensg:
    print("   ", r['partner_name'], r['accession'], r['gene_symbol'])
syms = sorted(set(r['gene_symbol'] for r in rowsout if r['gene_symbol']))
print("\ndistinct human gene symbols:", len(syms))
with open(os.path.join(SP, 'partner_human.csv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=['partner_name', 'accession', 'gene_symbol', 'ensembl_gene', 'n_residue_mentions'])
    w.writeheader()
    for r in sorted(rowsout, key=lambda x: -x['n_residue_mentions']):
        w.writerow(r)
with open(os.path.join(SP, 'partner_nonhuman.csv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh)
    w.writerow(['partner_name', 'accession', 'organism', 'organism_taxid', 'n_residue_mentions'])
    for a, d in sorted(nonhuman.items(), key=lambda x: -mention.get(x[0], 0)):
        w.writerow([name.get(a, ''), a, d['Organism'], d['Organism (ID)'], mention.get(a, 0)])
print("wrote partner_human.csv, partner_nonhuman.csv")
