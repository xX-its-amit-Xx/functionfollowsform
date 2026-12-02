import csv, json, os, sys, collections

FEAT = r"D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\features\interface_residues.csv"
GL   = r"C:\Temp\ffff\curated\guide_lfc.csv"
PG   = r"C:\Temp\ffff\curated\per_gene_summary.csv"

# ---- 1. interface residues: partner inventory
rows = list(csv.DictReader(open(FEAT, newline='', encoding='utf-8')))
print("interface_residues.csv rows:", len(rows))
bio = [r for r in rows if r['at_biological_interface'] == 'True']
print("at_biological_interface True:", len(bio))
partners = collections.Counter()
pacc = {}
for r in bio:
    ps = [x.strip() for x in r['biological_partners_at_this_residue'].split(';') if x.strip()]
    accs = [x.strip() for x in r['biological_partner_accessions'].split(';') if x.strip()]
    for i, p in enumerate(ps):
        partners[p] += 1
        if i < len(accs):
            pacc.setdefault(p, accs[i])
print("distinct biological partners:", len(partners))
print("top 25:", partners.most_common(25))
# genes with >=1
g = collections.Counter(r['gene'] for r in bio)
print("genes with >=1 bio interface residue:", len(g))
print("per-gene counts:", sorted(g.items(), key=lambda x: -x[1]))

# panel genes
panel = [l.split(',')[0] for l in open(PG).read().splitlines()[1:] if l.strip()]
print("panel n:", len(panel), panel)

out = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
with open(os.path.join(out, 'partners.csv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh)
    w.writerow(['partner', 'accession', 'n_residue_mentions'])
    for p, n in partners.most_common():
        w.writerow([p, pacc.get(p, ''), n])
print("wrote partners.csv")
