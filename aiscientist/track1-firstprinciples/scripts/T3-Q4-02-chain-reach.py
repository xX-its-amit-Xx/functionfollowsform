import csv, json, os, collections, statistics

FEAT = r"D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\features\interface_residues.csv"
GL   = r"C:\Temp\ffff\curated\guide_lfc.csv"

rows = list(csv.DictReader(open(FEAT, newline='', encoding='utf-8')))
iface = {}
for r in rows:
    iface[(r['gene'], r['position'])] = r

# --- guide_lfc: variant-level missense rows
hdr = None
agg = collections.defaultdict(list)   # (gene,pos,ref,alt,cell_line) -> [(LFC, n_edits)]
cats = collections.Counter()
with open(GL, newline='', encoding='utf-8') as fh:
    rd = csv.DictReader(fh)
    hdr = rd.fieldnames
    for r in rd:
        cats[r['category']] += 1
        if r['category'] != 'Missense':
            continue
        try:
            lfc = float(r['LFC'])
        except Exception:
            continue
        k = (r['gene'], r['first_edit_pos'], r['first_edit_ref'], r['first_edit_alt'], r['cell_line'])
        agg[k].append((lfc, int(r['n_edits'] or 0), r['editor'], r['guide_id']))
print("guide_lfc columns:", hdr)
print("categories:", cats)
print("distinct missense (gene,pos,ref,alt,cell_line):", len(agg))

lines = collections.Counter(k[4] for k in agg)
print("cell lines:", lines)

# how many land on a biological interface position
on_iface = 0
on_iface_named = 0
named_partner_rows = collections.Counter()
genes_reached = collections.Counter()
for k in agg:
    g, pos = k[0], k[1]
    r = iface.get((g, pos))
    if r and r['at_biological_interface'] == 'True':
        on_iface += 1
        ps = [x.strip() for x in r['biological_partners_at_this_residue'].split(';') if x.strip()]
        named = [p for p in ps if p not in ('Other', 'RNA', 'DNA')]
        if named:
            on_iface_named += 1
            genes_reached[g] += 1
print("missense variant-line rows on a biological interface position:", on_iface)
print("  ... with >=1 partner that is not Other/RNA/DNA:", on_iface_named)
print("  genes reached:", sorted(genes_reached.items(), key=lambda x: -x[1]))

# unique (gene,pos,ref,alt) ignoring cell line
uniq = set((k[0], k[1], k[2], k[3]) for k in agg)
uniq_if = set((k[0], k[1], k[2], k[3]) for k in agg
              if iface.get((k[0], k[1]), {}).get('at_biological_interface') == 'True')
print("distinct missense substitutions:", len(uniq), " on interface:", len(uniq_if))

# positions-level
pos_all = set((k[0], k[1]) for k in agg)
pos_if = set(p for p in pos_all if iface.get(p, {}).get('at_biological_interface') == 'True')
print("distinct missense positions:", len(pos_all), " on interface:", len(pos_if))

out = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
json.dump({str(k): v for k, v in list(agg.items())}, open(os.path.join(out, 'agg_missense.json'), 'w'))
print("wrote agg_missense.json")
