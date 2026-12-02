import csv, collections, statistics, re, sys
p=sys.argv[1]
rows=[]
with open(p,encoding='utf-8',newline='') as f:
    for r in csv.DictReader(f):
        if r['category']!='Silent': continue
        try: lfc=float(r['LFC'])
        except: continue
        m=re.findall(r'([A-Z])(\d+)\1', r['mutation_list'])
        if not m: continue
        rows.append((m[0][0], r['gene'], r['cell_line'], r['editor'], int(r['n_edits']), lfc))
print('silent rows with a synonymous residue call:',len(rows))

# (a) n_edits composition per residue  -> are legs 1 and 2 the same estimate?
print('\n(a) multi-edit fraction per synonymous residue (n>=100)')
by=collections.defaultdict(list)
for a,g,c,e,ne,l in rows: by[a].append(ne)
for a,v in sorted(((a,v) for a,v in by.items() if len(v)>=100), key=lambda x:-statistics.fmean([n>1 for n in x[1]])):
    print('  ',a,'n',len(v),'frac n_edits>1', round(statistics.fmean([n>1 for n in v]),4))

# (b) within gene x cell_line x editor x n_edits==1 ONLY: centre and re-rank
print('\n(b) SINGLE-EDIT silent rows only, LFC centred within gene x cell_line x editor')
sub=[r for r in rows if r[4]==1]
grp=collections.defaultdict(list)
for a,g,c,e,ne,l in sub: grp[(g,c,e)].append(l)
mean={k:statistics.fmean(v) for k,v in grp.items()}
cen=collections.defaultdict(list)
raw=collections.defaultdict(list)
genes=collections.defaultdict(set)
for a,g,c,e,ne,l in sub:
    if len(grp[(g,c,e)])<5: continue
    cen[a].append(l-mean[(g,c,e)]); raw[a].append(l); genes[a].add(g)
print('   residue   n   raw_mean  centred_mean  n_genes')
for a in sorted(cen, key=lambda x: statistics.fmean(cen[x])):
    if len(cen[a])<100: continue
    print('   %-4s %6d   %+.4f      %+.4f       %d'%(a,len(cen[a]),statistics.fmean(raw[a]),statistics.fmean(cen[a]),len(genes[a])))
