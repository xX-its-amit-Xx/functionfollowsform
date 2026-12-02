import csv, collections, statistics, sys
p=sys.argv[1]
S=collections.defaultdict(list)   # (n_edits) -> LFC  for silent
SR=collections.defaultdict(list)  # (first_edit_ref) -> LFC for silent
M=collections.defaultdict(list)
cats=collections.Counter()
nedits_by_cat=collections.defaultdict(collections.Counter)
with open(p,encoding='utf-8',newline='') as f:
    for r in csv.DictReader(f):
        c=r['category']; cats[c]+=1
        try: lfc=float(r['LFC'])
        except: continue
        ne=r['n_edits']
        nedits_by_cat[c][ne]+=1
        if c=='Silent':
            S[ne].append(lfc)
            if r['first_edit_ref']: SR[r['first_edit_ref']].append(lfc)
        elif c=='Missense':
            M[ne].append(lfc)
def ms(v): return (len(v), round(statistics.fmean(v),4), round(statistics.pstdev(v),3))
print('categories:',dict(cats))
print()
print('SILENT rows: mean LFC by n_edits  (n, mean, sd)')
for k in sorted(S,key=lambda x:int(x)): print('  n_edits',k, ms(S[k]))
print()
print('MISSENSE rows: mean LFC by n_edits')
for k in sorted(M,key=lambda x:int(x)): print('  n_edits',k, ms(M[k]))
print()
print('SILENT rows: mean LFC by first_edit_ref residue (>=60 rows), sorted')
out=[(a,ms(v)) for a,v in SR.items() if len(v)>=60]
for a,v in sorted(out,key=lambda x:x[1][1]): print('  ',a,v)
print()
print('n_edits distribution by category:',{c:dict(sorted(d.items())) for c,d in nedits_by_cat.items()})
