import csv, collections, statistics, sys
# ---- leg A: silent-row residue identity from mutation_list ----
import re
p=sys.argv[1]
SR=collections.defaultdict(list)
with open(p,encoding='utf-8',newline='') as f:
    for r in csv.DictReader(f):
        if r['category']!='Silent': continue
        try: lfc=float(r['LFC'])
        except: continue
        ml=r['mutation_list']
        m=re.findall(r'([A-Z])(\d+)\1', ml)   # X123X synonymous
        if m: SR[m[0][0]].append(lfc)
def ms(v): return (len(v), round(statistics.fmean(v),4), round(statistics.pstdev(v),3))
print('SILENT rows by SYNONYMOUS residue (mutation_list X#X), n>=100, sorted by mean LFC')
for a,v in sorted(((a,ms(v)) for a,v in SR.items() if len(v)>=100), key=lambda x:x[1][1]):
    print('  ',a,v)
print('  (example mutation_list values follow)')
