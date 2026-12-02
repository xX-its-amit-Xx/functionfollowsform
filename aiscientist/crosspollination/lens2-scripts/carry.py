import csv, collections, statistics, re, sys
p=sys.argv[1]
rec=[]
with open(p,encoding='utf-8',newline='') as f:
    for r in csv.DictReader(f):
        c=r['category']
        if c not in ('Silent','Missense'): continue
        if r['n_edits']!='1': continue
        try: lfc=float(r['LFC'])
        except: continue
        ml=r['mutation_list']
        m=re.match(r'([A-Z])(\d+)([A-Z*])', ml)
        if not m: continue
        ref,pos,alt=m.group(1),m.group(2),m.group(3)
        if c=='Silent' and ref!=alt: continue
        if c=='Missense' and (ref==alt or alt=='*'): continue
        rec.append((c,ref,alt,r['gene'],r['cell_line'],r['editor'],lfc))
# centre within gene x line x editor x category
grp=collections.defaultdict(list)
for c,ref,alt,g,cl,e,l in rec: grp[(c,g,cl,e)].append(l)
mu={k:statistics.fmean(v) for k,v in grp.items()}
cen=collections.defaultdict(list)
for c,ref,alt,g,cl,e,l in rec:
    if len(grp[(c,g,cl,e)])<5: continue
    cen[(c,ref)].append(l-mu[(c,g,cl,e)])
refs=sorted({r for (c,r) in cen if len(cen[('Silent',r)] if ('Silent',r) in cen else [])>=100
             and len(cen[('Missense',r)] if ('Missense',r) in cen else [])>=100})
print('ref  n_silent  silent_centred   n_missense  missense_centred')
xs=[];ys=[]
for r in refs:
    s=statistics.fmean(cen[('Silent',r)]); m=statistics.fmean(cen[('Missense',r)])
    print(' %-3s %7d    %+.4f        %7d     %+.4f'%(r,len(cen[('Silent',r)]),s,len(cen[('Missense',r)]),m))
    xs.append(s); ys.append(m)
def spear(a,b):
    def rk(v):
        o=sorted(range(len(v)),key=lambda i:v[i]); rr=[0]*len(v)
        for j,i in enumerate(o): rr[i]=j+1
        return rr
    ra,rb=rk(a),rk(b); n=len(a)
    ma,mb=statistics.fmean(ra),statistics.fmean(rb)
    num=sum((x-ma)*(y-mb) for x,y in zip(ra,rb))
    den=(sum((x-ma)**2 for x in ra)*sum((y-mb)**2 for y in rb))**0.5
    return num/den
print('\nn reference residues compared:',len(refs))
print('Spearman rho (silent offset vs missense offset, by reference residue): %+.4f'%spear(xs,ys))
print('Pearson  r: %+.4f'%(statistics.correlation(xs,ys)))
