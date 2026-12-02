import csv, collections, statistics, re, sys
ann={}
for r in csv.DictReader(open(sys.argv[2],encoding='utf-8',newline='')):
    try: rsa=float(r['rsa']); pl=float(r['plddt'])
    except: continue
    ann[(r['gene'],r['position'])]=(rsa,pl)
print('annotation rows with rsa+plddt:',len(ann))
rec=[]
for r in csv.DictReader(open(sys.argv[1],encoding='utf-8',newline='')):
    c=r['category']
    if c not in ('Silent','Missense') or r['n_edits']!='1': continue
    m=re.match(r'([A-Z])(\d+)([A-Z*])', r['mutation_list'])
    if not m: continue
    ref,pos,alt=m.group(1),m.group(2),m.group(3)
    if c=='Silent' and ref!=alt: continue
    if c=='Missense' and (ref==alt or alt=='*'): continue
    k=(r['gene'],pos)
    if k not in ann: continue
    try: lfc=float(r['LFC'])
    except: continue
    rsa,pl=ann[k]
    rec.append((c,r['gene'],r['cell_line'],r['editor'],rsa,pl,lfc,ref))
print('joined rows:',collections.Counter(x[0] for x in rec))
grp=collections.defaultdict(list)
for c,g,cl,e,rsa,pl,l,ref in rec: grp[(c,g,cl,e)].append(l)
mu={k:statistics.fmean(v) for k,v in grp.items()}
for cat in ('Silent','Missense'):
    for floor,lab in ((0,'all pLDDT'),(70,'pLDDT>=70')):
        sub=[(rsa,l-mu[(c,g,cl,e)]) for c,g,cl,e,rsa,pl,l,ref in rec
             if c==cat and pl>=floor and len(grp[(c,g,cl,e)])>=5]
        if len(sub)<50: print(cat,lab,'n too small',len(sub)); continue
        bur=[y for x,y in sub if x<0.25]; exp=[y for x,y in sub if x>=0.25]
        rho=statistics.correlation([x for x,y in sub],[y for x,y in sub])
        print('%-9s %-10s n=%5d  buried(RSA<0.25) n=%4d mean %+.4f | exposed n=%4d mean %+.4f | diff %+.4f | Pearson(rsa,lfc) %+.4f'
              %(cat,lab,len(sub),len(bur),statistics.fmean(bur),len(exp),statistics.fmean(exp),
                statistics.fmean(bur)-statistics.fmean(exp),rho))
