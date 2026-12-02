import csv, collections, statistics, re, sys
EX={'BRCA1','HNRNPU','MED12'}
ann={}
for r in csv.DictReader(open(sys.argv[2],encoding='utf-8',newline='')):
    try: ann[(r['gene'],r['position'])]=(float(r['rsa']),float(r['plddt']))
    except: pass
rec=[]
for r in csv.DictReader(open(sys.argv[1],encoding='utf-8',newline='')):
    c=r['category']
    if c not in ('Silent','Missense') or r['n_edits']!='1': continue
    m=re.match(r'([A-Z])(\d+)([A-Z*])', r['mutation_list'])
    if not m: continue
    ref,pos,alt=m.group(1),m.group(2),m.group(3)
    if c=='Silent' and ref!=alt: continue
    if c=='Missense' and (ref==alt or alt=='*'): continue
    try: lfc=float(r['LFC'])
    except: continue
    rec.append((c,r['gene'],r['cell_line'],r['editor'],pos,ref,lfc))
for tag,keep in (('PANEL (47 genes)',lambda g:True),('PROTO5 GENES REMOVED',lambda g:g not in EX)):
    sub=[x for x in rec if keep(x[1])]
    grp=collections.defaultdict(list)
    for c,g,cl,e,pos,ref,l in sub: grp[(c,g,cl,e)].append(l)
    mu={k:statistics.fmean(v) for k,v in grp.items()}
    print('===',tag,'===')
    # M2: silent by synonymous residue
    cen=collections.defaultdict(list)
    for c,g,cl,e,pos,ref,l in sub:
        if c=='Silent' and len(grp[(c,g,cl,e)])>=5: cen[ref].append(l-mu[(c,g,cl,e)])
    ok={a:statistics.fmean(v) for a,v in cen.items() if len(v)>=100}
    lo=min(ok,key=ok.get); hi=max(ok,key=ok.get)
    print(' M2 silent centred spread: %s %+.4f (n=%d) .. %s %+.4f (n=%d)  spread %.4f over %d classes'
          %(lo,ok[lo],len(cen[lo]),hi,ok[hi],len(cen[hi]),ok[hi]-ok[lo],len(ok)))
    # M5: burial contrast
    for cat in ('Silent','Missense'):
        for floor in (0,70):
            v=[(ann[(g,pos)][0], l-mu[(c,g,cl,e)]) for c,g,cl,e,pos,ref,l in sub
               if c==cat and (g,pos) in ann and ann[(g,pos)][1]>=floor and len(grp[(c,g,cl,e)])>=5]
            if len(v)<50: continue
            b=[y for x,y in v if x<0.25]; x_=[y for x,y in v if x>=0.25]
            print('  M5 %-8s pLDDT>=%2d n=%5d  buried %+.4f (n=%4d) exposed %+.4f (n=%4d)  diff %+.4f'
                  %(cat,floor,len(v),statistics.fmean(b),len(b),statistics.fmean(x_),len(x_),
                    statistics.fmean(b)-statistics.fmean(x_)))
