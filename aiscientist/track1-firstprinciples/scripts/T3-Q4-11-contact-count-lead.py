"""The one live lead: contact COUNT at the residue, with no essentiality at all."""
import csv, json, os, math, random, statistics, collections
PROJ = r"D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform"
OUT  = os.path.join(PROJ, 'aiscientist', 'track1-firstprinciples')
GL   = r"C:\Temp\ffff\curated\guide_lfc.csv"
FEAT = os.path.join(PROJ, 'features', 'interface_residues.csv')

rows = list(csv.DictReader(open(os.path.join(OUT, 'T3-Q4-propagation.csv'), newline='', encoding='utf-8')))
for r in rows:
    r['abstain'] = r['abstain'] == 'True'; r['is_test'] = r['is_proto5_test_target'] == 'True'
    r['lfc'] = float(r['lfc_mean'])
ctl = collections.defaultdict(list)
with open(GL, newline='', encoding='utf-8') as fh:
    for r in csv.DictReader(fh):
        if r['category'] == 'No Mutation':
            try: ctl[r['cell_line']].append(float(r['LFC']))
            except ValueError: pass
thr = {}
for k, v in ctl.items():
    v.sort(); thr[k] = v[max(0, int(round(0.05*len(v)))-1)]
for r in rows: r['fatal'] = r['lfc'] < thr[r['cell_line']]
dev = [r for r in rows if not r['is_test'] and not r['abstain']]

pe = list(csv.DictReader(open(os.path.join(OUT, 'T3-Q4-partner_essentiality.csv'), newline='', encoding='utf-8')))
sym_of = {(r['partner_name'], r['partner_accession']): r['partner_gene_symbol']
          for r in pe if r['partner_class'] == 'human_protein' and r['partner_gene_symbol']}
nmap = {}
for r in csv.DictReader(open(FEAT, newline='', encoding='utf-8')):
    if r['at_biological_interface'] != 'True': continue
    ns = [x.strip() for x in r['biological_partners_at_this_residue'].split(';') if x.strip()]
    ac = [x.strip() for x in r['biological_partner_accessions'].split(';') if x.strip()]
    s = [sym_of.get((p, ac[i] if i < len(ac) else '')) for i, p in enumerate(ns)]
    nmap[(r['gene'], r['position'])] = len([x for x in s if x])

def spearman(xs, ys):
    def rank(v):
        o=sorted(range(len(v)),key=lambda i:v[i]); rk=[0.0]*len(v); i=0
        while i<len(o):
            j=i
            while j+1<len(o) and v[o[j+1]]==v[o[i]]: j+=1
            for k in range(i,j+1): rk[o[k]]=(i+j)/2.0+1
            i=j+1
        return rk
    a,b=rank(xs),rank(ys); n=len(a)
    if n<3: return None
    ma,mb=statistics.fmean(a),statistics.fmean(b)
    num=sum((a[i]-ma)*(b[i]-mb) for i in range(n))
    da=math.sqrt(sum((a[i]-ma)**2 for i in range(n))); db=math.sqrt(sum((b[i]-mb)**2 for i in range(n)))
    return None if da==0 or db==0 else num/(da*db)
def mcc(tp,fp,fn,tn):
    d=math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn)); return 0.0 if d==0 else (tp*tn-fp*fn)/d
def budget_mcc(key, pop):
    tp=fp=fn=tn=0
    for (g,ln) in set((r['gene'],r['cell_line']) for r in pop):
        grp=[r for r in pop if r['gene']==g and r['cell_line']==ln]
        nf=sum(1 for r in grp if r['fatal'])
        if nf==0 or nf==len(grp): continue
        order=sorted(grp,key=lambda r:-key(r)); called=set(id(r) for r in order[:nf])
        for r in grp:
            c,f=id(r) in called, r['fatal']
            tp+=c and f; fp+=c and not f; fn+=(not c) and f; tn+=(not c) and not f
    return mcc(tp,fp,fn,tn),(tp,fp,fn,tn)

cnt = {id(r): float(nmap.get((r['gene'], str(r['position'])), 0)) for r in dev}
gm = collections.defaultdict(list)
for r in dev: gm[(r['gene'], r['cell_line'])].append(cnt[id(r)])
g = {k: statistics.fmean(v) for k, v in gm.items()}
for r in dev: r['ncen'] = cnt[id(r)] - g[(r['gene'], r['cell_line'])]
rho = spearman([r['ncen'] for r in dev], [r['lfc'] for r in dev])
m, cm = budget_mcc(lambda r: r['ncen'], dev)
print("LEAD: gene-line-centred COUNT of named human partners at the residue")
print("   within-gene spearman vs LFC: %+.4f on n=%d (negative is the useful sign)" % (rho, len(dev)))
print("   within-pair fixed-budget MCC: %+.4f  (tp,fp,fn,tn)=%s" % (m, cm))
rnd = random.Random(20261202)
nulls = []
for _ in range(500):
    for r in dev: r['_r'] = rnd.random()
    nulls.append(budget_mcc(lambda r: r['_r'], dev)[0])
nulls.sort()
print("   random-ranking MCC null: mean %+.4f  2.5%% %+.4f  97.5%% %+.4f ; real at percentile %.3f"
      % (statistics.fmean(nulls), nulls[12], nulls[487], sum(1 for a in nulls if a <= m)/500.0))
# position-shuffle null for the correlation: shuffle the count within each (gene,line)
nulls2 = []
byk = collections.defaultdict(list)
for r in dev: byk[(r['gene'], r['cell_line'])].append(r)
for _ in range(500):
    xs, ys = [], []
    for k, grp in byk.items():
        vals = [cnt[id(r)] for r in grp]; rnd.shuffle(vals)
        mu = statistics.fmean(vals)
        for i, r in enumerate(grp):
            xs.append(vals[i] - mu); ys.append(r['lfc'])
    v = spearman(xs, ys)
    if v is not None: nulls2.append(v)
nulls2.sort()
print("   within-pair SHUFFLE null for the correlation: mean %+.4f  2.5%% %+.4f  97.5%% %+.4f ; real at percentile %.3f"
      % (statistics.fmean(nulls2), nulls2[12], nulls2[487], sum(1 for a in nulls2 if a <= rho)/len(nulls2)))
# top/bottom half fatal rate
hi=lo=hif=lof=0
for k, grp in byk.items():
    s=sorted(grp,key=lambda r:-r['ncen']); h=s[:len(s)//2]; l=s[len(s)//2:]
    hi+=len(h); lo+=len(l); hif+=sum(1 for r in h if r['fatal']); lof+=sum(1 for r in l if r['fatal'])
print("   fatal rate: top half %d/%d = %.4f ; bottom half %d/%d = %.4f ; ratio %.3f"
      % (hif,hi,hif/hi,lof,lo,lof/lo,(hif/hi)/(lof/lo)))
json.dump({'lead_centred_partner_count': {'spearman': round(rho,4), 'n': len(dev),
           'fixed_budget_mcc': round(m,4), 'confusion_tp_fp_fn_tn': cm,
           'random_mcc_null_mean': round(statistics.fmean(nulls),4),
           'random_mcc_null_p2.5': round(nulls[12],4), 'random_mcc_null_p97.5': round(nulls[487],4),
           'mcc_percentile_in_null': round(sum(1 for a in nulls if a <= m)/500.0,3),
           'shuffle_rho_null_mean': round(statistics.fmean(nulls2),4),
           'shuffle_rho_null_p2.5': round(nulls2[12],4), 'shuffle_rho_null_p97.5': round(nulls2[487],4),
           'rho_percentile_in_shuffle_null': round(sum(1 for a in nulls2 if a <= rho)/len(nulls2),3),
           'fatal_rate_top_half': round(hif/hi,4), 'n_fatal_top_half': hif, 'n_top_half': hi,
           'fatal_rate_bottom_half': round(lof/lo,4), 'n_fatal_bottom_half': lof, 'n_bottom_half': lo}},
          open(os.path.join(OUT, 'T3-Q4-tests-lead.json'), 'w'), indent=1)
print("WROTE T3-Q4-tests-lead.json")
