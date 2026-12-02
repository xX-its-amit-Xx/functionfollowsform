"""T3-Q4: (i) a SECOND measure for the negative, (ii) robustness variants, (iii) the cost of widening."""
import csv, json, os, math, random, statistics, collections

PROJ = r"D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform"
SP   = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
OUT  = os.path.join(PROJ, 'aiscientist', 'track1-firstprinciples')
GL   = r"C:\Temp\ffff\curated\guide_lfc.csv"
LINES = ['HAP1', 'MELJUSO', 'OVCAR8', 'HA1E', 'A375']

rows = list(csv.DictReader(open(os.path.join(OUT, 'T3-Q4-propagation.csv'), newline='', encoding='utf-8')))
for r in rows:
    r['abstain'] = r['abstain'] == 'True'
    r['is_test'] = r['is_proto5_test_target'] == 'True'
    r['lfc'] = float(r['lfc_mean']); r['plen'] = int(r['protein_length'] or 0)
    r['smgm'] = float(r['score_minus_gene_mean']) if r['score_minus_gene_mean'] else None
    r['score'] = float(r['propagation_score']) if r['propagation_score'] else None

ctl = collections.defaultdict(list)
with open(GL, newline='', encoding='utf-8') as fh:
    for r in csv.DictReader(fh):
        if r['category'] == 'No Mutation':
            try: ctl[r['cell_line']].append(float(r['LFC']))
            except ValueError: pass
thr = {}
for k, v in ctl.items():
    v.sort(); thr[k] = v[max(0, int(round(0.05*len(v)))-1)]
for r in rows:
    r['fatal'] = r['lfc'] < thr[r['cell_line']]

dev = [r for r in rows if not r['is_test'] and not r['abstain']]
res = {}

def mcc(tp, fp, fn, tn):
    d = math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
    return 0.0 if d == 0 else (tp*tn - fp*fn)/d

# ---------- (i) SECOND MEASURE: within-(gene,line) fixed-budget MCC, pooled confusion matrix
def budget_mcc(key, population):
    tp = fp = fn = tn = 0
    for (g, ln), s in collections.Counter((r['gene'], r['cell_line']) for r in population).items():
        grp = [r for r in population if r['gene'] == g and r['cell_line'] == ln]
        nf = sum(1 for r in grp if r['fatal'])
        if nf == 0 or nf == len(grp):
            continue                             # undefined budget in this pair
        order = sorted(grp, key=lambda r: -key(r))   # highest score called fatal first
        called = set(id(r) for r in order[:nf])
        for r in grp:
            c, f = id(r) in called, r['fatal']
            tp += c and f; fp += c and not f; fn += (not c) and f; tn += (not c) and not f
    return {'tp': tp, 'fp': fp, 'fn': fn, 'tn': tn, 'mcc': round(mcc(tp, fp, fn, tn), 4),
            'n': tp+fp+fn+tn}

real = budget_mcc(lambda r: r['smgm'], dev)
rnd = random.Random(20261202)
nulls = []
for _ in range(500):
    for r in dev:
        r['_rand'] = rnd.random()
    nulls.append(budget_mcc(lambda r: r['_rand'], dev)['mcc'])
nulls.sort()
res['second_measure_fixed_budget_within_pair_MCC'] = real
res['second_measure_random_null'] = {'n_perm': 500, 'mean': round(statistics.fmean(nulls), 4),
                                     'sd': round(statistics.stdev(nulls), 4),
                                     'p2.5': nulls[int(0.025*500)], 'p97.5': nulls[int(0.975*500)]}
res['second_measure_real_percentile_in_null'] = round(sum(1 for a in nulls if a <= real['mcc'])/500.0, 3)
print("SECOND MEASURE  within-(gene,cell_line) fixed-budget MCC of score_minus_gene_mean")
print("   real:", real)
print("   random-ranking null (500 perms): mean %.4f sd %.4f  2.5%% %.4f  97.5%% %.4f ; real at percentile %.3f"
      % (res['second_measure_random_null']['mean'], res['second_measure_random_null']['sd'],
         res['second_measure_random_null']['p2.5'], res['second_measure_random_null']['p97.5'],
         res['second_measure_real_percentile_in_null']))

# THIRD measure: fatal rate in the top vs bottom half of score_minus_gene_mean, within (gene,line)
hi = lo = hif = lof = 0
for (g, ln), _ in collections.Counter((r['gene'], r['cell_line']) for r in dev).items():
    grp = sorted([r for r in dev if r['gene'] == g and r['cell_line'] == ln], key=lambda r: -r['smgm'])
    h = grp[:len(grp)//2]; l = grp[len(grp)//2:]
    hi += len(h); lo += len(l); hif += sum(1 for r in h if r['fatal']); lof += sum(1 for r in l if r['fatal'])
res['third_measure_top_vs_bottom_half'] = {
    'n_top': hi, 'n_fatal_top': hif, 'fatal_rate_top': round(hif/max(1, hi), 4),
    'n_bottom': lo, 'n_fatal_bottom': lof, 'fatal_rate_bottom': round(lof/max(1, lo), 4),
    'enrichment_top_over_bottom': round((hif/max(1, hi))/max(1e-9, lof/max(1, lo)), 4)}
print("THIRD MEASURE  fatal rate, top vs bottom half of score_minus_gene_mean within (gene,line):",
      res['third_measure_top_vs_bottom_half'])

# ---------- (ii) ROBUSTNESS: mean-over-partners instead of max; DepMap-only instead of ours-preferred
pe = list(csv.DictReader(open(os.path.join(OUT, 'T3-Q4-partner_essentiality.csv'), newline='', encoding='utf-8')))
sym_of, depv_ours, depv_dm = {}, {}, {}
for r in pe:
    if r['partner_class'] != 'human_protein' or not r['partner_gene_symbol']:
        continue
    sym = r['partner_gene_symbol']
    sym_of[(r['partner_name'], r['partner_accession'])] = sym
    a, b = {}, {}
    for ln in LINES:
        if r['depmap_gene_effect_' + ln] != '':
            b[ln] = max(0.0, -float(r['depmap_gene_effect_' + ln]))
        if r['partner_in_our_47_gene_panel'] == 'True' and r['ourscreen_gene_effect_' + ln] != '':
            a[ln] = max(0.0, -float(r['ourscreen_gene_effect_' + ln]))
        elif r['depmap_gene_effect_' + ln] != '':
            a[ln] = b[ln]
    if a: depv_ours.setdefault(sym, a)
    if b: depv_dm.setdefault(sym, b)

ANN = os.path.join(PROJ, 'features', 'residue_annotation.csv')
FEAT = os.path.join(PROJ, 'features', 'interface_residues.csv')
res_partners = {}
for r in csv.DictReader(open(FEAT, newline='', encoding='utf-8')):
    if r['at_biological_interface'] != 'True': continue
    ns = [x.strip() for x in r['biological_partners_at_this_residue'].split(';') if x.strip()]
    ac = [x.strip() for x in r['biological_partner_accessions'].split(';') if x.strip()]
    s = [sym_of.get((p, ac[i] if i < len(ac) else '')) for i, p in enumerate(ns)]
    s = [x for x in s if x]
    if s: res_partners[(r['gene'], r['position'])] = s

def spearman(xs, ys):
    def rank(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); rk=[0.0]*len(v); i=0
        while i < len(o):
            j=i
            while j+1 < len(o) and v[o[j+1]] == v[o[i]]: j+=1
            for k in range(i, j+1): rk[o[k]] = (i+j)/2.0+1
            i=j+1
        return rk
    a,b = rank(xs), rank(ys); n=len(a)
    if n<3: return None
    ma,mb = statistics.fmean(a), statistics.fmean(b)
    num = sum((a[i]-ma)*(b[i]-mb) for i in range(n))
    da = math.sqrt(sum((a[i]-ma)**2 for i in range(n))); db = math.sqrt(sum((b[i]-mb)**2 for i in range(n)))
    return None if da==0 or db==0 else num/(da*db)

def variant(mapping, agg):
    sc = {}
    for r in dev:
        syms = res_partners.get((r['gene'], str(r['position'])), [])
        v = [mapping[s][r['cell_line']] for s in syms if s in mapping and r['cell_line'] in mapping[s]]
        if v: sc[id(r)] = agg(v)
    gm = collections.defaultdict(list)
    for r in dev:
        if id(r) in sc: gm[(r['gene'], r['cell_line'])].append(sc[id(r)])
    g = {k: statistics.fmean(v) for k, v in gm.items()}
    xs = [sc[id(r)] - g[(r['gene'], r['cell_line'])] for r in dev if id(r) in sc]
    ys = [r['lfc'] for r in dev if id(r) in sc]
    return round(spearman(xs, ys), 4), len(xs)

res['robustness'] = {
    'max_over_partners__ours_preferred': variant(depv_ours, max),
    'mean_over_partners__ours_preferred': variant(depv_ours, statistics.fmean),
    'max_over_partners__DepMap_only': variant(depv_dm, max),
    'mean_over_partners__DepMap_only': variant(depv_dm, statistics.fmean),
    'n_partners_at_residue_only__no_essentiality': None,
}
cnt = {}
for r in dev:
    cnt[id(r)] = float(len(res_partners.get((r['gene'], str(r['position'])), [])))
gm = collections.defaultdict(list)
for r in dev: gm[(r['gene'], r['cell_line'])].append(cnt[id(r)])
g = {k: statistics.fmean(v) for k, v in gm.items()}
res['robustness']['n_partners_at_residue_only__no_essentiality'] = (
    round(spearman([cnt[id(r)]-g[(r['gene'], r['cell_line'])] for r in dev], [r['lfc'] for r in dev]), 4), len(dev))
print("\nROBUSTNESS (within-gene spearman of the centred score vs LFC; fatal = LOW LFC so a useful score is NEGATIVE):")
for k, v in res['robustness'].items():
    print("   %-45s %s" % (k, v))

# ---------- (iii) THE COST OF WIDENING: domain-level assignment
dom = {}
for r in csv.DictReader(open(ANN, newline='', encoding='utf-8')):
    ds = []
    ts = (r['uniprot_feature_types'] or '').split(';')
    if 'Domain' in ts:
        for part in (r['uniprot_feature_descriptions'] or '').split(' | '):
            if part.startswith('Domain:'):
                ds.append(part[len('Domain:'):].strip())
    if ds: dom[(r['gene'], r['position'])] = ds
print("\nWIDENING OPTION: domain-level assignment")
print("   residues with >=1 UniProt Domain annotation:", len(dom))
# partners observed anywhere inside each (gene, domain)
dompart = collections.defaultdict(set)
for (g, pos), syms in res_partners.items():
    for d in dom.get((g, pos), []):
        dompart[(g, d)].update(syms)
print("   (gene,domain) buckets that inherit >=1 named human partner:", len(dompart))
wide_rows = [r for r in rows if not r['is_test']]
reach_wide = 0
scw = {}
for r in wide_rows:
    syms = set(res_partners.get((r['gene'], str(r['position'])), []))
    for d in dom.get((r['gene'], str(r['position'])), []):
        syms |= dompart.get((r['gene'], d), set())
    v = [depv_ours[s][r['cell_line']] for s in syms if s in depv_ours and r['cell_line'] in depv_ours[s]]
    if v:
        scw[id(r)] = max(v); reach_wide += 1
print("   coverage: residue-level %d/%d (%.1f%%)  ->  domain-level %d/%d (%.1f%%)"
      % (len(dev), len(wide_rows), 100.0*len(dev)/len(wide_rows), reach_wide, len(wide_rows), 100.0*reach_wide/len(wide_rows)))
sd_res, sd_wide = [], []
for (g, ln) in set((r['gene'], r['cell_line']) for r in wide_rows):
    a = [r['score'] for r in dev if r['gene'] == g and r['cell_line'] == ln]
    b = [scw[id(r)] for r in wide_rows if id(r) in scw and r['gene'] == g and r['cell_line'] == ln]
    if len(a) >= 3: sd_res.append(statistics.pstdev(a))
    if len(b) >= 3: sd_wide.append(statistics.pstdev(b))
gmw = collections.defaultdict(list)
for r in wide_rows:
    if id(r) in scw: gmw[(r['gene'], r['cell_line'])].append(scw[id(r)])
gw = {k: statistics.fmean(v) for k, v in gmw.items()}
xw = [scw[id(r)] - gw[(r['gene'], r['cell_line'])] for r in wide_rows if id(r) in scw]
yw = [r['lfc'] for r in wide_rows if id(r) in scw]
nflat = sum(1 for s in sd_wide if s < 1e-9)
res['widening_domain_level'] = {
    'coverage_residue_level_rows': len(dev), 'coverage_domain_level_rows': reach_wide,
    'coverage_denominator_rows': len(wide_rows),
    'mean_within_gene_line_SD_residue_level': round(statistics.fmean(sd_res), 5) if sd_res else None,
    'mean_within_gene_line_SD_domain_level': round(statistics.fmean(sd_wide), 5) if sd_wide else None,
    'n_gene_line_groups_with_SD_zero_domain_level': nflat,
    'n_gene_line_groups_measured_domain_level': len(sd_wide),
    'within_gene_spearman_domain_level_vs_lfc': round(spearman(xw, yw), 4) if len(xw) > 3 else None,
    'n_domain_level': len(xw)}
print("   mean within-(gene,line) SD of the score: residue-level %s  ->  domain-level %s"
      % (res['widening_domain_level']['mean_within_gene_line_SD_residue_level'],
         res['widening_domain_level']['mean_within_gene_line_SD_domain_level']))
print("   (gene,line) groups where the WIDENED score is CONSTANT (SD=0): %d of %d" % (nflat, len(sd_wide)))
print("   within-gene spearman of the WIDENED centred score vs LFC: %s on n=%d"
      % (res['widening_domain_level']['within_gene_spearman_domain_level_vs_lfc'], len(xw)))

json.dump(res, open(os.path.join(OUT, 'T3-Q4-tests-second.json'), 'w'), indent=1)
print("\nWROTE T3-Q4-tests-second.json")
