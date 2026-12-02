"""T3-Q4 prespecified tests. Panel MINUS the three ffff-proto5 targets. proto5 is never scored."""
import csv, json, os, math, random, statistics, collections

PROJ = r"D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform"
SP   = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
GL   = r"C:\Temp\ffff\curated\guide_lfc.csv"
LINES = ['HAP1', 'MELJUSO', 'OVCAR8', 'HA1E', 'A375']
CONTROL_PERCENTILE = 5.0

rows = list(csv.DictReader(open(os.path.join(PROJ, 'aiscientist', 'track1-firstprinciples',
                                             'T3-Q4-propagation.csv'), newline='', encoding='utf-8')))
for r in rows:
    r['abstain'] = r['abstain'] == 'True'
    r['is_test'] = r['is_proto5_test_target'] == 'True'
    r['lfc'] = float(r['lfc_mean'])
    r['plen'] = int(r['protein_length']) if r['protein_length'] else 0
    r['smgm'] = float(r['score_minus_gene_mean']) if r['score_minus_gene_mean'] else None
    r['score'] = float(r['propagation_score']) if r['propagation_score'] else None

# ---- fatal threshold, exactly as features/baseline.py: 5th pct of non-targeting controls per (editor, line)
ctl = collections.defaultdict(list)
with open(GL, newline='', encoding='utf-8') as fh:
    for r in csv.DictReader(fh):
        if r['category'] != 'No Mutation':
            continue
        try:
            ctl[r['cell_line']].append(float(r['LFC']))
        except ValueError:
            pass
thr = {}
for k, v in ctl.items():
    v.sort()
    idx = max(0, min(len(v) - 1, int(round(CONTROL_PERCENTILE / 100.0 * len(v))) - 1))
    thr[k] = v[idx]
print("fatal threshold (5th pct of non-targeting controls, pooled over editors) per line:")
for k in LINES:
    print("   %-8s %.4f  (n_control_guides=%d)" % (k, thr[k], len(ctl[k])))
for r in rows:
    r['fatal'] = r['lfc'] < thr[r['cell_line']]

def spearman(xs, ys):
    def rank(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); rk = [0.0] * len(v); i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                rk[o[k]] = avg
            i = j + 1
        return rk
    a, b = rank(xs), rank(ys)
    n = len(a)
    if n < 3: return None
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    num = sum((a[i]-ma)*(b[i]-mb) for i in range(n))
    da = math.sqrt(sum((a[i]-ma)**2 for i in range(n))); db = math.sqrt(sum((b[i]-mb)**2 for i in range(n)))
    return None if da == 0 or db == 0 else num/(da*db)

def partial_spearman(x, y, z):
    """Spearman partial correlation of x,y controlling z (rank-linear residualisation)."""
    rxy, rxz, ryz = spearman(x, y), spearman(x, z), spearman(y, z)
    if None in (rxy, rxz, ryz): return None
    den = math.sqrt((1 - rxz**2) * (1 - ryz**2))
    return None if den == 0 else (rxy - rxz*ryz)/den

dev = [r for r in rows if not r['is_test']]
tst = [r for r in rows if r['is_test']]
reach_dev = [r for r in dev if not r['abstain']]
reach_tst = [r for r in tst if not r['abstain']]
print("\nrows: total %d | dev(panel minus proto5 targets) %d | proto5 targets %d" % (len(rows), len(dev), len(tst)))
print("reached: dev %d (%.1f%%) | proto5 targets %d (%.1f%%)"
      % (len(reach_dev), 100.0*len(reach_dev)/len(dev), len(reach_tst), 100.0*len(reach_tst)/max(1, len(tst))))
print("reached rows by gene (dev):", collections.Counter(r['gene'] for r in reach_dev).most_common())
print("reached rows by gene (proto5 targets):", collections.Counter(r['gene'] for r in reach_tst).most_common())

res = {'fatal_thresholds': {k: round(thr[k], 5) for k in LINES},
       'n_rows_total': len(rows), 'n_rows_dev': len(dev), 'n_rows_proto5_targets': len(tst),
       'n_reached_dev': len(reach_dev), 'n_reached_proto5_targets': len(reach_tst)}

# ---------------- TEST A: within-gene partial correlation, missense-only, controlling protein length
x = [r['smgm'] for r in reach_dev]; y = [r['lfc'] for r in reach_dev]; z = [r['plen'] for r in reach_dev]
res['A_n'] = len(x)
res['A_spearman_smgm_vs_lfc'] = spearman(x, y)
res['A_partial_spearman_controlling_length'] = partial_spearman(x, y, z)
res['A_spearman_smgm_vs_length_SANITY'] = spearman(x, z)
res['A_spearman_rawscore_vs_length'] = spearman([r['score'] for r in reach_dev], z)
res['A_spearman_rawscore_vs_lfc'] = spearman([r['score'] for r in reach_dev], y)
print("\nTEST A (dev, reached rows, missense only, n=%d)" % len(x))
for k in ('A_spearman_smgm_vs_lfc', 'A_partial_spearman_controlling_length',
          'A_spearman_smgm_vs_length_SANITY', 'A_spearman_rawscore_vs_length', 'A_spearman_rawscore_vs_lfc'):
    print("   %-42s %s" % (k, None if res[k] is None else round(res[k], 4)))

# per cell line
res['A_by_line'] = {}
for ln in LINES:
    s = [r for r in reach_dev if r['cell_line'] == ln]
    if len(s) < 10: continue
    res['A_by_line'][ln] = {'n': len(s), 'n_fatal': sum(1 for r in s if r['fatal']),
                            'spearman': spearman([r['smgm'] for r in s], [r['lfc'] for r in s])}
print("   by line:", {k: (v['n'], v['n_fatal'], None if v['spearman'] is None else round(v['spearman'], 4))
                      for k, v in res['A_by_line'].items()})

# power: n and the correlation detectable at 80% power, alpha .05 two-sided
n = len(x)
res['A_detectable_rho_at_80pct_power'] = round(math.tanh(2.8/math.sqrt(max(4, n-3))), 4)
print("   detectable |rho| at 80%% power, alpha .05, n=%d:  %.4f" % (n, res['A_detectable_rho_at_80pct_power']))

# ---------------- TEST B: shuffled-partner null
dm = json.load(open(os.path.join(SP, 'depmap_partners.json'), encoding='utf-8'))
pe = list(csv.DictReader(open(os.path.join(PROJ, 'aiscientist', 'track1-firstprinciples',
                                           'T3-Q4-partner_essentiality.csv'), newline='', encoding='utf-8')))
# per-line dependency vector keyed by symbol, as the build used it (ours preferred for panel genes)
depv = {}
for r in pe:
    sym = r['partner_gene_symbol']
    if r['partner_class'] != 'human_protein' or not sym or sym in depv:
        continue
    d = {}
    for ln in LINES:
        if r['partner_in_our_47_gene_panel'] == 'True' and r['ourscreen_gene_effect_' + ln] != '':
            d[ln] = max(0.0, -float(r['ourscreen_gene_effect_' + ln]))
        elif r['depmap_gene_effect_' + ln] != '':
            d[ln] = max(0.0, -float(r['depmap_gene_effect_' + ln]))
    if d: depv[sym] = d
print("\nTEST B: partners with a dependency vector:", len(depv))

# residue -> candidate partner symbols (same rule as build), recovered from the csv's partner + residue map
FEAT = os.path.join(PROJ, 'features', 'interface_residues.csv')
ifx = {}
sym_of = {}
for r in pe:
    if r['partner_class'] == 'human_protein' and r['partner_gene_symbol']:
        sym_of[(r['partner_name'], r['partner_accession'])] = r['partner_gene_symbol']
for r in csv.DictReader(open(FEAT, newline='', encoding='utf-8')):
    if r['at_biological_interface'] != 'True': continue
    ns = [x.strip() for x in r['biological_partners_at_this_residue'].split(';') if x.strip()]
    ac = [x.strip() for x in r['biological_partner_accessions'].split(';') if x.strip()]
    syms = []
    for i, p in enumerate(ns):
        s = sym_of.get((p, ac[i] if i < len(ac) else ''))
        if s and s in depv: syms.append(s)
    if syms: ifx[(r['gene'], r['position'])] = syms

def run(mapping):
    """mapping: symbol -> dependency dict. Returns spearman(smgm, lfc) on dev reached rows."""
    sc = {}
    for r in reach_dev:
        syms = ifx.get((r['gene'], str(r['position'])), [])
        vals = [mapping[s][r['cell_line']] for s in syms if s in mapping and r['cell_line'] in mapping[s]]
        if vals: sc[id(r)] = max(vals)
    gm = collections.defaultdict(list)
    for r in reach_dev:
        if id(r) in sc: gm[(r['gene'], r['cell_line'])].append(sc[id(r)])
    gmean = {k: statistics.fmean(v) for k, v in gm.items()}
    xs, ys = [], []
    for r in reach_dev:
        if id(r) in sc:
            xs.append(sc[id(r)] - gmean[(r['gene'], r['cell_line'])]); ys.append(r['lfc'])
    return spearman(xs, ys), len(xs)

real, nreal = run(depv)
print("   real (recomputed) spearman: %s on n=%d" % (None if real is None else round(real, 4), nreal))
syms = sorted(depv)
rnd = random.Random(20261202)
null = []
for it in range(500):
    perm = syms[:]; rnd.shuffle(perm)
    m = {syms[i]: depv[perm[i]] for i in range(len(syms))}
    v, _ = run(m)
    if v is not None: null.append(v)
null.sort()
def pct(v, arr):
    return sum(1 for a in arr if a <= v) / len(arr)
res['B_real_spearman'] = real
res['B_null_n'] = len(null)
res['B_null_mean'] = statistics.fmean(null)
res['B_null_sd'] = statistics.stdev(null)
res['B_null_p2.5'] = null[int(0.025*len(null))]
res['B_null_p97.5'] = null[int(0.975*len(null))]
res['B_real_percentile_in_null'] = pct(real, null)
res['B_real_beats_null'] = abs(real) > max(abs(res['B_null_p2.5']), abs(res['B_null_p97.5']))
print("   shuffled-partner null (500 permutations): mean %.4f sd %.4f  2.5%% %.4f  97.5%% %.4f"
      % (res['B_null_mean'], res['B_null_sd'], res['B_null_p2.5'], res['B_null_p97.5']))
print("   real sits at percentile %.3f of the null; beats the null two-sided: %s"
      % (res['B_real_percentile_in_null'], res['B_real_beats_null']))

# ---------------- TEST C: per (gene, cell_line) pair, with fatal count beside every number
res['C_pairs'] = []
for (g, ln), _ in sorted(collections.Counter((r['gene'], r['cell_line']) for r in reach_dev).items()):
    s = [r for r in reach_dev if r['gene'] == g and r['cell_line'] == ln]
    nf = sum(1 for r in s if r['fatal'])
    rho = spearman([r['smgm'] for r in s], [r['lfc'] for r in s])
    res['C_pairs'].append({'gene': g, 'cell_line': ln, 'n_reached': len(s), 'n_fatal': nf,
                           'spearman_smgm_vs_lfc': rho,
                           'scorable_min5_fatal': nf >= 5})
sc = [p for p in res['C_pairs'] if p['scorable_min5_fatal'] and p['spearman_smgm_vs_lfc'] is not None]
print("\nTEST C: %d (gene,cell_line) pairs reached; %d have >=5 fatal calls (features/baseline.py MIN_FATAL_TO_SCORE)"
      % (len(res['C_pairs']), len(sc)))
if sc:
    print("   scorable pairs (gene, line, n_reached, n_fatal, rho):")
    for p in sorted(sc, key=lambda x: x['spearman_smgm_vs_lfc']):
        print("     %-9s %-8s n=%-3d fatal=%-3d rho=%+.4f" % (p['gene'], p['cell_line'], p['n_reached'], p['n_fatal'], p['spearman_smgm_vs_lfc']))
    print("   mean rho over scorable pairs: %+.4f (n_pairs=%d)"
          % (statistics.fmean(p['spearman_smgm_vs_lfc'] for p in sc), len(sc)))
    res['C_mean_rho_scorable_pairs'] = statistics.fmean(p['spearman_smgm_vs_lfc'] for p in sc)
    res['C_n_scorable_pairs'] = len(sc)
else:
    res['C_mean_rho_scorable_pairs'] = None
    res['C_n_scorable_pairs'] = 0
mx = max((p for p in res['C_pairs'] if p['spearman_smgm_vs_lfc'] is not None),
         key=lambda p: abs(p['spearman_smgm_vs_lfc']), default=None)
if mx:
    print("   LARGEST |rho| of any pair: %s/%s rho=%+.4f on n_reached=%d with n_fatal=%d  <-- quoted WITH its fatal count (D-308)"
          % (mx['gene'], mx['cell_line'], mx['spearman_smgm_vs_lfc'], mx['n_reached'], mx['n_fatal']))
    res['C_largest_abs_rho_pair'] = mx

# ---------------- within-gene variance of the score (the domain-widening precheck)
var = {}
for (g, ln), v in collections.Counter((r['gene'], r['cell_line']) for r in reach_dev).items():
    s = [r['score'] for r in reach_dev if r['gene'] == g and r['cell_line'] == ln]
    if len(s) >= 3:
        var.setdefault(g, []).append(statistics.pstdev(s))
res['within_gene_sd_of_score'] = {g: round(statistics.fmean(v), 5) for g, v in sorted(var.items())}
flat = [g for g, v in res['within_gene_sd_of_score'].items() if v < 1e-9]
print("\nwithin-gene SD of propagation_score (mean over lines, reached rows):")
print("  ", res['within_gene_sd_of_score'])
print("   genes where the score is CONSTANT within the gene (SD=0):", flat)
res['genes_with_constant_score_within_gene'] = flat

json.dump(res, open(os.path.join(PROJ, 'aiscientist', 'track1-firstprinciples', 'T3-Q4-tests.json'), 'w'), indent=1)
print("\nWROTE T3-Q4-tests.json")
