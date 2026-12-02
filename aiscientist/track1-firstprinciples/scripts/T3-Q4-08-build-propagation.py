"""T3-Q4 propagation build. Writes propagation.csv + partner essentiality table.
All inputs passed as constants below; no data directory is on sys.path (run with -P).
"""
import csv, json, os, math, random, statistics, collections

PROJ = r"D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform"
SP   = r"C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad"
FEAT = os.path.join(PROJ, 'features', 'interface_residues.csv')
REFS = os.path.join(PROJ, 'features', 'reference_sequences.json')
GL   = r"C:\Temp\ffff\curated\guide_lfc.csv"
OUTD = os.path.join(PROJ, 'aiscientist', 'track1-firstprinciples')
OUTD3 = os.path.join(PROJ, 'aiscientist', 'track3-network', 'data')
os.makedirs(OUTD, exist_ok=True)
os.makedirs(OUTD3, exist_ok=True)

LINES = ['HAP1', 'MELJUSO', 'OVCAR8', 'HA1E', 'A375']
TEST_TARGETS = {'BRCA1', 'HNRNPU', 'MED12'}       # ffff-proto5 targets: carried, never scored
NON_PARTNER_TOKENS = {'Other', 'RNA', 'DNA'}

# ---------------------------------------------------------------- 1. partners
up   = json.load(open(os.path.join(SP, 'uniprot_partners.json'), encoding='utf-8'))
s2e  = json.load(open(os.path.join(SP, 'sym2ensg.json'), encoding='utf-8'))
dm   = json.load(open(os.path.join(SP, 'depmap_partners.json'), encoding='utf-8'))

acc_info = {}
for a, d in up.items():
    acc_info[a] = {'symbol': d['Gene Names (primary)'], 'taxid': d['Organism (ID)'],
                   'organism': d['Organism'].split(' (')[0], 'protein_name': d['Protein names']}

# ---------------------------------------------------------------- 2. our own screen
panel = [l.split(',')[0] for l in open(r"C:\Temp\ffff\curated\per_gene_summary.csv").read().splitlines()[1:] if l.strip()]
PANEL = set(panel)

by = collections.defaultdict(list)          # (gene,line,editor,category) -> [LFC]
agg = collections.defaultdict(list)         # (gene,pos,ref,alt,line) -> [LFC]
with open(GL, newline='', encoding='utf-8') as fh:
    for r in csv.DictReader(fh):
        try:
            lfc = float(r['LFC'])
        except Exception:
            continue
        by[(r['gene'], r['cell_line'], r['editor'], r['category'])].append(lfc)
        if r['category'] == 'Missense':
            agg[(r['gene'], r['first_edit_pos'], r['first_edit_ref'], r['first_edit_alt'], r['cell_line'])].append(lfc)

def ours(gene, line, editor='be3'):   # NB: guide_lfc.csv spells the editor lowercase ('be3'/'be4')
    non = by.get((gene, line, editor, 'Nonsense'), [])
    sil = by.get((gene, line, editor, 'Silent'), [])
    ctl = by.get((gene, line, editor, 'No Mutation'), [])
    base = sil if len(sil) >= 5 else ctl
    if not non:
        return None
    d = statistics.fmean(non) - (statistics.fmean(base) if base else 0.0)
    return {'n_nonsense': len(non), 'nonsense_mean': statistics.fmean(non),
            'n_baseline': len(base), 'baseline_mean': statistics.fmean(base) if base else None,
            'ours_gene_effect': d}

# ---------------------------------------------------------------- 3. partner essentiality table
iface = list(csv.DictReader(open(FEAT, newline='', encoding='utf-8')))
bio = [r for r in iface if r['at_biological_interface'] == 'True']

seen = {}
for r in bio:
    ps = [x.strip() for x in r['biological_partners_at_this_residue'].split(';') if x.strip()]
    accs = [x.strip() for x in r['biological_partner_accessions'].split(';') if x.strip()]
    for i, p in enumerate(ps):
        a = accs[i] if i < len(accs) else ''
        seen.setdefault((p, a), 0)
        seen[(p, a)] += 1

prows = []
for (p, a), n in sorted(seen.items(), key=lambda x: -x[1]):
    info = acc_info.get(a)
    if p in NON_PARTNER_TOKENS or a in NON_PARTNER_TOKENS:
        cls, sym, taxid, orgn = 'not_a_named_protein', '', '', ''
    elif info is None:
        cls, sym, taxid, orgn = 'accession_not_in_uniprot', '', '', ''
    elif info['taxid'] != '9606':
        cls, sym, taxid, orgn = 'non_human_orthologue_or_pathogen', info['symbol'], info['taxid'], info['organism']
    else:
        cls, sym, taxid, orgn = 'human_protein', info['symbol'], '9606', 'Homo sapiens'
    row = {'partner_name': p, 'partner_accession': a, 'partner_class': cls,
           'partner_gene_symbol': sym, 'partner_taxid': taxid, 'partner_organism': orgn,
           'n_interface_residues_named': n,
           'partner_in_our_47_gene_panel': sym in PANEL if sym else False,
           'ensembl_gene': s2e.get(sym, '')}
    d = dm.get(sym) if sym else None
    for ln in LINES:
        v = None
        if d and d.get('gene_effect', {}).get(ln):
            vals = [x for x in d['gene_effect'][ln] if x is not None]
            v = statistics.fmean(vals) if vals else None
        row['depmap_gene_effect_' + ln] = '' if v is None else round(v, 6)
        o = ours(sym, ln) if (sym in PANEL) else None
        row['ourscreen_gene_effect_' + ln] = '' if o is None else round(o['ours_gene_effect'], 6)
        row['ourscreen_n_nonsense_' + ln] = '' if o is None else o['n_nonsense']
    row['depmap_n_screens_total'] = (d or {}).get('n_depmap_screens_total', '')
    prows.append(row)

pfields = (['partner_name', 'partner_accession', 'partner_class', 'partner_gene_symbol',
            'partner_taxid', 'partner_organism', 'n_interface_residues_named',
            'partner_in_our_47_gene_panel', 'ensembl_gene', 'depmap_n_screens_total']
           + ['depmap_gene_effect_' + l for l in LINES]
           + ['ourscreen_gene_effect_' + l for l in LINES]
           + ['ourscreen_n_nonsense_' + l for l in LINES])
with open(os.path.join(OUTD, 'T3-Q4-partner_essentiality.csv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=pfields); w.writeheader()
    for r in prows:
        w.writerow(r)
print("partner rows:", len(prows))
cc = collections.Counter(r['partner_class'] for r in prows)
print("partner_class:", cc)
print("in panel:", sum(1 for r in prows if r['partner_in_our_47_gene_panel']))
print("panel partners:", sorted(set(r['partner_gene_symbol'] for r in prows if r['partner_in_our_47_gene_panel'])))

# ---------------------------------------------------------------- 4. route assignment (PROVISIONAL: Q3 bank not built)
# Only partners whose own identity is an apoptosis-machinery component get a route id.
INTRINSIC = {'BCL2L1', 'BCL2L2', 'MCL1', 'BCL2A1', 'BAX', 'BAK1', 'BID', 'BCL2L11', 'BBC3',
             'PMAIP1', 'BMF', 'HRK', 'BAD', 'BECN1', 'BNIP5'}
EXTRINSIC = {'FADD', 'TNFRSF10A', 'TNFRSF10B', 'FAS', 'TNFSF10'}
P53 = {'TP53'}
def route_for(sym):
    if sym in INTRINSIC: return 'R-INTRINSIC-APOPTOSIS(provisional)'
    if sym in EXTRINSIC: return 'R-EXTRINSIC-APOPTOSIS(provisional)'
    if sym in P53:       return 'R-P53-DEPENDENT(provisional)'
    return 'R-UNASSIGNED'

# F3 measured switch (our own screen, BE3, King's Track-3 plan): BCL2L1 dependency per line
SWITCH = {'HAP1': 'primed_by_BCL2L1_dependency_measured',
          'OVCAR8': 'primed_by_BCL2L1_dependency_measured',
          'MELJUSO': 'weak_BCL2L1_dependency_measured',
          'HA1E': 'weak_BCL2L1_dependency_measured',
          'A375': 'no_BCL2L1_dependency_measured'}

# ---------------------------------------------------------------- 5. the chain
refs = json.load(open(REFS, encoding='utf-8'))['genes']
plen = {g: int(v['length']) for g, v in refs.items()}

ifx = {(r['gene'], r['position']): r for r in iface}
pinfo = {(r['partner_name'], r['partner_accession']): r for r in prows}

def dep(sym, ln, prefer_ours=True):
    """returns (value, source) with value = relu(-gene_effect); None if unavailable"""
    r = pinfo_by_sym.get(sym)
    if r is None:
        return None, ''
    if prefer_ours and r['partner_in_our_47_gene_panel'] and r['ourscreen_gene_effect_' + ln] != '':
        return max(0.0, -float(r['ourscreen_gene_effect_' + ln])), 'our_own_BE3_screen_nonsense_minus_silent'
    if r['depmap_gene_effect_' + ln] != '':
        return max(0.0, -float(r['depmap_gene_effect_' + ln])), 'DepMap_CRISPR_gene_effect_via_OpenTargets'
    return None, ''

pinfo_by_sym = {}
for r in prows:
    if r['partner_gene_symbol'] and r['partner_class'] == 'human_protein':
        pinfo_by_sym.setdefault(r['partner_gene_symbol'], r)

out = []
for (g, pos, ref, alt, ln), lfcs in sorted(agg.items()):
    r = ifx.get((g, pos))
    at = bool(r) and r['at_biological_interface'] == 'True'
    names, accs = [], []
    if at:
        names = [x.strip() for x in r['biological_partners_at_this_residue'].split(';') if x.strip()]
        accs = [x.strip() for x in r['biological_partner_accessions'].split(';') if x.strip()]
    cands = []
    dropped = collections.Counter()
    for i, p in enumerate(names):
        a = accs[i] if i < len(accs) else ''
        pr = pinfo.get((p, a))
        if pr is None or pr['partner_class'] != 'human_protein':
            dropped[(pr or {}).get('partner_class', 'unknown')] += 1
            continue
        sym = pr['partner_gene_symbol']
        v, src = dep(sym, ln)
        if v is None:
            dropped['human_protein_no_essentiality'] += 1
            continue
        cands.append((v, sym, src, pr))
    if cands:
        cands.sort(key=lambda x: -x[0])
        v, sym, src, pr = cands[0]
        abstain = False
        reason = ''
    else:
        v, sym, src, pr = None, '', '', None
        abstain = True
        reason = ('no_interface_annotation_at_this_residue' if not at
                  else ('partners_present_but_' + '+'.join('%s=%d' % (k, n) for k, n in dropped.most_common())))
    out.append({
        'gene': g, 'position': int(pos), 'ref_aa': ref, 'alt_aa': alt, 'cell_line': ln,
        'lfc_mean': round(statistics.fmean(lfcs), 6), 'n_guides': len(lfcs),
        'protein_length': plen.get(g, ''),
        'is_proto5_test_target': g in TEST_TARGETS,
        'at_biological_interface': at,
        'n_named_partners_at_residue': len(names),
        'partner': sym,
        'partner_evidence': ('PDBe experimental structures, biological partner, '
                             'observed_not_predicted=True' if sym else ''),
        'partner_read_method': ('FULL (PDBe Graph API record read by script, via '
                                'features/interface_residues.csv)' if sym else 'NOT-APPLICABLE'),
        'partner_essentiality_in_line': '' if v is None else round(v, 6),
        'partner_essentiality_source': src,
        'partner_essentiality_read_method': ('FULL (Open Targets GraphQL depMapEssentiality record read by '
                                             'script)' if src.startswith('DepMap')
                                             else ('FULL (our own guide_lfc.csv read by script)' if src else 'NOT-APPLICABLE')),
        'cell_line_switch_measured': SWITCH[ln],
        'route_id': route_for(sym) if sym else '',
        'route_bank_status': 'PROVISIONAL_Q3_ROUTE_BANK_NOT_YET_BUILT',
        'propagation_score': '' if v is None else round(v, 6),
        'abstain': abstain,
        'abstain_reason': reason,
    })

# per (gene, cell_line) mean over NON-abstained rows only
gm = collections.defaultdict(list)
for r in out:
    if not r['abstain']:
        gm[(r['gene'], r['cell_line'])].append(r['propagation_score'])
gmean = {k: statistics.fmean(v) for k, v in gm.items()}
for r in out:
    if r['abstain']:
        r['score_minus_gene_mean'] = ''
        r['gene_line_mean_score'] = ''
        r['n_reached_rows_in_gene_line'] = len(gm.get((r['gene'], r['cell_line']), []))
    else:
        m = gmean[(r['gene'], r['cell_line'])]
        r['gene_line_mean_score'] = round(m, 6)
        r['score_minus_gene_mean'] = round(r['propagation_score'] - m, 6)
        r['n_reached_rows_in_gene_line'] = len(gm[(r['gene'], r['cell_line'])])

fields = list(out[0].keys())
for path in (os.path.join(OUTD, 'T3-Q4-propagation.csv'), os.path.join(OUTD3, 'propagation.csv')):
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=fields); w.writeheader()
        for r in out:
            w.writerow(r)
print("propagation rows:", len(out))
print("reached (abstain=False):", sum(1 for r in out if not r['abstain']))
print("abstain reasons:", collections.Counter(r['abstain_reason'] for r in out).most_common(8))
json.dump(out, open(os.path.join(SP, 'prop_rows.json'), 'w'))
print("WROTE", os.path.join(OUTD, 'T3-Q4-propagation.csv'))
