"""Q6 PART B: the scoped generation run.

Applies the five charter criteria (committed first, in HYPOTHESIS-CHARTER.md) to a
candidate space built from Reactome's curated Programmed Cell Death reactions.

python -P generate.py <raw_dir> <repo> <curated>
"""
import csv
import glob
import json
import os
import sys
from itertools import combinations
from math import sqrt

raw, repo, curated = sys.argv[1], sys.argv[2], sys.argv[3]
base = os.path.dirname(os.path.abspath(__file__))
T1 = os.path.join(repo, 'aiscientist', 'track1-firstprinciples')
T3 = os.path.join(repo, 'aiscientist', 'track3-network')
space = json.load(open(os.path.join(base, 'space.json'), encoding='utf-8'))

HGNC = set(space['pcd_in_hgnc']) | set()
hgnc_all = {r['symbol'] for r in csv.DictReader(
    open(os.path.join(T1, 'T3-Q6-hgnc_protein_coding.csv'), encoding='utf-8'))}
HGNC_N = len(hgnc_all)
panel = set(space['panel'])
assay = set(space['assay_genes']) - set(space['assay_unusable'])
reach_1base = {tuple(p.split('>')) for p in space['cbe_reachable']}
# C5 uses the TANDEM-AWARE reach (29 pairs), not D-015 addendum's 1-base 26.
# T3-Q6-reachable_substitutions.csv is written by tandem_reach.py and carries
# both columns, so the funnel can be re-run under either measure.
reach = set()
for r in csv.DictReader(open(os.path.join(T1, 'T3-Q6-reachable_substitutions.csv'),
                             encoding='utf-8')):
    if r['reachable_adjacent_tandem'] == 'True':
        reach.add((r['ref_aa'], r['alt_aa']))
print('C5 reachable set: %d pairs (tandem-aware); 1-base set was %d'
      % (len(reach), len(reach_1base)))

# ---------------------------------------------------------------- reactions
rxn_meta = {}
for line in open(os.path.join(base, 'reactions.tsv'), encoding='utf-8'):
    stid, name, typ, path = line.rstrip('\n').split('\t')
    rxn_meta.setdefault(stid, {'name': name, 'type': typ, 'path': path})

# exact gene -> reactions, from per-reaction participants (UniProt accessions)
gene_rxn = {}
rxn_genes = {}
for f in glob.glob(os.path.join(raw, 'rxnpart', '*.json')):
    stid = os.path.basename(f)[:-5]
    p = json.load(open(f, encoding='utf-8'))
    syms = set()
    for e in p:
        for r in e.get('refEntities', []):
            if str(r.get('stId', '')).startswith('uniprot:'):
                syms.add(r['displayName'].split()[-1])
    rxn_genes[stid] = syms
    for s in syms:
        gene_rxn.setdefault(s, []).append(stid)

# Reactome's own reaction record carries a `category` field. Use it to SOURCE the
# relation on the entry arrow instead of guessing one, and record where it came from.
# category 'omitted' means Reactome deliberately black-boxed the mechanism: the two
# molecules are named but the step between them is NOT curated.
rxn_cat = {}
rxn_disp = {}
for f in glob.glob(os.path.join(raw, 'rxn', '*.json')):
    d = json.load(open(f, encoding='utf-8'))
    rxn_cat[d['stId']] = d.get('category', '')
    rxn_disp[d['stId']] = d.get('displayName', '')

KEYWORD_RELATION = [
    ('phosphorylat', 'phosphorylates'), ('cleav', 'cleaves'),
    ('oligomeriz', 'oligomerises'), ('oligomeris', 'oligomerises'),
    ('translocat', 'translocates'), ('ubiquitin', 'ubiquitinates'),
    ('degrad', 'degrades'), ('expression', 'transcribes'),
    ('stimulates', 'transcribes'), ('transactivation', 'transcribes'),
    ('permeabil', 'permeabilises'), ('release', 'releases'),
    ('dimeriz', 'oligomerises'), ('activat', 'activates_by_proteolysis'),
    ('binds', 'binds'), ('association', 'binds'), ('dissociat', 'releases'),
    ('sequest', 'sequesters'),
]


def sourced_relation(stid):
    """Return (relation, provenance). 'relation_unmapped' fails C1 on purpose."""
    cat = rxn_cat.get(stid, '')
    if cat == 'binding':
        return 'binds', 'Reactome category=binding'
    if cat == 'dissociation':
        return 'releases', 'Reactome category=dissociation'
    name = rxn_disp.get(stid, '').lower()
    for kw, rel in KEYWORD_RELATION:
        if kw in name:
            return rel, 'Reactome displayName keyword %r (category=%s)' % (kw, cat)
    return 'relation_unmapped', 'Reactome category=%s, no keyword in displayName' % cat


ROUTE_OF_PATHWAY = {
    'R-HSA-5357769': 'extrinsic', 'R-HSA-109606': 'intrinsic',
    'R-HSA-75153': 'execution', 'R-HSA-169911': 'regulation',
    'R-HSA-5213460': 'necroptosis', 'R-HSA-5620971': 'pyroptosis',
}
P53_SUBPATHWAYS = {'R-HSA-111448'}  # Activation of NOXA and translocation to mitochondria


def routes_of_rxn(stid):
    anc = set(rxn_meta[stid]['path'].split('|'))
    return sorted({v for k, v in ROUTE_OF_PATHWAY.items() if k in anc})


def rxn_needs_p53(stid):
    anc = set(rxn_meta[stid]['path'].split('|'))
    return bool(anc & P53_SUBPATHWAYS) or ('TP53' in rxn_genes.get(stid, set()))

# ---------------------------------------------------------------- terminal chains
# Curated once, per route class. Every molecule is an HGNC approved symbol.
# Every step cites the Reactome reaction stable id it was taken from; read method
# FULL (the reaction record was retrieved from the Reactome ContentService in this
# unit and its displayName, inputs and outputs read in full).
CHAIN = {
    'intrinsic': [
        ('BAX', 'BAX', 'oligomerises', 'R-HSA-114275'),
        ('BAX', 'CYCS', 'permeabilises', 'R-HSA-114284'),
        ('CYCS', 'APAF1', 'binds', 'R-HSA-114256'),
        ('APAF1', 'CASP9', 'activates_by_proteolysis', 'R-HSA-114256'),
        ('CASP9', 'CASP3', 'cleaves', 'R-HSA-114252'),
    ],
    'extrinsic': [
        ('TNFSF10', 'FADD', 'binds', 'R-HSA-141156'),
        ('FADD', 'CASP8', 'activates_by_proteolysis', 'R-HSA-73945'),
        ('CASP8', 'CASP3', 'cleaves', 'R-HSA-418845'),
    ],
    'necroptosis': [
        ('RIPK1', 'RIPK3', 'oligomerises', 'R-HSA-5218905'),
        ('RIPK3', 'MLKL', 'phosphorylates', 'R-HSA-5218906'),
        ('MLKL', 'MLKL', 'oligomerises', 'R-HSA-5357927'),
        ('MLKL', 'CHEBI:16595', 'binds', 'R-HSA-5620975'),
    ],
    'pyroptosis': [
        ('CASP1', 'GSDMD', 'cleaves', 'R-HSA-9647680'),
        ('GSDMD', 'GSDMD', 'oligomerises', 'R-HSA-9710294'),
    ],
    'execution': [
        ('CASP3', 'DFFA', 'cleaves', 'R-HSA-211186'),
        ('KPNB1', 'DFFA', 'translocates', 'R-HSA-211191'),
    ],
    'regulation': [
        ('PSMA6', 'PAK2', 'degrades', 'R-HSA-211715'),
    ],
}
P53_PREFIX = [
    ('TP53', 'PMAIP1', 'transcribes', 'R-HSA-140214'),
    ('PMAIP1', 'BAX', 'releases', 'R-HSA-140216'),
]

RELATIONS = {'binds', 'releases', 'cleaves', 'phosphorylates', 'ubiquitinates',
             'oligomerises', 'translocates', 'transcribes', 'degrades',
             'permeabilises', 'sequesters', 'activates_by_proteolysis'}
BANNED = {'pathway', 'signalling', 'signaling', 'stress', 'damage', 'dysfunction',
          'apoptosis', 'death', 'cell', 'response', 'complex', 'machinery', 'axis',
          'cascade', 'programme', 'program'}


def molecule_ok(m):
    import re
    if m.lower() in BANNED:
        return False
    if re.match(r'^CHEBI:[0-9]+$', m):
        return True
    if re.match(r'^R-HSA-[0-9]+$', m):
        return True
    if re.match(r'^[OPQ][0-9][A-Z0-9]{3}[0-9](-[0-9]+)?$', m):
        return True
    return m in hgnc_all

# ---------------------------------------------------------------- box tables
switch = {r['cell_line']: r for r in csv.DictReader(
    open(os.path.join(T3, 'data', 'cell_line_switch.csv'), encoding='utf-8'))}
score = {}
for r in csv.DictReader(open(os.path.join(T3, 'data', 'scorability.csv'), encoding='utf-8')):
    if r['verdict'] != 'measured' or 'Missense' not in r['category']:
        continue
    score.setdefault(r['gene'], []).append(r)

# observable matrix, curated in this unit
OBS = [
    # name, physical quantity, sep_sen, sep_diff, sep_slow, purchasable, menu item
    ('barcode share of the edited population (log fold change)',
     'relative abundance of one DNA barcode, start vs end of the screen',
     0, 0, 0, 1, 'be_screen'),
    ('one guide\'s own barcode share',
     'the same quantity before averaging over guides', 0, 0, 0, 1, 'be_guide'),
    ('allele fraction carrying the edit',
     'fraction of sequencing reads with the edited base', 0, 0, 0, 0, 'edit_efficiency'),
    ('steady-state level of the damaged protein',
     'protein abundance of the mutated protein itself', 0, 0, 0, 1, 'assay:abundance'),
    ('function of the damaged protein',
     'activity of the mutated protein itself', 0, 0, 0, 1, 'assay:activity'),
    ('binding of the damaged protein to one named partner',
     'two-hybrid or display selection against that partner', 0, 0, 0, 1,
     'assay:binding:<PARTNER>'),
    ('saturation scan of a window around the position',
     'the same assay types at every amino acid in a window', 0, 0, 0, 1, 'dms_region'),
    ('cytochrome c in the cytosol',
     'CYCS protein outside the mitochondrial intermembrane space', 1, 1, 1, 0, ''),
    ('cleaved caspase-3',
     'the p17/p12 fragments of CASP3, by immunoblot or flow cytometry', 1, 1, 1, 0, ''),
    ('annexin V bound to the cell surface',
     'phosphatidylserine exposed on the outer face of the plasma membrane',
     1, 1, 1, 0, ''),
    ('BH3 profiling depolarisation',
     'mitochondrial membrane potential lost on adding a BH3 peptide', 1, 1, 1, 0, ''),
    ('senescence-associated beta-galactosidase stain',
     'lysosomal beta-galactosidase activity at pH 6', 1, 0, 0, 0, ''),
    ('lactate dehydrogenase released into the medium',
     'cytoplasmic LDH outside the cell, i.e. a ruptured plasma membrane',
     1, 1, 1, 0, ''),
    ('interleukin-1 beta released into the medium',
     'mature IL1B outside the cell after CASP1 cleavage', 1, 1, 1, 0, ''),
    ('transcriptome of the perturbed cells',
     'messenger RNA counts per single cell, i.e. an apoptotic, p53 or arrest signature',
     1, 1, 1, 0, ''),
    ('DNA content distribution by flow cytometry',
     'fraction of cells in G1, S and G2/M', 1, 0, 1, 0, ''),
    ('cross-cell-line contrast of barcode share across a VETOED switch',
     'the same barcode quantity in two lines whose Q2 switch differs',
     0, 0, 0, 1, 'be_screen x2'),
]
with open(os.path.join(T1, 'T3-Q6-observable_matrix.csv'), 'w', newline='',
          encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['observable', 'physical_quantity_measured', 'separates_senescence',
                'separates_differentiation', 'separates_slower_division',
                'purchasable_in_proto5', 'menu_item', 'strict_C4_pass'])
    for o in OBS:
        strict = bool(o[2] and o[3] and o[4] and o[5])
        w.writerow([o[0], o[1], bool(o[2]), bool(o[3]), bool(o[4]), bool(o[5]),
                    o[6], strict])
STRICT_OBS = [o for o in OBS if o[2] and o[3] and o[4] and o[5]]
print('observables curated:', len(OBS), '| strict C4-passing:', len(STRICT_OBS))

# ---------------------------------------------------------------- generate
rows = []
candidates = sorted(set(space['gene_routes']))
for g in candidates:
    g_routes = set()
    entry = {}
    for stid in gene_rxn.get(g, []):
        for rt in routes_of_rxn(stid):
            g_routes.add(rt)
            entry.setdefault(rt, []).append(stid)
    if not g_routes:
        g_routes = set(space['gene_routes'][g])  # pathway-level only
    for rt in sorted(g_routes):
        rxns = sorted(entry.get(rt, []))
        stid = rxns[0] if rxns else ''
        needs_p53 = any(rxn_needs_p53(s) for s in rxns) if rxns else False
        steps = []
        entry_prov = ''
        if stid:
            partners = sorted(rxn_genes.get(stid, set()) - {g})
            if partners:
                rel, entry_prov = sourced_relation(stid)
                steps.append((g, partners[0], rel, stid))
        if needs_p53:
            steps.extend(P53_PREFIX)
        steps.extend(CHAIN.get(rt, []))
        # ---- C1
        c1_reasons = []
        if len(steps) < 2:
            c1_reasons.append('fewer than two steps')
        for a, b, rel, src in steps:
            if not molecule_ok(a):
                c1_reasons.append('unresolved molecule %r' % a)
            if not molecule_ok(b):
                c1_reasons.append('unresolved molecule %r' % b)
            if rel not in RELATIONS:
                c1_reasons.append('relation %r outside vocabulary' % rel)
        in_hgnc = g in hgnc_all
        if not in_hgnc:
            c1_reasons.append('initiating gene %r is not an HGNC protein-coding symbol' % g)
        c1 = not c1_reasons
        # C1-STRICT: additionally, no arrow may rest on a Reactome reaction whose
        # own category is 'omitted' or 'uncertain' - that is Reactome declaring the
        # mechanism between the two named molecules UNCURATED. A hypothesis whose
        # arrow is a black box names its endpoints and not its mechanism.
        blackbox = sorted({src for _, _, _, src in steps
                           if rxn_cat.get(src, '') in ('omitted', 'uncertain')})
        c1_strict = c1 and not blackbox
        # ---- C2
        ev = []
        if g in panel:
            ev += ['be_screen', 'be_guide']
        if g in assay:
            ev += ['assay:abundance', 'assay:activity', 'assay:binding:<PARTNER>',
                   'dms_region']
        c2 = bool(ev)
        c2_reason = ('purchasable: ' + ';'.join(ev)) if c2 else (
            'no box data for %s: not one of the 47 base-editing panel genes and '
            'not one of the 8 genes with a usable multiplexed-assay score set' % g)
        # ---- C5
        cands = [r for r in score.get(g, [])
                 if (r['ref_aa'], r['alt_aa']) in reach]
        c5 = bool(cands)
        pick = None
        if cands:
            pick = min(cands, key=lambda r: float(r['mean_lfc']))
        c5_reason = ('%d measured missense rows with a cytosine-editor-reachable '
                     'substitution' % len(cands)) if c5 else (
            'no row in scorability.csv with verdict==measured and a reachable '
            'substitution for %s' % g)
        # ---- C3
        col = 'p53_route_permitted' if needs_p53 else 'bax_bak_route_permitted'
        lines_yes = sorted(k for k, v in switch.items() if v[col].startswith('yes'))
        lines_unknown = sorted(k for k, v in switch.items() if v[col] == 'unknown')
        c3 = bool(lines_yes)
        c3_reason = '%s == yes in %s' % (col, ','.join(lines_yes) or 'NO LINE')
        if lines_unknown:
            c3_reason += ' ; unknown in ' + ','.join(lines_unknown) + ' (not a pass)'
        rests_on = switch[lines_yes[0]]['switch_rests_on'] if lines_yes else ''
        # ---- C4
        c4 = bool(STRICT_OBS)   # and the observable must exist at all; none do
        c4_obs = STRICT_OBS[0][0] if STRICT_OBS else ''
        c4_reason = ('no observable in T3-Q6-observable_matrix.csv separates this route '
                     'from senescence, differentiation AND slower division while also '
                     'being purchasable from the proto5 menu (0 of %d observables)'
                     % len(OBS)) if not c4 else 'observable: ' + c4_obs
        # near-miss: the switch contrast, purchasable, but it discriminates the
        # SWITCH and not death-vs-arrest
        c4_weak = bool(needs_p53 and any(v[col] == 'no' or v[col].startswith('no')
                                         for v in switch.values()) and lines_yes)
        order = [('C1', c1), ('C2', c2), ('C5', c5), ('C3', c3), ('C4', c4)]
        first_fail = next((k for k, v in order if not v), '')
        rows.append({
            'hypothesis_id': '%s|%s' % (g, rt),
            'initiating_gene': g,
            'uniprot': space['gene_uniprot'].get(g, ''),
            'route_class': rt,
            'route_requires_p53': needs_p53,
            'entry_reaction_stid': stid,
            'entry_reaction_name': rxn_meta.get(stid, {}).get('name', ''),
            'n_entry_reactions_in_route': len(rxns),
            'n_steps': len(steps),
            'steps': ' ; '.join('%s -%s-> %s [%s]' % (a, rel, b, src)
                                for a, b, rel, src in steps),
            'C1_all_steps_named': c1,
            'C1_reason': '; '.join(sorted(set(c1_reasons))) or 'every molecule resolves; every relation in vocabulary',
            'C1_strict_no_blackbox_arrow': c1_strict,
            'C1_strict_blackbox_reactions': ';'.join(
                '%s(category=%s)' % (s, rxn_cat.get(s, '')) for s in blackbox),
            'entry_relation_provenance': entry_prov,
            'C2_purchasable_step': c2,
            'C2_reason': c2_reason,
            'C2_evidence_types': ';'.join(ev),
            'C5_reachable_measured_substitution': c5,
            'C5_reason': c5_reason,
            'C5_change': '%s %s%s%s' % (g, pick['ref_aa'], pick['position'], pick['alt_aa']) if pick else '',
            'C5_change_mean_lfc': pick['mean_lfc'] if pick else '',
            'C5_n_reachable_measured_rows': len(cands),
            'C3_line_switch_permits': c3,
            'C3_reason': c3_reason,
            'C3_lines_permitted': ','.join(lines_yes),
            'C3_switch_rests_on': rests_on,
            'C4_distinguishing_observable': c4,
            'C4_reason': c4_reason,
            'C4_weak_switch_contrast_available': c4_weak,
            'admitted': c1 and c2 and c5 and c3 and c4,
            'first_failed_criterion': first_fail,
        })

cols = list(rows[0].keys())
with open(os.path.join(T3, 'data', 'generated_routes.csv'), 'w', newline='',
          encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(rows)
print('generated hypotheses:', len(rows))

# ---------------------------------------------------------------- funnel
def ngenes(pred):
    return len({r['initiating_gene'] for r in rows if pred(r)})

stages = [
    ('S0 protein-coding genes considered (HGNC, locus_group="protein-coding gene")',
     HGNC_N, HGNC_N),
    ('S1 C1: a curated route with a molecule named at every step',
     ngenes(lambda r: r['C1_all_steps_named']), HGNC_N),
    ('S1b C1-STRICT: and no arrow on a Reactome-"omitted" (black-boxed) reaction',
     ngenes(lambda r: r['C1_strict_no_blackbox_arrow']),
     ngenes(lambda r: r['C1_all_steps_named'])),
    ('S2 C2: at least one step purchasable from the proto5 menu',
     ngenes(lambda r: r['C1_all_steps_named'] and r['C2_purchasable_step']),
     ngenes(lambda r: r['C1_all_steps_named'])),
    ('S3 C5: a cytosine-editor-reachable substitution our table calls measured',
     ngenes(lambda r: r['C1_all_steps_named'] and r['C2_purchasable_step']
            and r['C5_reachable_measured_substitution']),
     ngenes(lambda r: r['C1_all_steps_named'] and r['C2_purchasable_step'])),
    ('S4 C3: a cell line whose switch permits the route',
     ngenes(lambda r: r['C1_all_steps_named'] and r['C2_purchasable_step']
            and r['C5_reachable_measured_substitution'] and r['C3_line_switch_permits']),
     ngenes(lambda r: r['C1_all_steps_named'] and r['C2_purchasable_step']
            and r['C5_reachable_measured_substitution'])),
    ('S5 C4: a distinguishing observable that is also purchasable',
     ngenes(lambda r: r['admitted']),
     ngenes(lambda r: r['C1_all_steps_named'] and r['C2_purchasable_step']
            and r['C5_reachable_measured_substitution'] and r['C3_line_switch_permits'])),
]
print()
print('%-78s %8s %8s %7s' % ('stage', 'n', 'denom', 'pass%'))
for name, n, d in stages:
    print('%-78s %8d %8d %6.2f%%' % (name, n, d, 100.0 * n / d if d else 0))

# independence arithmetic, over the HGNC proteome
gates = {
    'C1': lambda r: r['C1_all_steps_named'],
    'C2': lambda r: r['C2_purchasable_step'],
    'C5': lambda r: r['C5_reachable_measured_substitution'],
    'C3': lambda r: r['C3_line_switch_permits'],
    'C4': lambda r: r['C4_distinguishing_observable'],
}
gene_rows = {}
for r in rows:
    gene_rows.setdefault(r['initiating_gene'], []).append(r)
marg = {}
for k, fn in gates.items():
    marg[k] = len([g for g, rs in gene_rows.items() if any(fn(r) for r in rs)])
print()
print('marginal pass counts over the %d-gene candidate space:' % len(gene_rows), marg)
prod = 1.0
for k in gates:
    prod *= marg[k] / float(len(gene_rows))
print('product of the five marginal rates x %d candidates = %.4f expected survivors'
      % (len(gene_rows), prod * len(gene_rows)))
print('observed survivors:', len([g for g, rs in gene_rows.items()
                                  if any(r['admitted'] for r in rs)]))
# the five-gate product is DEGENERATE because C4 passes for 0 of 202. A product
# with a zero factor is zero whatever the other factors are, so the comparison
# carries no information. Redo it over the four non-degenerate gates, against the
# S4 count, which is the last stage where any gene survives.
nd = ['C1', 'C2', 'C5', 'C3']
prod4 = 1.0
for k in nd:
    prod4 *= marg[k] / float(len(gene_rows))
exp4 = prod4 * len(gene_rows)
obs4 = len({r['initiating_gene'] for r in rows
            if r['C1_all_steps_named'] and r['C2_purchasable_step']
            and r['C5_reachable_measured_substitution'] and r['C3_line_switch_permits']})
print('FOUR non-degenerate gates (C1,C2,C5,C3): expected under independence %.4f, '
      'observed %d, ratio %.1fx' % (exp4, obs4, obs4 / exp4 if exp4 else float('inf')))
# and with C2/C5 collapsed to one gate, since phi(C2,C5) = +1
prod3 = (marg['C1'] / 202.0) * (marg['C2'] / 202.0) * (marg['C3'] / 202.0)
print('with C2 and C5 collapsed into ONE gate (they are the same library): '
      'expected %.3f, observed %d, ratio %.2fx'
      % (prod3 * len(gene_rows), obs4,
         obs4 / (prod3 * len(gene_rows)) if prod3 else float('inf')))
fin_nodep = [v for a, b, v in [] ]
# consistency check: does any MEASURED missense row carry a substitution the
# cytosine-editor reach calculation says is impossible?
bad = 0
tot = 0
seen = set()
for g, rs in score.items():
    for r in rs:
        tot += 1
        p = (r['ref_aa'], r['alt_aa'])
        seen.add(p)
        if p not in reach:
            bad += 1
print('CONSISTENCY: measured missense rows %d, distinct (ref,alt) pairs %d, '
      'pairs outside the computed 26-member reachable set: %d rows'
      % (tot, len(seen), bad))
print('reachable pairs never observed in the screen: %s'
      % sorted('%s>%s' % p for p in (reach - seen)))

# phi matrix over the candidate space
def phi(a, b):
    n11 = n10 = n01 = n00 = 0
    for g, rs in gene_rows.items():
        x = any(gates[a](r) for r in rs)
        y = any(gates[b](r) for r in rs)
        if x and y:
            n11 += 1
        elif x:
            n10 += 1
        elif y:
            n01 += 1
        else:
            n00 += 1
    den = sqrt((n11 + n10) * (n01 + n00) * (n11 + n01) * (n10 + n00))
    return float('nan') if den == 0 else (n11 * n00 - n10 * n01) / den

print()
phis = []
for a, b in combinations(['C1', 'C2', 'C5', 'C3', 'C4'], 2):
    v = phi(a, b)
    phis.append((a, b, v))
    print('phi(%s,%s) = %s' % (a, b, 'undefined (a gate is constant)'
                               if v != v else '%+.3f' % v))
fin = [v for _, _, v in phis if v == v]
print('mean pairwise phi over defined pairs: %s'
      % ('%+.3f' % (sum(fin) / len(fin)) if fin else 'undefined'))

json.dump({'stages': [{'stage': n, 'n': v, 'denominator': d} for n, v, d in stages],
           'marginal_counts': marg,
           'candidate_space_n': len(gene_rows),
           'expected_under_independence': prod * len(gene_rows),
           'observed_survivors': len([g for g, rs in gene_rows.items()
                                      if any(r['admitted'] for r in rs)]),
           'phi': [{'a': a, 'b': b, 'phi': None if v != v else v} for a, b, v in phis],
           'weak_switch_contrast_hypotheses': sorted(
               r['hypothesis_id'] for r in rows if r['C4_weak_switch_contrast_available']),
           'n_observables_curated': len(OBS),
           'n_observables_strict_pass': len(STRICT_OBS)},
          open(os.path.join(T1, 'T3-Q6-funnel.json'), 'w', encoding='utf-8'), indent=1)

with open(os.path.join(T1, 'T3-Q6-funnel.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['stage', 'criterion', 'n_genes_surviving', 'denominator',
                'pass_rate_pct'])
    for n, v, d in stages:
        w.writerow([n.split(' ')[0], n.split(' ', 2)[1] if ':' in n else '',
                    v, d, round(100.0 * v / d, 3) if d else ''])

print()
print('weak (switch-contrast) near-miss hypotheses:',
      sorted(r['hypothesis_id'] for r in rows if r['C4_weak_switch_contrast_available']))
print('genes surviving C1+C2:',
      sorted({r['initiating_gene'] for r in rows
              if r['C1_all_steps_named'] and r['C2_purchasable_step']}))
