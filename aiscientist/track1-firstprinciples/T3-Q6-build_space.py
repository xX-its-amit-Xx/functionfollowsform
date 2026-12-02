"""Build the Q6 candidate space and the charter's lookup tables.

Run as:  python -P build_space.py <raw_dir> <repo_dir> <curated_dir>
raw_dir holds DOWNLOADED (untrusted) Reactome/HGNC json. This script lives elsewhere.
"""
import csv
import json
import os
import sys

raw, repo, curated = sys.argv[1], sys.argv[2], sys.argv[3]
out = os.path.join(repo, 'aiscientist', 'track1-firstprinciples')

# ---------------------------------------------------------------- HGNC
hg = json.load(open(os.path.join(raw, 'hgnc_coding.json'), encoding='utf-8'))
docs = hg['response']['docs']
hgnc_symbols = sorted({d['symbol'] for d in docs})
print('HGNC numFound', hg['response']['numFound'], 'docs', len(docs),
      'distinct symbols', len(hgnc_symbols))
with open(os.path.join(out, 'T3-Q6-hgnc_protein_coding.csv'), 'w', newline='',
          encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['hgnc_id', 'symbol', 'locus_group_queried', 'retrieved', 'source'])
    for d in docs:
        w.writerow([d.get('hgnc_id', ''), d['symbol'], 'protein-coding gene',
                    '2026-12-02', 'rest.genenames.org/search/locus_group'])

# ---------------------------------------------------------------- Reactome routes
ROUTES = {
    'R-HSA-5357769': ('extrinsic', 'Caspase activation via extrinsic apoptotic signalling pathway'),
    'R-HSA-109606': ('intrinsic', 'Intrinsic Pathway for Apoptosis'),
    'R-HSA-75153': ('execution', 'Apoptotic execution phase'),
    'R-HSA-169911': ('regulation', 'Regulation of Apoptosis'),
    'R-HSA-5213460': ('necroptosis', 'RIPK1-mediated regulated necrosis'),
    'R-HSA-5620971': ('pyroptosis', 'Pyroptosis'),
}

gene_routes = {}   # symbol -> set of route keys
gene_uniprot = {}  # symbol -> uniprot acc
non_protein = 0
for stid, (key, name) in ROUTES.items():
    p = json.load(open(os.path.join(raw, 'part_%s.json' % stid), encoding='utf-8'))
    syms = set()
    for entry in p:
        for ref in entry.get('refEntities', []):
            # this endpoint gives stId 'uniprot:<acc>' and displayName
            # 'UniProt:<acc> <GENESYMBOL>'; nothing else identifies the protein
            if not str(ref.get('stId', '')).startswith('uniprot:'):
                non_protein += 1
                continue
            dn = ref.get('displayName', '')
            parts = dn.split()
            if len(parts) < 2:
                continue
            sym = parts[-1]
            syms.add(sym)
            gene_uniprot.setdefault(sym, ref.get('identifier', ''))
    for s in syms:
        gene_routes.setdefault(s, set()).add(key)
    print('route %-12s %s  genes=%d' % (key, stid, len(syms)))

print('distinct UniProt-referenced gene symbols under PCD:', len(gene_routes))
in_hgnc = {g for g in gene_routes if g in set(hgnc_symbols)}
print('of those, matching an HGNC protein-coding symbol:', len(in_hgnc))
print('NOT matching HGNC (alias/obsolete/non-human):',
      sorted(set(gene_routes) - in_hgnc)[:40])

# ---------------------------------------------------------------- panel + assays
panel = sorted({r['gene'] for r in csv.DictReader(
    open(os.path.join(curated, 'per_gene_summary.csv'), encoding='utf-8'))})
cat = json.load(open(os.path.join(repo, 'assays', 'catalogue.json'), encoding='utf-8'))
assay_genes = sorted(cat['genes_with_score_set'])
assay_unusable = sorted(cat['genes_with_no_usable_rows'])
print('panel', len(panel), 'assay score sets', assay_genes, 'unusable', assay_unusable)
print('assay genes NOT in panel:', sorted(set(assay_genes) - set(panel)))

# ---------------------------------------------------------------- reachable substitutions
CODONS = {}
bases = 'TCAG'
aas = ('FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')
i = 0
for b1 in bases:
    for b2 in bases:
        for b3 in bases:
            CODONS[b1 + b2 + b3] = aas[i]
            i += 1

def one_nt_neighbours(cod):
    for pos in range(3):
        for b in 'ACGT':
            if b != cod[pos]:
                yield cod[:pos] + b + cod[pos + 1:], cod[pos], b

cbe = set()       # (ref_aa, alt_aa) reachable by C->T on either strand
comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
all_ordered = set()
for cod, aa in CODONS.items():
    if aa == '*':
        continue
    for ncod, frm, to in one_nt_neighbours(cod):
        naa = CODONS[ncod]
        if naa == '*' or naa == aa:
            continue
        all_ordered.add((aa, naa))
        # cytosine base editor: C->T on the sense strand, or G->A on the sense
        # strand (which is C->T read on the antisense strand)
        if (frm, to) in (('C', 'T'), ('G', 'A')):
            cbe.add((aa, naa))
print('ordered substitutions (1-nt reachable):', len(all_ordered), 'CBE-reachable:', len(cbe))
with open(os.path.join(out, 'T3-Q6-reachable_substitutions.csv'), 'w', newline='',
          encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['ref_aa', 'alt_aa', 'editor_class', 'nt_change_on_sense_strand',
                'computed_or_observed', 'source'])
    for a, b in sorted(cbe):
        nts = []
        for cod, aa in CODONS.items():
            if aa != a:
                continue
            for ncod, frm, to in one_nt_neighbours(cod):
                if CODONS[ncod] == b and (frm, to) in (('C', 'T'), ('G', 'A')):
                    nts.append('%s>%s in %s' % (frm, to, cod))
        w.writerow([a, b, 'cytosine base editor (BE3/BE4)', ';'.join(sorted(set(nts))),
                    'computed', 'standard genetic code; analysis/codon_reach.py logic re-run here'])

# ---------------------------------------------------------------- menu coverage
MENU = ['be_screen', 'be_guide', 'edit_efficiency', 'assay:abundance',
        'assay:activity', 'assay:binding:<PARTNER>', 'dms_region']
rows = []
for g in sorted(set(panel) | set(assay_genes)):
    for ev in MENU:
        if ev in ('be_screen', 'be_guide'):
            avail = g in panel
            src = 'C:/Temp/ffff/curated/per_gene_summary.csv (47 panel genes)'
        elif ev == 'edit_efficiency':
            avail = False
            src = 'DECISIONS.md D-051: no editing-efficiency readout exists in Hanna 2021'
        elif ev == 'dms_region':
            avail = g in assay_genes and g not in assay_unusable
            src = 'assays/catalogue.json genes_with_score_set'
        else:
            avail = g in assay_genes and g not in assay_unusable
            src = 'assays/catalogue.json genes_with_score_set'
        rows.append([g, ev, avail, g in panel, g in assay_genes, src])
with open(os.path.join(out, 'T3-Q6-menu_coverage.csv'), 'w', newline='',
          encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['gene', 'evidence_type', 'available', 'in_be_panel_47',
                'has_mave_score_set', 'source'])
    w.writerows(rows)
print('menu_coverage rows', len(rows))

# ---------------------------------------------------------------- intersections
panel_pcd = sorted(set(panel) & set(gene_routes))
print('PANEL n PCD:', len(panel_pcd), panel_pcd)
for g in panel_pcd:
    print('   ', g, sorted(gene_routes[g]), gene_uniprot.get(g))

json.dump({'hgnc_n': hg['response']['numFound'],
           'pcd_genes': sorted(gene_routes),
           'pcd_in_hgnc': sorted(in_hgnc),
           'gene_routes': {k: sorted(v) for k, v in gene_routes.items()},
           'gene_uniprot': gene_uniprot,
           'panel': panel,
           'assay_genes': assay_genes,
           'assay_unusable': assay_unusable,
           'cbe_reachable': sorted(['%s>%s' % p for p in cbe])},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'space.json'),
               'w', encoding='utf-8'), indent=1)
print('wrote space.json')
