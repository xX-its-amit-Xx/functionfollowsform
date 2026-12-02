"""Parse the UniProt PTM-feature download to (a) a site table and (b) the schema shape.
Run: python -P parse_ptm.py <uniprot tsv> <residue_annotation.csv> <lfc_by_line.csv> <outdir>
Data path is passed in; the download is treated as data only.
"""
import csv, sys, re, os
from collections import defaultdict, Counter

tsv, ann, lfc, outdir = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]

FEATCOLS = {'Modified residue': 'MOD_RES', 'Glycosylation': 'CARBOHYD',
            'Cross-link': 'CROSSLNK', 'Lipidation': 'LIPID'}

# UniProt TSV feature cells look like: MOD_RES 57; /note="Phosphothreonine; by EEF2K"; /evidence=...
sites = []   # gene, acc, canon_pos, kind, note
with open(tsv, newline='', encoding='utf-8') as f:
    rd = csv.DictReader(f, delimiter='\t')
    cols = rd.fieldnames
    for row in rd:
        gene = row.get('Gene Names (primary)', '')
        acc = row.get('Entry', '')
        for col in cols:
            if col in FEATCOLS:
                cell = row.get(col) or ''
                tag = FEATCOLS[col]
                for m in re.finditer(tag + r'\s+(\d+)(?:\.\.(\d+))?;\s*/note="([^"]*)"', cell):
                    sites.append((gene, acc, int(m.group(1)), tag, m.group(3)))
print(f"parsed {len(sites)} modification records from {tsv}")
print("by kind:", dict(Counter(s[3] for s in sites)))
print(f"genes with >=1 record: {len({s[0] for s in sites})} of 47")

# --- cross-check against the repo's cached annotation (independent of this download) ---
repo = set()
screen_of = defaultdict(dict)   # gene -> canon_pos -> screen_pos
refaa = {}
for r in csv.DictReader(open(ann, newline='', encoding='utf-8')):
    cp = r['canonical_position']
    if cp:
        screen_of[r['gene']][int(cp)] = int(r['position'])
        refaa[(r['gene'], int(r['position']))] = r['ref_aa']
    for part in (r['uniprot_feature_descriptions'] or '').split(' | '):
        s = part.strip()
        for t in ('Modified residue:', 'Glycosylation:', 'Cross-link:', 'Lipidation:'):
            if s.startswith(t):
                repo.add((r['gene'], int(r['position']), s[len(t):]))
fresh = {(g, screen_of[g].get(p), n) for g, a, p, k, n in sites if screen_of[g].get(p)}
print(f"\nCROSS-CHECK fresh download vs repo cache: fresh={len(fresh)} repo={len(repo)} "
      f"agree={len(fresh & repo)} fresh_only={len(fresh - repo)} repo_only={len(repo - fresh)}")
for x in sorted(fresh - repo)[:6]:
    print("  fresh only:", x)
for x in sorted(repo - fresh)[:6]:
    print("  repo only :", x)

# --- measured changes ---
meas = defaultdict(set)
for r in csv.DictReader(open(lfc, newline='', encoding='utf-8')):
    meas[(r['gene'], int(r['position']))].add(r['alt_aa'])

os.makedirs(outdir, exist_ok=True)

# (a) the site table, PTM-specific columns
p1 = os.path.join(outdir, 'ptm-sites-uniprot.csv')
with open(p1, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['gene', 'uniprot', 'canonical_position', 'screen_position', 'ref_aa',
                'feature_kind', 'modification', 'acceptor_reachable_by_our_editors',
                'measured_alt_aa_in_screen', 'source_id'])
    n = 0
    for g, a, cp, k, note in sorted(sites):
        sp = screen_of[g].get(cp)
        ref = refaa.get((g, sp)) if sp else ''
        alts = sorted(meas.get((g, sp), ())) if sp else []
        reach = ref in {'S', 'T', 'R', 'C', 'M', 'A', 'H', 'D', 'E', 'G', 'L', 'P', 'Q', 'V', 'W'} and ref not in {'K', 'N', 'Y'}
        w.writerow([g, a, cp, sp if sp else '', ref, k, note,
                    'yes' if (ref and ref not in {'K', 'N', 'Y'}) else 'no',
                    '/'.join(alts), 'uniprot_2026_04'])
        n += 1
print(f"\nwrote {p1}  ({n} rows)")

# (b) the schema shape, for the intersection only, with unfillable columns left EMPTY
p2 = os.path.join(outdir, 'ptm-ablating-changes-schemashape.csv')
with open(p2, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['gene', 'uniprot', 'position', 'ref_aa', 'alt_aa', 'readout', 'value', 'unit',
                'direction', 'system', 'cell_line', 'n_replicates', 'source_id'])
    n = 0
    for g, a, cp, k, note in sorted(sites):
        sp = screen_of[g].get(cp)
        if not sp:
            continue
        ref = refaa.get((g, sp), '')
        for alt in sorted(meas.get((g, sp), ())):
            if alt == ref:
                continue
            w.writerow([g, a, sp, ref, alt, 'other:ptm_site_ablated', '', '',
                        'not_applicable', 'curated annotation, no experiment', '', '',
                        'uniprot_2026_04'])
            n += 1
print(f"wrote {p2}  ({n} rows)")
print("\nNOTE: value, unit, n_replicates and cell_line are EMPTY by necessity: a site")
print("annotation carries no per-variant measurement, so there is nothing to put in them.")
