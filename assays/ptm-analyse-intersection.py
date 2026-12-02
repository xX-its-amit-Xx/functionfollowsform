"""PTM site x screen-measured-change intersection, from files already in the repo.
Run: python -P ptm_intersect.py <residue_annotation.csv> <lfc_by_line.csv>
"""
import csv, sys, re
from collections import defaultdict, Counter

ann_path, lfc_path = sys.argv[1], sys.argv[2]

# --- 1. modified residues from UniProt features already parsed into the repo ---
mods = {}  # (gene, position) -> list of mod descriptions
numbering = {}
with open(ann_path, newline='', encoding='utf-8') as f:
    for r in csv.DictReader(f):
        types = r['uniprot_feature_types'] or ''
        descs = r['uniprot_feature_descriptions'] or ''
        key = (r['gene'], int(r['position']))
        numbering[r['gene']] = (r['uniprot_accession'], r['screen_numbering_is_canonical'])
        got = []
        for part in descs.split(' | '):
            part = part.strip()
            for tag in ('Modified residue:', 'Glycosylation:', 'Cross-link:', 'Lipidation:'):
                if part.startswith(tag):
                    got.append((tag.rstrip(':'), part[len(tag):], r['ref_aa']))
        if got:
            mods[key] = got

print("=== modified/glyco/crosslink residues annotated, by gene ===")
by_gene = Counter(g for (g, p) in mods)
for g, n in sorted(by_gene.items()):
    print(f"{g}\t{n}")
print(f"TOTAL genes with >=1 annotated modified residue: {len(by_gene)} of 47")
print(f"TOTAL annotated modified residues: {len(mods)}")

# modification type tally
typ = Counter()
for v in mods.values():
    for cat, d, aa in v:
        typ[(cat, d)] += 1
print("\n=== modification kinds (top 40) ===")
for (cat, d), n in typ.most_common(40):
    print(f"{n}\t{cat}\t{d}")

# --- 2. measured changes ---
measured = defaultdict(set)   # (gene,pos) -> set(alt_aa)
refaa = {}
subs = Counter()
with open(lfc_path, newline='', encoding='utf-8') as f:
    for r in csv.DictReader(f):
        k = (r['gene'], int(r['position']))
        measured[k].add(r['alt_aa'])
        refaa[k] = r['ref_aa']
        subs[(r['ref_aa'], r['alt_aa'])] += 1
print(f"\n=== screen: {len(measured)} measured positions, {sum(len(v) for v in measured.values())} distinct changes ===")
print("substitutions present (ref->alt, n rows):")
for (a, b), n in subs.most_common():
    print(f"  {a}->{b}\t{n}")

# which ref amino acids are ever changed?
refs_changed = Counter(a for (a, b) in subs)
print("\nref amino acids the screen ever changes:", ' '.join(sorted(refs_changed)))
print("ref amino acids NEVER changed:", ' '.join(sorted(set("ACDEFGHIKLMNPQRSTVWY") - set(refs_changed))))

# --- 3. the intersection ---
print("\n=== INTERSECTION: annotated modified residue AND a measured change at that residue ===")
hits = []
for k, v in sorted(mods.items()):
    if k in measured:
        for cat, d, aa in v:
            for alt in sorted(measured[k]):
                hits.append((k[0], k[1], refaa[k], alt, cat, d))
seen = set()
for g, p, ref, alt, cat, d in hits:
    row = (g, p, ref, alt, cat, d)
    if row in seen:
        continue
    seen.add(row)
    print(f"{g}\t{ref}{p}{alt}\t{cat}: {d}")
print(f"\nn intersection rows: {len(seen)}")
print("genes in the intersection:", ' '.join(sorted({h[0] for h in hits})))

# --- 4. does the change actually destroy the modifiable side chain? ---
# a modification needs its acceptor atom: S/T/Y hydroxyl, K/R amine, C thiol, N/Q amide for glyco
print("\n=== of those, how many change the acceptor residue to one that CANNOT carry it ===")
acceptor_ok = {'S': set('S'), 'T': set('T'), 'Y': set('Y'), 'K': set('K'), 'R': set('R'),
               'C': set('C'), 'N': set('N'), 'Q': set('Q'), 'H': set('H'), 'D': set('D'),
               'E': set('E'), 'M': set('M'), 'A': set('A'), 'G': set('G'), 'P': set('P')}
n_abl = 0
for g, p, ref, alt, cat, d in sorted(seen):
    keeps = alt in acceptor_ok.get(ref, set())
    if not keeps:
        n_abl += 1
print(f"ablating changes (acceptor residue replaced): {n_abl} of {len(seen)}")

# --- 5. per-gene counts of modified residues that fall at measured positions vs not ---
print("\n=== per gene: annotated mod residues / how many at a measured position ===")
for g in sorted(by_gene):
    tot = by_gene[g]
    at_meas = sum(1 for (gg, p) in mods if gg == g and (gg, p) in measured)
    acc, canon = numbering[g]
    print(f"{g}\t{acc}\tscreen_numbering_canonical={canon}\tmod_residues={tot}\tat_measured_position={at_meas}")

# --- 6. genes with NO annotated modified residue ---
allgenes = sorted({g for (g, p) in mods} | {g for (g, p) in measured})
print("\n=== genes with ZERO annotated modified residue in UniProt features ===")
print(' '.join(g for g in allgenes if g not in by_gene))
