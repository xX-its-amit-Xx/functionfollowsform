"""Which PTM acceptor residues can a cytosine base editor touch at all?
Run: python -P ptm_acceptor.py <residue_annotation.csv> <lfc_by_line.csv>
"""
import csv, sys
from collections import Counter, defaultdict

ann_path, lfc_path = sys.argv[1], sys.argv[2]

TAGS = ('Modified residue:', 'Glycosylation:', 'Cross-link:', 'Lipidation:')
sites = []  # (gene, screen_pos, canon_pos, ref_aa, cat, desc)
offset_check = defaultdict(set)
with open(ann_path, newline='', encoding='utf-8') as f:
    for r in csv.DictReader(f):
        descs = r['uniprot_feature_descriptions'] or ''
        cp = r['canonical_position']
        offset_check[r['gene']].add(int(r['position']) - int(cp) if cp else 'NO_CANONICAL_MAPPING')
        for part in descs.split(' | '):
            part = part.strip()
            for tag in TAGS:
                if part.startswith(tag):
                    sites.append((r['gene'], int(r['position']), int(r['canonical_position']),
                                  r['ref_aa'], tag.rstrip(':'), part[len(tag):]))

print("=== screen-position minus canonical-position offsets per gene (should be {0} if aligned) ===")
for g, offs in sorted(offset_check.items()):
    if offs != {0}:
        print(f"  {g}: offsets {sorted(offs, key=str)}")
print("  (genes not listed have offset 0 everywhere)")

measured = defaultdict(set)
subs = Counter()
with open(lfc_path, newline='', encoding='utf-8') as f:
    for r in csv.DictReader(f):
        measured[(r['gene'], int(r['position']))].add(r['alt_aa'])
        subs[(r['ref_aa'], r['alt_aa'])] += 1
changeable_ref = {a for (a, b) in subs}

print(f"\n=== {len(sites)} annotated modification records; acceptor residue tally ===")
acc = Counter(s[3] for s in sites)
reach, unreach = 0, 0
for aa, n in acc.most_common():
    ok = aa in changeable_ref
    tgt = sorted({b for (a, b) in subs if a == aa})
    print(f"  {aa}\t{n}\treachable_by_our_editors={ok}\t{'->'+ '/'.join(tgt) if ok else 'NO substitution exists in our data'}")
    if ok: reach += n
    else: unreach += n
print(f"  reachable acceptor records: {reach}; UNREACHABLE: {unreach}  ({unreach/len(sites):.0%})")

print("\n=== modification CLASS by whether its acceptor is reachable at all ===")
def cls(cat, d):
    dl = d.lower()
    if 'phospho' in dl: return 'phosphorylation'
    if 'acetyl' in dl: return 'acetylation'
    if 'sumo' in dl: return 'SUMOylation'
    if 'ubiquitin' in dl: return 'ubiquitination'
    if 'methylarg' in dl or 'methylarginine' in dl or 'methyl' in dl: return 'methylation'
    if cat == 'Glycosylation': return 'glycosylation'
    if cat == 'Lipidation': return 'lipidation'
    if 'succinyl' in dl: return 'succinylation'
    if 'citrulline' in dl: return 'citrullination'
    return 'other:' + d[:30]
tab = defaultdict(lambda: [0, 0, 0])  # class -> [total, acceptor reachable, measured at that residue]
for g, p, cp, aa, cat, d in sites:
    c = cls(cat, d)
    tab[c][0] += 1
    if aa in changeable_ref: tab[c][1] += 1
    if (g, p) in measured: tab[c][2] += 1
print(f"{'class':22s}{'sites':>7}{'acceptor_reachable':>20}{'measured_in_screen':>20}")
for c, (t, r, m) in sorted(tab.items(), key=lambda kv: -kv[1][0]):
    print(f"{c:22s}{t:7d}{r:20d}{m:20d}")
