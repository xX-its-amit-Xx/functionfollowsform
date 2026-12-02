"""PTM RECOGNITION-MOTIF intersection: changes that ablate a modification without touching
the acceptor residue. Sequences reconstructed from the repo's own residue table.
Run: python -P ptm_motif.py <residue_annotation.csv> <lfc_by_line.csv>
"""
import csv, sys
from collections import defaultdict, Counter

ann, lfc = sys.argv[1], sys.argv[2]

seq = defaultdict(dict)       # gene -> {screen_pos: ref_aa}
mods = defaultdict(list)      # (gene,pos) -> [(cat,desc)]
TAGS = ('Modified residue:', 'Glycosylation:', 'Cross-link:', 'Lipidation:')
for r in csv.DictReader(open(ann, newline='', encoding='utf-8')):
    g, p = r['gene'], int(r['position'])
    seq[g][p] = r['ref_aa']
    for part in (r['uniprot_feature_descriptions'] or '').split(' | '):
        s = part.strip()
        for t in TAGS:
            if s.startswith(t):
                mods[(g, p)].append((t.rstrip(':'), s[len(t):]))

meas = defaultdict(set)       # (gene,pos) -> {(ref,alt)}
for r in csv.DictReader(open(lfc, newline='', encoding='utf-8')):
    meas[(r['gene'], int(r['position']))].add((r['ref_aa'], r['alt_aa']))

def aa(g, p):
    return seq[g].get(p, '')

# ---------- 1. N-glycosylation sequon N-X-S/T: ablate by hitting the S/T at +2 ----------
print("=== N-GLYCOSYLATION SEQUON (N-X-S/T): change at the +2 serine/threonine ===")
print("The asparagine itself is unreachable (no K/N/Y substitution exists in our data),")
print("but the sequon dies if the S/T two residues later is replaced.")
n_seq = n_hit = 0
for (g, p), v in sorted(mods.items()):
    if not any(c == 'Glycosylation' and 'N-linked' in d and 'asparagine' in d for c, d in v):
        continue
    x, st = aa(g, p + 1), aa(g, p + 2)
    if st in 'ST' and x != 'P':
        n_seq += 1
        got = [(r, a) for (r, a) in sorted(meas.get((g, p + 2), set())) if a not in 'ST']
        if got:
            n_hit += 1
            for r, a in got:
                print(f"  {g}\tsequon N{p}-{x}{p+1}-{st}{p+2}\tmeasured change {r}{p+2}{a}  -> sequon destroyed")
print(f"  intact annotated sequons: {n_seq}; with a sequon-destroying measured change: {n_hit}")

# ---------- 2. proline-directed phosphosite S/T-P: ablate by hitting the +1 proline ----------
print("\n=== PROLINE-DIRECTED PHOSPHOSITE (S/T followed by P: the CDK / MAPK / GSK3 class) ===")
print("Changing the +1 proline destroys kinase recognition while leaving the hydroxyl intact.")
sp = sp_hit = 0
rows2 = []
for (g, p), v in sorted(mods.items()):
    if not any('Phospho' in d for c, d in v):
        continue
    if aa(g, p + 1) != 'P':
        continue
    sp += 1
    got = sorted(meas.get((g, p + 1), set()))
    direct = sorted(meas.get((g, p), set()))
    if got:
        sp_hit += 1
        for r, a in got:
            rows2.append((g, p, aa(g, p), a, 'P+1', bool(direct)))
            print(f"  {g}\t{aa(g,p)}{p}-P{p+1}\tmeasured P{p+1}{a}\t(acceptor itself also measured: {bool(direct)})")
print(f"  proline-directed phosphosites annotated: {sp}; with a measured change at the +1 proline: {sp_hit}")

# ---------- 3. basophilic phosphosite R-X-X-S/T (AKT / PKA / RSK class) ----------
print("\n=== BASOPHILIC PHOSPHOSITE (arginine at -3, the AKT / PKA / RSK class) ===")
print("Changing that arginine removes the positive charge the kinase reads; the acceptor survives.")
ba = ba_hit = 0
for (g, p), v in sorted(mods.items()):
    if not any('Phospho' in d for c, d in v):
        continue
    hits = []
    for off in (-3, -2, -5):
        if aa(g, p + off) == 'R':
            got = sorted((r, a) for (r, a) in meas.get((g, p + off), set()) if a != 'K')
            if got:
                hits.append((off, p + off, got))
    if any(aa(g, p + off) == 'R' for off in (-3, -2, -5)):
        ba += 1
    if hits:
        ba_hit += 1
        for off, pos, got in hits:
            for r, a in got:
                print(f"  {g}\t{aa(g,p)}{p} phosphosite, R{pos} at {off:+d}\tmeasured R{pos}{a}  -> charge lost")
print(f"  phosphosites with an arginine at -2/-3/-5: {ba}; with a measured change there: {ba_hit}")

# ---------- 4. O-glycosylation / O-GlcNAc on S or T: acceptor directly reachable ----------
print("\n=== O-LINKED GLYCOSYLATION on S/T: acceptor directly reachable ===")
for (g, p), v in sorted(mods.items()):
    if any(c == 'Glycosylation' and 'O-linked' in d for c, d in v):
        got = sorted((r, a) for (r, a) in meas.get((g, p), set()) if a not in 'ST')
        for r, a in got:
            print(f"  {g}\t{r}{p}{a}\t{[d for c,d in v if c=='Glycosylation']}")

# ---------- 5. lysine-creating changes next to nothing: candidate NEW acceptor sites ----------
print("\n=== CHANGES THAT CREATE A LYSINE (a new candidate ubiquitin/acetyl/SUMO acceptor) ===")
mk = Counter()
for (g, p), s in meas.items():
    for r, a in s:
        if a == 'K':
            mk[g] += 1
print(f"  distinct changes introducing K: {sum(mk.values())}, across {len(mk)} genes")
print("  top genes:", ', '.join(f'{g}:{n}' for g, n in mk.most_common(8)))
