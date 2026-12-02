"""Does a cytosine base editor reach more than 26 of the 380 ordered substitutions?

D-015 addendum computed 26 by allowing ONE nucleotide change per codon. A cytosine
base editor's deaminase acts on a single-stranded window of about five bases, and
every cytosine in that window is a substrate, so two or three cytosines in one codon
can be converted in one editing event (the classic tandem CC->TT). This script
recomputes the reach allowing any non-empty subset of same-strand targets within one
codon, and compares all three sets against what the screen actually contains.
"""
import csv
import json
import sys
from itertools import combinations

bases = 'TCAG'
aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODONS = {}
i = 0
for b1 in bases:
    for b2 in bases:
        for b3 in bases:
            CODONS[b1 + b2 + b3] = aas[i]
            i += 1

single, tandem_adj, tandem_any = set(), set(), set()
detail = {}
for cod, aa in CODONS.items():
    if aa == '*':
        continue
    for strand, frm, to in (('sense', 'C', 'T'), ('antisense', 'G', 'A')):
        pos = [k for k in range(3) if cod[k] == frm]
        for n in range(1, len(pos) + 1):
            for sub in combinations(pos, n):
                new = list(cod)
                for k in sub:
                    new[k] = to
                naa = CODONS[''.join(new)]
                if naa == '*' or naa == aa:
                    continue
                pair = (aa, naa)
                if n == 1:
                    single.add(pair)
                adj = all(sub[j + 1] - sub[j] == 1 for j in range(len(sub) - 1))
                if adj:
                    tandem_adj.add(pair)
                tandem_any.add(pair)
                detail.setdefault(pair, set()).add(
                    '%s>%s %s strand, %d base(s) in codon %s' % (cod, ''.join(new),
                                                                 strand, n, cod))

print('ordered substitutions reachable by a CYTOSINE base editor:')
print('  1 base per codon (D-015 addendum\'s measure):      %d' % len(single))
print('  adjacent run of 1-3 bases in one codon:            %d' % len(tandem_adj))
print('  any subset of same-strand bases in one codon:      %d' % len(tandem_any))
print('  added by allowing a tandem run: %s'
      % sorted('%s>%s' % p for p in (tandem_adj - single)))
print('  added by allowing non-adjacent too: %s'
      % sorted('%s>%s' % p for p in (tandem_any - tandem_adj)))

# charge flips and proline, re-tested against the widened set
flips = [('D', 'K'), ('D', 'R'), ('E', 'K'), ('E', 'R'),
         ('K', 'D'), ('K', 'E'), ('R', 'D'), ('R', 'E')]
print()
print('charge flips reachable under the widened set: %s'
      % [('%s>%s' % f) for f in flips if f in tandem_any])
print('any substitution that INTRODUCES proline: %s'
      % sorted('%s>%s' % p for p in tandem_any if p[1] == 'P'))

obs = set()
cnt = {}
path = sys.argv[1]
for r in csv.DictReader(open(path, encoding='utf-8')):
    if r['verdict'] == 'measured' and 'Missense' in r['category']:
        p = (r['ref_aa'], r['alt_aa'])
        obs.add(p)
        cnt[p] = cnt.get(p, 0) + 1
print()
print('observed in the screen (measured missense): %d distinct pairs' % len(obs))
print('  observed but OUTSIDE the 1-base set: %s'
      % sorted('%s>%s(n=%d)' % (p[0], p[1], cnt[p]) for p in (obs - single)))
print('  observed but outside the adjacent-tandem set: %s'
      % sorted('%s>%s' % p for p in (obs - tandem_adj)))
print('  in the 1-base set but never observed: %s'
      % sorted('%s>%s' % p for p in (single - obs)))
print('  in the adjacent-tandem set but never observed: %d pairs: %s'
      % (len(tandem_adj - obs), sorted('%s>%s' % p for p in (tandem_adj - obs))))

out = sys.argv[2]
with open(out, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['ref_aa', 'alt_aa', 'reachable_1_base', 'reachable_adjacent_tandem',
                'reachable_any_same_strand_subset', 'observed_in_screen',
                'n_measured_missense_rows', 'codon_routes', 'computed_or_observed'])
    for p in sorted(tandem_any | obs):
        w.writerow([p[0], p[1], p in single, p in tandem_adj, p in tandem_any,
                    p in obs, cnt.get(p, 0),
                    ';'.join(sorted(detail.get(p, []))[:6]),
                    'computed (reach) + observed (screen)'])
print('wrote', out)
