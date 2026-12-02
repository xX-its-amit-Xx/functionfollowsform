"""Which of the parsed binding rows name a substitution our CYTOSINE base editors could make?
A cytosine base editor deaminates C to U, read as T, on whichever strand the guide leaves
single-stranded. On the coding strand that is C->T; on the template strand the coding strand
reads G->A. So reachable = one codon position changed C->T or G->A."""
import csv, sys, collections
from itertools import product

B = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: AAS[i] for i, (a, b, c) in enumerate(product(B, B, B))}

reach = collections.defaultdict(set)   # ref_aa -> {alt_aa}
for cod, ref in CODE.items():
    if ref == "*":
        continue
    for i, ch in enumerate(cod):
        for frm, to in (("C", "T"), ("G", "A")):
            if ch == frm:
                alt = CODE[cod[:i] + to + cod[i + 1:]]
                if alt != ref:
                    reach[ref].add(alt)
pairs = {(r, a) for r, s in reach.items() for a in s}
print("distinct ref->alt amino-acid pairs reachable by one C->T or G->A:",
      len({(r, a) for r, a in pairs if a != '*'}), "(plus", len({(r,a) for r,a in pairs if a=='*'}), "to stop)")
print("proline ever INTRODUCED?", any(a == 'P' for r, a in pairs))
print("charge flips E->K reachable?", ('E', 'K') in pairs, " K->E?", ('K', 'E') in pairs,
      " D->K?", ('D', 'K') in pairs, " R->E?", ('R', 'E') in pairs)

rows = list(csv.DictReader(open(sys.argv[1])))
ok = [r for r in rows if (r['ref_aa'], r['alt_aa']) in pairs]
ala = [r for r in rows if r['alt_aa'] == 'A']
print("\nparsed binding rows:", len(rows))
print("  alanine substitutions (classic alanine scan):", len(ala),
      f"({100*len(ala)/len(rows):.0f}%)")
print("  reachable by a cytosine base editor:", len(ok), f"({100*len(ok)/len(rows):.0f}%)")
print("  distinct reachable CHANGES:", len({(r['gene'], r['position'], r['ref_aa'], r['alt_aa']) for r in ok}))
print("  genes with >=1 reachable row:", sorted({r['gene'] for r in ok}))
print("\n  the reachable ones, gene/pos/change/partner/value:")
for r in sorted(ok, key=lambda z: (z['gene'], int(z['position']))):
    print(f"    {r['gene']:7s} {r['ref_aa']}{r['position']:>5s}{r['alt_aa']}  {r['readout']:18s} {r['value']:>3s}")
