"""Which amino-acid substitutions are reachable by (a) a base editor, (b) any single-nucleotide
change, (c) only codon-level saturation? Pure computation from the standard genetic code.
Base editors deaminate C->T and A->G on the strand they bind; read on the sense strand that is
also G->A and T->C. Run: python -P analysis/codon_reach.py"""
from itertools import product
B = "TCAG"
AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
CODON = {"".join(c): AA[i] for i, c in enumerate(product(B, repeat=3))}
# A cytosine base editor (CBE, e.g. BE3/BE4) makes C->T; read on the sense strand the same
# chemistry on the antisense strand is G->A. An adenine base editor (ABE) makes A->G, i.e. T->C
# read on the sense strand. Our Zenodo-4 screens are be3/be4 = CBE ONLY, so CBE is the real limit.
CBE = {("C", "T"), ("G", "A")}
ABE = {("A", "G"), ("T", "C")}
BE = CBE | ABE
CHG = {"D": -1, "E": -1, "K": 1, "R": 1}

aas = sorted(set(AA) - {"*"})
be_ok, snv_ok, cbe_ok = set(), set(), set()
for cod, a in CODON.items():
    if a == "*":
        continue
    for i, old in enumerate(cod):
        for new in B:
            if new == old:
                continue
            b = CODON[cod[:i] + new + cod[i + 1:]]
            if b == "*" or b == a:
                continue
            snv_ok.add((a, b))
            if (old, new) in BE:
                be_ok.add((a, b))
            if (old, new) in CBE:
                cbe_ok.add((a, b))
all_pairs = {(a, b) for a in aas for b in aas if a != b}
print(f"ordered amino-acid substitutions (no stops): {len(all_pairs)}")
print(f"  reachable by CBE only (our data): {len(cbe_ok):3d} ({100*len(cbe_ok)/len(all_pairs):.0f}%)")
print(f"  reachable by CBE + ABE together  : {len(be_ok):3d} ({100*len(be_ok)/len(all_pairs):.0f}%)")
print(f"  reachable by any 1-nt change    : {len(snv_ok):3d} ({100*len(snv_ok)/len(all_pairs):.0f}%)")
print(f"  need 2+ nt: codon saturation only: {len(all_pairs-snv_ok):3d} ({100*len(all_pairs-snv_ok)/len(all_pairs):.0f}%)")

flips = {(a, b) for a, b in all_pairs if a in CHG and b in CHG and CHG[a]*CHG[b] < 0}
print(f"\ncharge flips (D/E <-> K/R), {len(flips)} possible:")
for a, b in sorted(flips):
    where = ("CBE, in our data" if (a, b) in cbe_ok else
             "ABE only, NOT in our data" if (a, b) in be_ok else
             "1-nt change only (needs SNV saturation)" if (a, b) in snv_ok else "CODON SATURATION ONLY")
    print(f"  {a} -> {b}: {where}")

print("\nAmit's other example, small -> large (volume increase >= 60 A^3):")
VOL = {"G":60,"A":89,"S":89,"C":109,"D":111,"P":113,"N":114,"T":116,"E":138,"V":140,"Q":144,
       "H":153,"M":163,"I":167,"L":167,"K":169,"R":174,"F":190,"Y":194,"W":228}
big = {(a,b) for a,b in all_pairs if VOL[b]-VOL[a] >= 60}
print(f"  {len(big)} such substitutions; CBE (our data) reaches {len(big&cbe_ok)}, CBE+ABE {len(big&be_ok)}, "
      f"any 1-nt {len(big&snv_ok)}; {len(big-snv_ok)} need codon saturation")
for a, b in [("G","W"),("G","F"),("G","Y"),("A","W"),("S","W")]:
    where = ("CBE, in our data" if (a,b) in cbe_ok else "ABE only, NOT in our data" if (a,b) in be_ok else
             "1-nt change only (needs SNV saturation)" if (a,b) in snv_ok else "CODON SATURATION ONLY")
    print(f"  {a} -> {b}: {where}")
