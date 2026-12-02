import sys, csv, os
from Bio.Data.CodonTable import standard_dna_table as T
from collections import Counter
code = {c: a for c, a in T.forward_table.items()}
aas = sorted(set(code.values()))
def cbe(c):
    # C->T on sense, or G->A on antisense (= G->A on sense read)
    out=set()
    for i,b in enumerate(c):
        if b=='C': out.add(c[:i]+'T'+c[i+1:])
        if b=='G': out.add(c[:i]+'A'+c[i+1:])
    return out
reach=set()
for c,a in code.items():
    for c2 in cbe(c):
        b=code.get(c2)
        if b and b!=a: reach.add((a,b))
print("CBE-reachable ordered substitutions:", len(reach))
d=sys.argv[1]
with open(os.path.join(d,"residue_features.csv"),newline="",encoding="utf-8") as fh:
    rows=[r for r in csv.DictReader(fh) if r["is_stop_gain"]=="False" and r["alt_aa"] not in ("*","")]
obs=Counter((r["ref_aa"],r["alt_aa"]) for r in rows)
print("observed:",len(obs))
print("observed NOT in CBE-reachable:",sorted(set(obs)-reach), [obs[k] for k in sorted(set(obs)-reach)])
print("CBE-reachable NEVER observed:",sorted(reach-set(obs)))
print("\nfull observed table (ref->alt, rows):")
for (a,b),n in obs.most_common(): print(f"  {a}->{b} {n}")
