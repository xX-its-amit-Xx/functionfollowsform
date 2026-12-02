import sys,csv,os,statistics as st
from collections import Counter
d=sys.argv[1]
A={}
with open(os.path.join(d,"residue_annotation.csv"),newline="",encoding="utf-8") as fh:
    for r in csv.DictReader(fh): A[(r["gene"],r["position"])]=r
with open(os.path.join(d,"residue_features.csv"),newline="",encoding="utf-8") as fh:
    mis=[r for r in csv.DictReader(fh) if r["is_stop_gain"]=="False" and r["alt_aa"] not in ("*","")]
def n(x):
    try: return float(x)
    except: return None
def g(r,k):
    a=A.get((r["gene"],r["position"]));  return n(a.get(k,"")) if a else None
def summ(label,rws):
    rsa=[n(r["rsa"]) for r in rws if n(r["rsa"]) is not None]
    L=[n(r["protein_length"]) for r in rws]
    pl=[g(r,"plddt") for r in rws if g(r,"plddt") is not None]
    bur=sum(1 for v in rsa if v<0.25)/len(rsa) if rsa else 0
    print(f"{label}: n={len(rws)} meanRSA={st.mean(rsa):.3f} frac_buried={bur:.3f} meanLen={st.mean(L):.0f} meanpLDDT={st.mean(pl):.1f}")
summ("ALL missense", mis)
G=[r for r in mis if r["ref_aa"]=="G"]
summ("G lost (all)", G)
summ("G lost phi>0", [r for r in G if (g(r,"phi_deg") or -999)>0])
summ("G lost phi<=0", [r for r in G if g(r,"phi_deg") is not None and g(r,"phi_deg")<=0])
P=[r for r in mis if r["ref_aa"]=="P"]
summ("P lost (all)", P)
I=[r for r in mis if r["alt_aa"]=="I"]
summ("-> I", I)
# correlation phi>0 vs buried, over ALL rows with phi
rows=[r for r in mis if g(r,"phi_deg") is not None and n(r["rsa"]) is not None]
pos=[r for r in rows if g(r,"phi_deg")>0]
neg=[r for r in rows if g(r,"phi_deg")<=0]
print(f"\nALL rows with phi&rsa: n={len(rows)}")
print(f"  phi>0: n={len(pos)} frac_buried={sum(1 for r in pos if n(r['rsa'])<0.25)/len(pos):.3f}")
print(f"  phi<=0: n={len(neg)} frac_buried={sum(1 for r in neg if n(r['rsa'])<0.25)/len(neg):.3f}")
# phi>0 by residue identity: is positive phi mostly glycine? (physics says yes)
c=Counter(); tot=Counter()
for r in rows:
    tot[r["ref_aa"]]+=1
    if g(r,"phi_deg")>0: c[r["ref_aa"]]+=1
print("\nfraction of positions with phi>0, by ref residue (rows):")
for aa in sorted(tot, key=lambda a:-tot[a]):
    print(f"  {aa}: {c[aa]}/{tot[aa]} = {c[aa]/tot[aa]:.3f}")
# within-type variance of baseline features: show that charge/vol/hydro are constant per type
print("\nwithin-substitution-type spread of baseline features (should be 0):")
for key in ["charge_delta","volume_delta_A3","hydropathy_delta"]:
    bad=0
    for t in set((r["ref_aa"],r["alt_aa"]) for r in mis):
        vals=set(r[key] for r in mis if (r["ref_aa"],r["alt_aa"])==t)
        if len(vals)>1: bad+=1
    print(f"  {key}: substitution types with >1 distinct value: {bad}")
