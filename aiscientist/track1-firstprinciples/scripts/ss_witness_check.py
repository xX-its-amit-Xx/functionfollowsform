import csv,os,sys
from collections import Counter
d=sys.argv[1]
with open(os.path.join(d,"residue_features.csv"),newline="",encoding="utf-8") as fh:
    mis=[r for r in csv.DictReader(fh) if r["is_stop_gain"]=="False" and r["alt_aa"] not in ("*","")]
c=Counter()
for r in mis:
    ft=set(r["uniprot_feature_types"].split(";")) if r["uniprot_feature_types"] else set()
    for t in ("Helix","Beta strand","Turn"):
        if t in ft: c[t]+=1
    if ft & {"Helix","Beta strand","Turn"}: c["ANY experimental SS"]+=1
print("missense rows:",len(mis))
for k,v in c.items(): print(f"  {k}: {v} rows ({v/len(mis):.1%})")
# agreement between experimental SS and the phi/psi-derived column
A={}
with open(os.path.join(d,"residue_annotation.csv"),newline="",encoding="utf-8") as fh:
    for r in csv.DictReader(fh): A[(r["gene"],r["position"])]=r
pairs=Counter()
for r in mis:
    ft=set(r["uniprot_feature_types"].split(";")) if r["uniprot_feature_types"] else set()
    exp = "Helix" if "Helix" in ft else ("Beta strand" if "Beta strand" in ft else None)
    if not exp: continue
    a=A.get((r["gene"],r["position"]))
    if a: pairs[(exp,a["approx_secondary_structure"])]+=1
print("\nexperimental UniProt SS vs phi/psi-derived column (missense rows):")
for k,v in pairs.most_common(): print(f"  {k}: {v}")
# per rule class
for lab,pred in [("G lost",lambda r:r["ref_aa"]=="G"),("P lost",lambda r:r["ref_aa"]=="P"),("-> I",lambda r:r["alt_aa"]=="I")]:
    rws=[r for r in mis if pred(r)]
    n=sum(1 for r in rws if (set(r["uniprot_feature_types"].split(";")) if r["uniprot_feature_types"] else set()) & {"Helix","Beta strand","Turn"})
    print(f"{lab}: {n}/{len(rws)} rows have an experimental UniProt SS annotation")
