"""Count the rows a geometry rule could even fire on. Read-only; no LFC used for fitting.
Usage: python -P count_geom.py <features_dir>
"""
import csv, sys, os
from collections import Counter, defaultdict

d = sys.argv[1]
feat = os.path.join(d, "residue_features.csv")
ann = os.path.join(d, "residue_annotation.csv")

# annotation: (gene,position) -> phi,psi,rsa,plddt,ss
A = {}
with open(ann, newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        A[(r["gene"], r["position"])] = r

with open(feat, newline="", encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh))

print("feature rows:", len(rows))
mis = [r for r in rows if r["is_stop_gain"] == "False" and r["alt_aa"] not in ("*", "")]
print("missense rows (gene x cell_line x change):", len(mis))

# distinct changes
dc = set((r["gene"], r["position"], r["ref_aa"], r["alt_aa"]) for r in mis)
print("distinct missense changes:", len(dc))

subs = Counter((r["ref_aa"], r["alt_aa"]) for r in mis)
print("distinct substitution types in missense rows:", len(subs))
print("top 15:", subs.most_common(15))
print("ref aas used:", "".join(sorted(set(a for a, b in subs))))
print("alt aas introduced:", "".join(sorted(set(b for a, b in subs))))

def num(x):
    try:
        return float(x)
    except Exception:
        return None

# phi/psi coverage over missense rows
have_phi = 0
pos_phi = 0
for r in mis:
    a = A.get((r["gene"], r["position"]))
    if not a:
        continue
    p = num(a.get("phi_deg", ""))
    if p is not None:
        have_phi += 1
        if p > 0:
            pos_phi += 1
print("missense rows with a predicted phi:", have_phi, "of", len(mis))
print("  of those, phi > 0:", pos_phi)

def tally(name, pred):
    rws = [r for r in mis if pred(r)]
    ch = set((r["gene"], r["position"], r["ref_aa"], r["alt_aa"]) for r in rws)
    gn = set(r["gene"] for r in rws)
    print(f"{name}: rows={len(rws)} distinct_changes={len(ch)} genes={len(gn)}")
    return rws

def geom(r, key):
    a = A.get((r["gene"], r["position"]))
    return num(a.get(key, "")) if a else None

def plddt_ok(r, floor=70.0):
    v = geom(r, "plddt")
    return v is not None and v >= floor

print("\n--- GLYCINE LOST ---")
tally("G lost (any)", lambda r: r["ref_aa"] == "G")
tally("G lost, phi known", lambda r: r["ref_aa"] == "G" and geom(r, "phi_deg") is not None)
tally("G lost, phi > 0", lambda r: r["ref_aa"] == "G" and (geom(r, "phi_deg") or -999) > 0)
tally("G lost, phi > 0, plddt>=70", lambda r: r["ref_aa"] == "G" and (geom(r, "phi_deg") or -999) > 0 and plddt_ok(r))
for lo, hi in [(20, 100), (30, 90), (40, 80), (45, 75)]:
    tally(f"G lost, phi in [{lo},{hi}]", lambda r, lo=lo, hi=hi: r["ref_aa"] == "G" and (geom(r, "phi_deg") is not None) and lo <= geom(r, "phi_deg") <= hi)

print("\n--- PROLINE LOST ---")
tally("P lost (any)", lambda r: r["ref_aa"] == "P")
tally("P lost, plddt>=70", lambda r: r["ref_aa"] == "P" and plddt_ok(r))
sc = Counter(A[(r["gene"], r["position"])]["approx_secondary_structure"]
             for r in mis if r["ref_aa"] == "P" and (r["gene"], r["position"]) in A)
print("  P-lost by approx secondary structure:", sc.most_common())
# proline ring constrains the PRECEDING residue's psi -> check i-1 exists
has_prev = 0
for r in mis:
    if r["ref_aa"] != "P":
        continue
    prev = A.get((r["gene"], str(int(r["position"]) - 1)))
    if prev and num(prev.get("psi_deg", "")) is not None:
        has_prev += 1
print("  P-lost rows with a predicted psi at residue i-1:", has_prev)

print("\n--- BETA-BRANCH INTRODUCED ---")
for aa in "VIT":
    tally(f"-> {aa}", lambda r, aa=aa: r["alt_aa"] == aa)
tally("-> V/I/T (beta-branched)", lambda r: r["alt_aa"] in ("V", "I", "T"))
hel = tally("-> V/I/T inside approx helix",
            lambda r: r["alt_aa"] in ("V", "I", "T") and (r["gene"], r["position"]) in A
            and "helix" in A[(r["gene"], r["position"])]["approx_secondary_structure"].lower())

print("\n--- secondary structure vocabulary ---")
print(Counter(a["approx_secondary_structure"] for a in A.values()).most_common())

print("\n--- GLY INTRODUCED / PRO INTRODUCED (should be 0) ---")
tally("-> G", lambda r: r["alt_aa"] == "G")
tally("-> P", lambda r: r["alt_aa"] == "P")
tally("-> A", lambda r: r["alt_aa"] == "A")

print("\n--- charged buried ---")
tally("alt in DEKR, rsa<0.25",
      lambda r: r["alt_aa"] in "DEKR" and (num(r["rsa"]) is not None) and num(r["rsa"]) < 0.25)
tally("E->K buried", lambda r: (r["ref_aa"], r["alt_aa"]) == ("E", "K") and (num(r["rsa"]) is not None) and num(r["rsa"]) < 0.25)

print("\n--- cavity / bulk removed ---")
tally("volume_delta <= -40 (bulk removed)",
      lambda r: (num(r["volume_delta_A3"]) is not None) and num(r["volume_delta_A3"]) <= -40)
tally("volume_delta <= -40 and buried",
      lambda r: (num(r["volume_delta_A3"]) is not None) and num(r["volume_delta_A3"]) <= -40
      and (num(r["rsa"]) is not None) and num(r["rsa"]) < 0.25)
tally("volume_delta >= +40 and buried",
      lambda r: (num(r["volume_delta_A3"]) is not None) and num(r["volume_delta_A3"]) >= 40
      and (num(r["rsa"]) is not None) and num(r["rsa"]) < 0.25)

print("\n--- genes / cell lines ---")
print("genes:", len(set(r["gene"] for r in mis)))
print("cell lines:", Counter(r["cell_line"] for r in mis).most_common())
print("n_guides==1 fraction:", sum(1 for r in mis if r["n_guides"] == "1") / len(mis))
