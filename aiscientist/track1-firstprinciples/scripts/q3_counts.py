"""Q3 counts: beta-branch class structure. Reads repo CSVs, writes JSON to stdout."""
import csv, json, sys, collections, math

ROOT = sys.argv[1]
FATAL_CUT = -0.8547
BRANCHED = set("IVT")

def rd(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))

feat = rd(ROOT + "/features/residue_features.csv")
ann = rd(ROOT + "/features/residue_annotation.csv")
annmap = {(r["gene"], r["position"]): r for r in ann}

proto5 = set(json.load(open(ROOT + "/starter/sandboxes/ffff-proto5/public.json"))["genes"])

mis = [r for r in feat if r["is_stop_gain"] == "False" and r["ref_aa"] != r["alt_aa"]
       and len(r["ref_aa"]) == 1 and len(r["alt_aa"]) == 1 and r["alt_aa"] not in ("*", "X")]
out = {}
out["n_feat_rows"] = len(feat)
out["n_missense"] = len(mis)
genes = sorted({r["gene"] for r in mis})
out["n_genes_panel"] = len(genes)
out["panel_genes"] = genes
out["proto5_genes"] = sorted(proto5)
out["overlap_panel_proto5"] = sorted(set(genes) & proto5)
out["n_overlap"] = len(set(genes) & proto5)
out["panel_only"] = sorted(set(genes) - proto5)

types = collections.Counter((r["ref_aa"], r["alt_aa"]) for r in mis)
out["n_types"] = len(types)
out["types_all"] = {f"{a}>{b}": n for (a, b), n in types.most_common()}

# the three ->I types
toI = [r for r in mis if r["alt_aa"] == "I"]
out["n_to_I"] = len(toI)
out["to_I_by_ref"] = dict(collections.Counter(r["ref_aa"] for r in toI))
out["n_to_T"] = sum(1 for r in mis if r["alt_aa"] == "T")
out["to_T_by_ref"] = dict(collections.Counter(r["ref_aa"] for r in mis if r["alt_aa"] == "T"))
out["n_to_V"] = sum(1 for r in mis if r["alt_aa"] == "V")

# branch status change
def bs(r):
    return (r["ref_aa"] in BRANCHED, r["alt_aa"] in BRANCHED)
out["branch_transitions_all_missense"] = {
    f"ref_branched={a},alt_branched={b}": n
    for (a, b), n in collections.Counter(bs(r) for r in mis).most_common()}
out["branch_transitions_to_I"] = {
    f"ref_branched={a}": n for (a, b), n in collections.Counter(bs(r) for r in toI).most_common()}

def fnum(r, k):
    v = r.get(k, "")
    try:
        return float(v)
    except Exception:
        return None

# volume delta per ->I type, and how many fall below baseline bulk thresholds
for ref in sorted(out["to_I_by_ref"]):
    rows = [r for r in toI if r["ref_aa"] == ref]
    vd = [fnum(r, "volume_delta_A3") for r in rows]
    vd = [v for v in vd if v is not None]
    out.setdefault("vol_delta_by_type", {})[f"{ref}>I"] = {
        "n": len(rows), "volume_delta_A3": round(sum(vd) / len(vd), 3) if vd else None,
        "n_below_40": sum(1 for v in vd if v < 40), "n_below_60": sum(1 for v in vd if v < 60)}

# burial / plddt / secondary structure for ->I
def pct(n, d):
    return round(100.0 * n / d, 2) if d else None

def summarise(rows, label):
    plddt = [fnum(r, "plddt") for r in rows]; plddt = [v for v in plddt if v is not None]
    rsa = [fnum(r, "rsa") for r in rows]; rsa = [v for v in rsa if v is not None]
    ss = collections.Counter(r["approx_secondary_structure"] for r in rows)
    exp = collections.Counter()
    for r in rows:
        ft = r.get("uniprot_feature_types", "") or ""
        for k in ("Helix", "Beta strand", "Turn"):
            if k in [x.strip() for x in ft.split(";")]:
                exp[k] += 1
    lfc = [fnum(r, "lfc_mean") for r in rows]; lfc = [v for v in lfc if v is not None]
    nf = sum(1 for v in lfc if v < FATAL_CUT)
    d = {"label": label, "n": len(rows),
         "mean_plddt": round(sum(plddt) / len(plddt), 2) if plddt else None,
         "n_plddt_ge70": sum(1 for v in plddt if v >= 70),
         "frac_buried_rsa_lt_0.25_pct": pct(sum(1 for v in rsa if v < 0.25), len(rsa)),
         "n_with_rsa": len(rsa),
         "approx_ss": dict(ss), "uniprot_experimental_ss": dict(exp),
         "n_with_lfc": len(lfc), "n_fatal": nf, "fatal_rate_pct": pct(nf, len(lfc))}
    return d

out["summary_all_missense"] = summarise(mis, "all missense")
out["summary_to_I"] = summarise(toI, "all ->I")
for ref in sorted(out["to_I_by_ref"]):
    out.setdefault("summary_by_type", {})[f"{ref}>I"] = summarise(
        [r for r in toI if r["ref_aa"] == ref], f"{ref}>I")

# phi/psi availability for ->I rows, and dihedral helix basin
def in_helix_basin(phi, psi):
    return phi is not None and psi is not None and -160 <= phi <= -20 and -120 <= psi <= 50

nphi = 0; nhel = 0
for r in toI:
    a = annmap.get((r["gene"], r["position"]))
    if not a:
        continue
    phi = fnum(a, "phi_deg"); psi = fnum(a, "psi_deg")
    if phi is not None and psi is not None:
        nphi += 1
        if in_helix_basin(phi, psi):
            nhel += 1
out["to_I_with_phi_psi"] = nphi
out["to_I_in_dihedral_helix_basin"] = nhel

json.dump(out, open(sys.argv[2], "w"), indent=1)
print("wrote", sys.argv[2])
