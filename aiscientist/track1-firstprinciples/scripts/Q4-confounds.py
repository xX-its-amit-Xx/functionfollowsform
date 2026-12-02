"""Q4 - what ELSE differs between the 'reversed into repulsion' and 'no partner found' groups.

Usage: python -P Q4-confounds.py <partner_table.csv> <features_dir> <out_json>

The project has retracted nine conclusions that were selection or composition artefacts, every one of
them downstream of protein length (D-038, D-040, D-036). So before anyone compares these two groups on
ANY outcome, this script lists what else differs between them. It reads NO lfc column, on purpose:
the rule is being specified from physics, not fitted, so no outcome may enter the choice.
"""
import csv
import json
import sys
from collections import Counter

tbl, fdir, out_json = sys.argv[1], sys.argv[2], sys.argv[3]

rows = list(csv.DictReader(open(tbl, newline="", encoding="utf-8")))
feat = {}
for r in csv.DictReader(open(fdir + "/residue_features.csv", newline="", encoding="utf-8")):
    feat[(r["gene"], r["position"], r["ref_aa"], r["alt_aa"], r["editor"], r["cell_line"])] = r


def fnum(x):
    try:
        return float(x)
    except Exception:
        return None


def stats(vals):
    v = sorted(x for x in vals if x is not None)
    if not v:
        return {}
    return {"n": len(v), "min": round(v[0], 3), "q1": round(v[len(v) // 4], 3),
            "median": round(v[len(v) // 2], 3), "q3": round(v[3 * len(v) // 4], 3),
            "max": round(v[-1], 3), "mean": round(sum(v) / len(v), 3)}


def describe(sub, label):
    d = {"label": label, "rows": len(sub),
         "distinct_changes": len(set((r["gene"], r["position"], r["ref_aa"], r["alt_aa"]) for r in sub)),
         "genes": len(set(r["gene"] for r in sub)),
         "substitution_types": dict(Counter("%s>%s" % (r["ref_aa"], r["alt_aa"]) for r in sub)),
         "editor": dict(Counter(r["editor"] for r in sub)),
         "cell_line": dict(Counter(r["cell_line"] for r in sub)),
         "top_genes": Counter(r["gene"] for r in sub).most_common(8)}
    fr = [feat.get((r["gene"], r["position"], r["ref_aa"], r["alt_aa"], r["editor"], r["cell_line"]))
          for r in sub]
    fr = [x for x in fr if x]
    d["protein_length"] = stats([fnum(x["protein_length"]) for x in fr])
    d["n_distinct_changes_in_gene"] = stats([fnum(x["n_distinct_changes_in_gene"]) for x in fr])
    d["n_guides"] = stats([fnum(r["n_guides"]) for r in sub])
    d["rsa_predicted"] = stats([fnum(r["rsa_predicted"]) for r in sub])
    d["plddt_site"] = stats([fnum(r["plddt_site"]) for r in sub])
    d["n_heavy_atoms_within_10A"] = stats([fnum(r.get("n_heavy_atoms_within_10A")) for r in sub])
    d["n_hbond_partners_3.5A"] = stats([fnum(r.get("n_hbond_partners_3.5A")) for r in sub])
    d["at_biological_interface_true"] = sum(1 for x in fr if x["at_biological_interface"] == "True")
    d["at_ligand_site_true"] = sum(1 for x in fr if x["at_ligand_site"] == "True")
    d["at_metal_or_ion_site_true"] = sum(1 for x in fr if x["at_metal_or_ion_site"] == "True")
    return d


ek = [r for r in rows if (r["ref_aa"], r["alt_aa"]) == ("E", "K")]
out = {
    "why": "composition of the two groups the rule would separate. No lfc column is read.",
    "within_E_to_K_only": {
        "note": "restricted to E>K so that substitution type, the project's first confounder, is HELD CONSTANT",
        "reversed_into_repulsion": describe(
            [r for r in ek if r["call"] == "charge_pair_reversed_into_repulsion"], "E>K, partner found"),
        "no_partner_found": describe(
            [r for r in ek if r["call"] == "no_partner_found"], "E>K, no partner"),
    },
    "whole_class_by_call": {c: describe([r for r in rows if r["call"] == c], c)
                            for c in sorted(set(r["call"] for r in rows))},
}
# gene-level: is the split within genes, or between them? A between-gene split is the D-038 trap.
per_gene = {}
for r in ek:
    g = per_gene.setdefault(r["gene"], {"reversed": 0, "no_partner": 0})
    if r["call"] == "charge_pair_reversed_into_repulsion":
        g["reversed"] += 1
    elif r["call"] == "no_partner_found":
        g["no_partner"] += 1
out["E_to_K_split_per_gene"] = per_gene
out["genes_with_both_calls"] = sorted(g for g, v in per_gene.items() if v["reversed"] and v["no_partner"])
out["genes_only_reversed"] = sorted(g for g, v in per_gene.items() if v["reversed"] and not v["no_partner"])
out["genes_only_no_partner"] = sorted(g for g, v in per_gene.items() if v["no_partner"] and not v["reversed"])
with open(out_json, "w", encoding="utf-8") as fh:
    json.dump(out, fh, indent=1)

a = out["within_E_to_K_only"]["reversed_into_repulsion"]
b = out["within_E_to_K_only"]["no_partner_found"]
for k in ("rows", "genes", "distinct_changes", "protein_length", "n_guides", "rsa_predicted",
          "plddt_site", "n_heavy_atoms_within_10A", "n_hbond_partners_3.5A",
          "at_biological_interface_true", "editor", "cell_line"):
    print(k, "| reversed:", a[k], "| no_partner:", b[k])
print("genes with BOTH calls:", out["genes_with_both_calls"])
print("genes only reversed:", out["genes_only_reversed"])
print("genes only no_partner:", out["genes_only_no_partner"])
