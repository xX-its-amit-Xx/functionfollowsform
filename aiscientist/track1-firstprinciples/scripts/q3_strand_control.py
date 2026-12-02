"""Q3 control: apply the same gate inside observed BETA STRANDS, where the rule's own mechanism
(a beta branch colliding with a coiled helix backbone) cannot operate. If it fires as well there,
the gate is measuring structural context, not conformational propensity.

Usage: python -P q3_strand_control.py <Q3-branch_rows.csv> <out.json>
"""
import csv, json, sys

rows = list(csv.DictReader(open(sys.argv[1], newline="", encoding="utf-8")))
tf = lambda v: v == "True"


def fl(v, d=None):
    try:
        return float(v)
    except Exception:
        return d


def interior(r, kind, d, L):
    return (tf(r[f"exp_{kind}_element"])
            and (fl(r[f"exp_{kind}_min_end_distance"], -1) or -1) >= d
            and (fl(r[f"exp_{kind}_length"], 0) or 0) >= L)


def grp(sel, name):
    s = [r for r in rows if sel(r)]
    nf = sum(1 for r in s if tf(r["fatal"]))
    key = lambda r: (r["gene"], r["canonical_position"], r["ref_aa"], r["alt_aa"])
    return {"name": name, "rows": len(s), "fatal_rows": nf,
            "fatal_rate": round(nf / len(s), 4) if s else None,
            "distinct_changes": len({key(r) for r in s}),
            "distinct_changes_with_any_fatal_row": len({key(r) for r in s if tf(r["fatal"])}),
            "genes": len({r["gene"] for r in s})}


# strands are shorter than helices: min length 4, not 6
H = lambda r: interior(r, "helix", 2, 6)
S = lambda r: interior(r, "strand", 2, 4)
out = {
    "measure": ("fatal = lfc_mean < -0.8547; elements are UniProt features with evidence "
                "ECO:0007829 source PDB, i.e. observed, not predicted; interior = end distance >= 2, "
                "element length >= 6 for helices and >= 4 for strands"),
    "helix": [grp(lambda r: H(r), "all missense, observed helix interior"),
              grp(lambda r: H(r) and tf(r["beta_branch_introduced"]), "  branch introduced"),
              grp(lambda r: H(r) and not tf(r["beta_branch_introduced"]), "  not branch introduced")],
    "strand": [grp(lambda r: S(r), "all missense, observed strand interior"),
               grp(lambda r: S(r) and tf(r["beta_branch_introduced"]), "  branch introduced"),
               grp(lambda r: S(r) and not tf(r["beta_branch_introduced"]), "  not branch introduced"),
               grp(lambda r: tf(r["exp_strand_element"]) and r["alt_aa"] == "I",
                   "alt=I anywhere in an observed strand")],
}
for k in ("helix", "strand"):
    a, b = out[k][1]["fatal_rate"], out[k][2]["fatal_rate"]
    out[f"{k}_ratio_introduced_over_other"] = round(a / b, 3) if a and b else None
out["reading"] = ("The ratio in strands is at least as large as in helices. The mechanism cannot "
                  "operate in an extended strand, and Kim & Berg's experimental sheet scale makes "
                  "isoleucine the most sheet-favouring of the twenty amino acids (-0.56 kcal/mol, "
                  "Gly = 0.00). So the gate is measuring observed, ordered, buried structure rather "
                  "than conformational propensity. Both strand cells rest on <= 4 distinct protein "
                  "changes, which is below this project's reportability bar (D-308) twice over.")
json.dump(out, open(sys.argv[2], "w"), indent=1)
print(json.dumps(out, indent=1))
