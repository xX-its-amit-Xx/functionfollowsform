"""Q3 matched comparison: is the fired set's high fatal rate the rule, or its burial and pLDDT?
Usage: python -P q3_matched.py <rowcsv> <outjson>
"""
import csv, json, sys, collections

rows = list(csv.DictReader(open(sys.argv[1], newline="", encoding="utf-8")))


def tf(v):
    return v == "True"


def fl(v):
    try:
        return float(v)
    except Exception:
        return None


for r in rows:
    r["rsa_f"] = fl(r["rsa"]); r["plddt_f"] = fl(r["plddt"])
    r["d_f"] = fl(r["exp_helix_min_end_distance"])
    r["len_f"] = fl(r["exp_helix_length"])
    r["fatal_b"] = tf(r["fatal"]); r["intro"] = tf(r["beta_branch_introduced"])
    r["exph"] = tf(r["exp_helix_element"])
    r["vol"] = fl(r["volume_delta_A3"])


def grp(sel, name):
    s = [r for r in rows if sel(r)]
    n = len(s); nf = sum(1 for r in s if r["fatal_b"])
    dv = {(r["gene"], r["canonical_position"], r["ref_aa"], r["alt_aa"]) for r in s}
    dvf = {(r["gene"], r["canonical_position"], r["ref_aa"], r["alt_aa"])
           for r in s if r["fatal_b"]}
    return {"name": name, "n_rows": n, "n_fatal_rows": nf,
            "fatal_rate_rows": round(nf / n, 4) if n else None,
            "n_distinct_changes": len(dv), "n_distinct_changes_with_any_fatal_row": len(dvf),
            "n_genes": len({r["gene"] for r in s}),
            "gene_counts": collections.Counter(r["gene"] for r in s).most_common(6)}


out = {}
INT = lambda r: r["exph"] and (r["d_f"] or 0) >= 2 and (r["len_f"] or 0) >= 6
CONF = lambda r: (r["plddt_f"] or 0) >= 90
BUR = lambda r: (r["rsa_f"] if r["rsa_f"] is not None else 1.0) < 0.25

out["unmatched"] = [
    grp(lambda r: True, "all missense"),
    grp(lambda r: INT(r) and r["intro"], "RULE FIRES: branch intro + exp helix interior (len>=6, d>=2)"),
]
out["matched_on_helix_interior"] = [
    grp(lambda r: INT(r), "all missense in exp helix interior"),
    grp(lambda r: INT(r) and r["intro"], "  of which branch introduced"),
    grp(lambda r: INT(r) and not r["intro"], "  of which NOT branch introduced"),
]
out["matched_on_helix_interior_and_confident"] = [
    grp(lambda r: INT(r) and CONF(r), "exp helix interior AND plddt>=90"),
    grp(lambda r: INT(r) and CONF(r) and r["intro"], "  of which branch introduced"),
    grp(lambda r: INT(r) and CONF(r) and not r["intro"], "  of which NOT branch introduced"),
]
out["matched_on_helix_interior_confident_buried"] = [
    grp(lambda r: INT(r) and CONF(r) and BUR(r), "exp helix interior AND plddt>=90 AND rsa<0.25"),
    grp(lambda r: INT(r) and CONF(r) and BUR(r) and r["intro"], "  of which branch introduced"),
    grp(lambda r: INT(r) and CONF(r) and BUR(r) and not r["intro"], "  of which NOT branch introduced"),
]
# volume-matched: small-volume-change substitutions only (|dvol| < 30 A^3), the invisible-to-baseline set
out["matched_on_small_volume_change"] = [
    grp(lambda r: INT(r) and CONF(r) and BUR(r) and abs(r["vol"] or 0) < 30,
        "helix interior, confident, buried, |dvol|<30"),
    grp(lambda r: INT(r) and CONF(r) and BUR(r) and abs(r["vol"] or 0) < 30 and r["intro"],
        "  of which branch introduced"),
    grp(lambda r: INT(r) and CONF(r) and BUR(r) and abs(r["vol"] or 0) < 30 and not r["intro"],
        "  of which NOT branch introduced"),
]
# the 1,842 rows the volume feature cannot see
out["volume_blind_set"] = [
    grp(lambda r: r["alt_aa"] == "I" and r["ref_aa"] in ("V", "M"),
        "V>I and M>I (both below the 40 A^3 bulk threshold)"),
    grp(lambda r: r["alt_aa"] == "I" and r["ref_aa"] == "T", "T>I (+50.6 A^3, visible to bulk)"),
]
# per-gene breakdown of the fired set, so no gene carries the class
fired = [r for r in rows if INT(r) and r["intro"]]
pg = {}
for r in fired:
    d = pg.setdefault(r["gene"], {"rows": 0, "fatal": 0, "changes": set()})
    d["rows"] += 1; d["fatal"] += 1 if r["fatal_b"] else 0
    d["changes"].add((r["canonical_position"], r["ref_aa"], r["alt_aa"]))
out["fired_per_gene"] = {g: {"rows": v["rows"], "fatal_rows": v["fatal"],
                             "distinct_changes": len(v["changes"]),
                             "changes": sorted(f"{c[1]}{c[0]}{c[2]}" for c in v["changes"])}
                         for g, v in sorted(pg.items())}
# leave-one-gene-out stability of the enrichment
base = [r for r in rows if INT(r)]
loo = {}
for g in sorted({r["gene"] for r in fired}):
    s = [r for r in base if r["gene"] != g]
    a = [r for r in s if r["intro"]]; b = [r for r in s if not r["intro"]]
    ra = sum(1 for r in a if r["fatal_b"]) / len(a) if a else None
    rb = sum(1 for r in b if r["fatal_b"]) / len(b) if b else None
    loo[f"drop_{g}"] = {"n_intro": len(a), "fatal_rate_intro": round(ra, 4) if ra is not None else None,
                        "fatal_rate_other": round(rb, 4) if rb is not None else None,
                        "ratio": round(ra / rb, 3) if ra and rb else None}
out["leave_one_gene_out"] = loo

json.dump(out, open(sys.argv[2], "w"), indent=1)
print(json.dumps(out, indent=1))
