"""Q4 - merge the pair-level predicted aligned error into partner_table.csv and tier by pair confidence.

Usage: python -P Q4-merge_pae.py <partner_table.csv> <pae_pairs.json> <out_tier_json>

Adds, for each row that has at least one charged partner within 4 A by nearest atom:
  pae_max_A_nearest_partner   PAE for the NEAREST such partner (max of the two directions)
  pae_max_A_worst_partner     the worst PAE over all 4 A partners
  pair_confidence_tier        A / B / C / untrusted, defined in Q4-charge_rule.md
Rewrites the CSV in place (same path), and writes the tier counts as JSON.
"""
import csv
import json
import os
import re
import sys

tbl, pae_path, out_json = sys.argv[1], sys.argv[2], sys.argv[3]
P = json.load(open(pae_path, encoding="utf-8"))["pairs"]

rows = list(csv.DictReader(open(tbl, newline="", encoding="utf-8")))
cols = list(rows[0].keys())
for c in ("pae_max_A_nearest_partner", "pae_max_A_worst_partner", "n_partners_4A_pae_le_4A",
          "pair_confidence_tier"):
    if c not in cols:
        cols.append(c)

tiers = {}
for r in rows:
    s = r.get("partners_4A_atom", "")
    if not s:
        r["pair_confidence_tier"] = "no_pair_to_judge"
        tiers["no_pair_to_judge"] = tiers.get("no_pair_to_judge", 0) + 1
        continue
    i = int(r["canonical_position"])
    js = [int(m.group(1)) for m in re.finditer(r"[A-Z](\d+)\(", s)]
    vals = []
    for j in js:
        v = P.get("%s:%d-%d" % (r["model_entry"], i, j), {})
        vals.append(v.get("pae_max_A"))
    first = vals[0] if vals else None          # partners_4A_atom is sorted by d_min_atom
    good = [v for v in vals if v is not None]
    r["pae_max_A_nearest_partner"] = "" if first is None else first
    r["pae_max_A_worst_partner"] = "" if not good else max(good)
    r["n_partners_4A_pae_le_4A"] = sum(1 for v in good if v <= 4.0)
    plddt_pair = float(r["min_plddt_site_and_partners_4A"]) if r.get("min_plddt_site_and_partners_4A") else 0.0
    pae = first if first is not None else 99.0
    if plddt_pair >= 90 and pae <= 2.0:
        t = "A"
    elif plddt_pair >= 70 and pae <= 4.0:
        t = "B"
    elif plddt_pair >= 70 and pae <= 8.0:
        t = "C"
    else:
        t = "untrusted"
    r["pair_confidence_tier"] = t
    tiers[t] = tiers.get(t, 0) + 1

with open(tbl, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in cols})

summary = {"tiers_all_786_rows": tiers}
rev = [r for r in rows if r["call"] == "charge_pair_reversed_into_repulsion"]
summary["reversed_into_repulsion"] = {
    "rows": len(rev),
    "by_tier": {t: sum(1 for r in rev if r["pair_confidence_tier"] == t)
                for t in ("A", "B", "C", "untrusted")},
    "distinct_changes_tier_A_or_B": len(set(
        (r["gene"], r["position"], r["ref_aa"], r["alt_aa"]) for r in rev
        if r["pair_confidence_tier"] in ("A", "B"))),
    "genes_tier_A_or_B": sorted(set(r["gene"] for r in rev if r["pair_confidence_tier"] in ("A", "B"))),
}
summary["worst_pairs_pae_gt_8A"] = sorted(set(
    "%s %s%s%s partner=%s pae=%s plddt_pair=%s" % (
        r["gene"], r["ref_aa"], r["position"], r["alt_aa"],
        r["partners_4A_atom"].split(";")[0], r["pae_max_A_nearest_partner"],
        r["min_plddt_site_and_partners_4A"])
    for r in rows if r.get("pae_max_A_nearest_partner") not in ("", None)
    and float(r["pae_max_A_nearest_partner"]) > 8.0))
with open(out_json, "w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=1)
print(json.dumps(summary, indent=1))
