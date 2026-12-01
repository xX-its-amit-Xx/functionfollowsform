"""Summarise the Open Targets batch response for the 47 box genes.
Usage: python -P disease/summarise_ot.py <raw_ot_batch.json> <out.json>
Input: the saved result of one GraphQL batch (target -> top 50 associatedDiseases with datasourceScores).
Output: one compact record per gene. Curated-source flags are computed over the TOP 50 associations only.
"""
import json, sys

CURATED_GERMLINE = ["clingen", "gene2phenotype", "genomics_england", "orphanet", "uniprot_literature"]
VARIANT = ["eva", "uniprot_variants"]            # eva = ClinVar germline submissions as served by Open Targets
SOMATIC = ["cancer_gene_census", "intogen", "eva_somatic"]

raw = json.load(open(sys.argv[1], encoding="utf-8"))
out = []
for r in raw["results"]:
    blob = json.dumps(r)
    t = None
    # locate the target object wherever the wrapper put it
    def find(o):
        if isinstance(o, dict):
            if "approvedSymbol" in o:
                return o
            for v in o.values():
                f = find(v)
                if f:
                    return f
        elif isinstance(o, list):
            for v in o:
                f = find(v)
                if f:
                    return f
        return None
    t = find(r)
    if not t:
        out.append({"error": blob[:200]})
        continue
    rows = t["associatedDiseases"]["rows"]
    best = {}  # datasource -> (score, disease)
    for row in rows:
        for ds in row["datasourceScores"]:
            if ds["id"] not in best or ds["score"] > best[ds["id"]][0]:
                best[ds["id"]] = (round(ds["score"], 3), row["disease"]["name"])
    lof = next((c for c in (t.get("geneticConstraint") or []) if c["constraintType"] == "lof"), None)
    out.append({
        "gene": t["approvedSymbol"], "ensembl": t["id"], "name": t["approvedName"],
        "n_assoc": t["associatedDiseases"]["count"],
        "top": [(round(x["score"], 3), x["disease"]["name"], sorted(d["id"] for d in x["datasourceScores"])) for x in rows[:5]],
        "curated_germline": {k: best[k] for k in CURATED_GERMLINE if k in best},
        "variant": {k: best[k] for k in VARIANT if k in best},
        "somatic": {k: best[k] for k in SOMATIC if k in best},
        "other_sources": sorted(k for k in best if k not in CURATED_GERMLINE + VARIANT + SOMATIC),
        "loeuf": round(lof["oeUpper"], 3) if lof and lof.get("oeUpper") is not None else None,
        "lof_bin6": lof.get("upperBin6") if lof else None,
    })
out.sort(key=lambda x: x.get("gene", ""))
json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), indent=1)
for g in out:
    if "error" in g:
        print("ERR", g); continue
    print(f"\n{g['gene']} n={g['n_assoc']} LOEUF={g['loeuf']}")
    print("  germline:", g["curated_germline"])
    print("  variant :", g["variant"])
    print("  somatic :", g["somatic"])
    for s, d, src in g["top"][:3]:
        print(f"  {s} {d} [{','.join(src)}]")
