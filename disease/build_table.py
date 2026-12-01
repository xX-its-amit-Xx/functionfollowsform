"""Build the per-gene table for disease/gene_disease.md.
Usage: python -P disease/build_table.py <ot_summary.json> <overlap_by_gene.csv> <clinvar_vs_screen.md> <out.md>

Evidence classes, from the Open Targets per-source association score (threshold 0.3), computed over the top
50 associations per gene only - a measure that under-counts a gene whose best curated association ranks low:
  M = inherited (Mendelian) disease gene: named by at least one expert-curated gene-disease panel
      (ClinGen, Gene2Phenotype, Genomics England PanelApp, Orphanet)
  C = cancer driver: named by Cancer Gene Census or IntOGen (somatic driver catalogues)
  D = drug target with clinical precedence but no curated germline or somatic disease assertion
  G = statistical or text-mined association only (GWAS, literature co-mention, CRISPR screens)
"""
import csv, json, re, sys

TH = 0.3
CURATED = {"clingen": "ClinGen", "gene2phenotype": "Gene2Phenotype", "genomics_england": "PanelApp",
           "orphanet": "Orphanet"}
SOMATIC = {"cancer_gene_census": "Cancer Gene Census", "intogen": "IntOGen"}

ot = json.load(open(sys.argv[1], encoding="utf-8"))
ov = {r["gene"]: r for r in csv.DictReader(open(sys.argv[2], encoding="utf-8"))}
ess_txt = open(sys.argv[3], encoding="utf-8").read()
ess = {}
for g, cl, m, z, n, e in re.findall(r"^\| (\w+) \| (\w+) \| ([+-][\d.]+) \| ([+-][\d.]+) \| (\d+) \| (YES|no) \|$",
                                    ess_txt, re.M):
    ess.setdefault(g, {})[cl] = (e == "YES", float(z))

out = open(sys.argv[4], "w", encoding="utf-8")
counts = {}
out.write("| Gene | Class | Strongest inherited-disease association (curating panel; score) | Cancer-driver catalogue | "
          "LOEUF | ClinVar P/LP changes | exact overlap with screen | ≥2-star | essential in |\n")
out.write("|---|---|---|---|---|---|---|---|---|\n")
for g in ot:
    gene = g["gene"]
    germ = {k: v for k, v in g["curated_germline"].items() if k in CURATED and v[0] >= TH}
    som = {k: v for k, v in g["somatic"].items() if k in SOMATIC and v[0] >= TH}
    cls = ("M" if germ else "") + ("C" if som else "")
    if not cls:
        cls = "D" if "clinical_precedence" in g["other_sources"] else "G"
    counts.setdefault(cls, []).append(gene)

    def best(d, names):
        if not d:
            return "none in top 50"
        k = max(d, key=lambda x: d[x][0])
        return f"{d[k][1]} ({'+'.join(names[x] for x in sorted(d))}; {d[k][0]})"

    o = ov.get(gene, {})
    e = ess.get(gene, {})
    elines = sorted(cl for cl, (is_e, _) in e.items() if is_e)
    estr = ", ".join(elines) if elines else ("none of 5" if e else "not testable")
    out.write(f"| {gene} | {cls} | {best(germ, CURATED)} | {best(som, SOMATIC)} | "
              f"{g['loeuf'] if g['loeuf'] is not None else 'n/a'} | {o.get('plp_changes','?')} | "
              f"{o.get('plp_exact_overlap','?')} | {o.get('plp2_exact_overlap','?')} | {estr} |\n")
out.write("\n")
for k in sorted(counts):
    out.write(f"<!-- class {k}: n={len(counts[k])}: {' '.join(counts[k])} -->\n")
out.close()
tot = lambda k: sum(int(r[k]) for r in ov.values())
print("class counts:", {k: len(v) for k, v in sorted(counts.items())})
print("M or C (curated disease gene by either route):",
      len([g for k, v in counts.items() if "M" in k or "C" in k for g in v]))
print("M (inherited panel):", len([g for k, v in counts.items() if "M" in k for g in v]))
print("totals: plp_changes", tot("plp_changes"), "plp_exact", tot("plp_exact_overlap"),
      "plp2_exact", tot("plp2_exact_overlap"), "blb_exact", tot("blb_exact_overlap"),
      "plp_pos_overlap", tot("plp_pos_overlap"))
print("wrote", sys.argv[4])
