"""Does ClinVar's pathogenic/benign call predict depletion in our base-editing screen?
Usage: python -P disease/clinvar_vs_screen.py <guide_lfc.csv> <overlap_matched_changes.csv> <out.md>

This tests the question in my brief: can ClinVar serve as a second, independent ground truth?
It is written to avoid the trap the house rules name. A raw pathogenic-vs-benign comparison pools changes in
genes that are NOT ESSENTIAL in these cell lines, where no change of any kind can deplete cells, so the
comparison is diluted by cases where the screen has no power to answer. The analysis is therefore stratified
by whether the GENE shows a measurable fitness effect at all in that cell line, measured by its own
stop-gain guides against the non-targeting controls. A gene whose stop-gains do not depleted cells cannot
test any missense hypothesis, and saying so is the point, not a caveat.
Per-cell-line throughout, because essentiality is cell-line specific (D-016).
"""
import csv, collections, statistics, sys, math

guide_csv, matched_csv, outpath = sys.argv[1:4]
FATAL = -0.855

# ---- per gene per cell line: controls, stop-gains, and every missense change -------------------------------
ctrl = collections.defaultdict(list)          # cell_line -> LFCs of non-targeting guides
stop = collections.defaultdict(list)          # (gene, cell_line) -> LFCs of stop-gain guides
chg = collections.defaultdict(list)           # (gene, cell_line, pos, ref, alt) -> LFCs
EDIT = __import__("re").compile(r"^([A-Z*])(\d+)([A-Z*])$")
for r in csv.DictReader(open(guide_csv, encoding="utf-8")):
    lfc, cl = float(r["LFC"]), r["cell_line"]
    if r["category"] == "No Mutation":
        ctrl[cl].append(lfc)
        continue
    if r["category"] not in ("Missense", "Nonsense"):
        continue
    if r["category"] == "Nonsense":
        stop[(r["gene"], cl)].append(lfc)
    for tok in r["mutation_list"].split(";"):
        m = EDIT.match(tok.strip())
        if m and m.group(1) != m.group(3):
            chg[(r["gene"], cl, int(m.group(2)), m.group(1), m.group(3))].append(lfc)

cmean = {cl: statistics.mean(v) for cl, v in ctrl.items()}
csd = {cl: statistics.stdev(v) for cl, v in ctrl.items()}

# Is the gene measurably essential in this cell line? Stop-gain mean more than 2 control SDs below control mean.
essential = {}
for (g, cl), v in stop.items():
    if len(v) >= 3:
        z = (statistics.mean(v) - cmean[cl]) / csd[cl]
        essential[(g, cl)] = (z <= -2.0, round(statistics.mean(v), 3), round(z, 2), len(v))

rows = list(csv.DictReader(open(matched_csv, encoding="utf-8")))


def mannwhitney(a, b):
    """Two-sided Mann-Whitney U with a normal approximation and tie correction. Returns (U, p, effect)."""
    if not a or not b:
        return None, None, None
    allv = sorted(a + b)
    n1, n2 = len(a), len(b)
    ranks = {}
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1] == allv[i]:
            j += 1
        r = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks.setdefault(allv[k], r)
        i = j + 1
    r1 = sum(ranks[x] for x in a)
    u1 = r1 - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2
    ties = collections.Counter(allv)
    n = n1 + n2
    tie_term = sum(t ** 3 - t for t in ties.values())
    sd = math.sqrt(n1 * n2 / 12 * ((n + 1) - tie_term / (n * (n - 1)))) if n > 1 else 0
    if sd == 0:
        return u1, None, None
    z = (u1 - mu) / sd
    p = 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))
    return u1, p, u1 / (n1 * n2)          # effect = probability a random 'a' exceeds a random 'b'


def block(label, recs, fh):
    """recs: list of (clinvar_class, review_stars, lfc). Prints the 2x2 and the rank test."""
    p = [x[2] for x in recs if x[0] == "PLP"]
    b = [x[2] for x in recs if x[0] == "BLB"]
    fh.write(f"\n### {label}\n\n")
    if not p or not b:
        fh.write(f"Not enough data on both sides (pathogenic n={len(p)}, benign n={len(b)}). "
                 f"No comparison made.\n")
        return
    pf, bf = sum(1 for x in p if x < FATAL), sum(1 for x in b if x < FATAL)
    _, pv, eff = mannwhitney(p, b)
    fh.write(f"| | n | called fatal (LFC < {FATAL}) | rate | median LFC | mean LFC |\n|---|---|---|---|---|---|\n")
    fh.write(f"| ClinVar pathogenic / likely pathogenic | {len(p)} | {pf} | {pf/len(p):.0%} | "
             f"{statistics.median(p):+.3f} | {statistics.mean(p):+.3f} |\n")
    fh.write(f"| ClinVar benign / likely benign | {len(b)} | {bf} | {bf/len(b):.0%} | "
             f"{statistics.median(b):+.3f} | {statistics.mean(b):+.3f} |\n\n")
    # sensitivity / specificity of the screen treated as a test of ClinVar's call
    fh.write(f"Treating the screen's fatal call as a test of ClinVar's label: sensitivity "
             f"{pf}/{len(p)} = {pf/len(p):.0%}, specificity {len(b)-bf}/{len(b)} = {(len(b)-bf)/len(b):.0%}. ")
    if pf + bf:
        fh.write(f"Of the {pf+bf} changes the screen calls fatal, {pf} ({pf/(pf+bf):.0%}) are ClinVar-pathogenic.\n\n")
    fh.write(f"Mann-Whitney two-sided p = {pv:.4g}" if pv is not None else "Mann-Whitney not computable")
    if eff is not None:
        fh.write(f"; effect size (probability that a random pathogenic change is MORE depleted than a random "
                 f"benign one) = {1-eff:.2f}, where 0.50 is no discrimination.\n")
    else:
        fh.write("\n")


out = open(outpath, "w", encoding="utf-8")
out.write("# Does ClinVar agree with our base-editing screen?\n\n")
out.write("Generated by `disease/clinvar_vs_screen.py` from `disease/overlap_matched_changes.csv` "
          "(itself built by `disease/overlap.py` with protein numbering reconciled by alignment) and the "
          "curated screen table. All numbers are my own computation.\n\n")
out.write("**What is being asked.** My brief asks whether ClinVar can act as a second, independent ground "
          "truth beside the screen. For that to work, a change ClinVar calls pathogenic should be the kind of "
          "change the screen sees as fatal, and a change ClinVar calls benign should not be. This file tests "
          "exactly that, on every change where the two datasets name the same (gene, position, reference "
          "amino acid, alternate amino acid).\n\n")
out.write(f"**Threshold.** Fatal means mean log fold change below {FATAL}, the 5th percentile of the "
          "non-targeting control guides (D-017). Pooled across cell lines unless stated.\n\n")

# ---------- pooled -----------------------------------------------------------------------------------------
pooled = [(r["clinvar_class"], int(r["review_stars"]), float(r["mean_lfc"])) for r in rows
          if r["clinvar_class"] in ("PLP", "BLB")]
out.write("## 1. All overlapping changes, pooled\n")
block("Every gene, every cell line", pooled, out)
out.write("\n## 2. Only changes with at least two ClinVar review stars\n\n"
          "Review status is ClinVar's own confidence: two stars means multiple submitters provided criteria "
          "and did not conflict; three means an expert panel. One star can be a single laboratory's "
          "unreviewed assertion, so this is the stricter comparison.\n")
block("Two or more review stars", [x for x in pooled if x[1] >= 2], out)

# ---------- stratified by whether the gene is measurably essential -----------------------------------------
out.write("\n## 3. The confound, and the comparison that controls for it\n\n"
          "A missense change can only deplete cells if losing that protein's function costs the cell "
          "something IN THAT CELL LINE. Many of the 47 genes are disease genes whose loss is tolerated in "
          "culture. In those genes the screen has no power to detect any pathogenic change, so including "
          "them does not test ClinVar - it dilutes the test with cases that could not have come out any "
          "other way. Below, a gene counts as measurably essential in a cell line when its own stop-gain "
          "guides fall at least 2 control standard deviations below the non-targeting control mean.\n")
ess_rows, non_rows = [], []
for r in rows:
    if r["clinvar_class"] not in ("PLP", "BLB"):
        continue
    for cl in r["cell_lines"].split("|"):
        k = (r["gene"], cl)
        if k not in essential:
            continue
        v = chg.get((r["gene"], cl, int(r["screen_pos"]), r["ref"], r["alt"]))
        if not v:
            continue
        rec = (r["clinvar_class"], int(r["review_stars"]), statistics.mean(v))
        (ess_rows if essential[k][0] else non_rows).append(rec)
block("Gene IS measurably essential in that cell line (per change, per cell line)", ess_rows, out)
block("Gene is NOT measurably essential in that cell line (per change, per cell line)", non_rows, out)

# ---------- THE STOP-GAIN CONFOUND -------------------------------------------------------------------------
out.write("\n## 3b. The stop-gain confound, which invalidates sections 1-3 as a test of ClinVar\n\n"
          "Added after ffff-features found the same failure mode in their physics baseline (their D-304): a "
          "score that looks like chemistry can be a truncation detector instead. Checking my own comparison "
          "the same way is devastating to it.\n\n"
          "A stop-gain (nonsense) change truncates the protein and usually destroys it. It is therefore BOTH "
          "much more likely to be deposited in ClinVar as pathogenic AND much more likely to deplete cells in "
          "the screen - for the same underlying reason, not because ClinVar's judgement predicts the screen. "
          "If the pathogenic and benign groups differ in how many stop-gains they contain, the comparison is "
          "measuring variant type, not clinical label.\n\n")
ptype = collections.Counter()
for r in rows:
    if r["clinvar_class"] in ("PLP", "BLB"):
        ptype[(r["clinvar_class"], r["alt"] == "*")] += 1
np_, nb = ptype[("PLP", True)] + ptype[("PLP", False)], ptype[("BLB", True)] + ptype[("BLB", False)]
out.write(f"| ClinVar class | exact overlaps | stop-gain | missense | % stop-gain |\n|---|---|---|---|---|\n")
out.write(f"| pathogenic / likely pathogenic | {np_} | {ptype[('PLP', True)]} | {ptype[('PLP', False)]} | "
          f"**{ptype[('PLP', True)]/np_:.1%}** |\n")
out.write(f"| benign / likely benign | {nb} | {ptype[('BLB', True)]} | {ptype[('BLB', False)]} | "
          f"**{ptype[('BLB', True)]/nb:.1%}** |\n\n")
out.write("The two groups are almost disjoint in variant type. The pathogenic group is mostly truncations; "
          "the benign group contains none at all. So sections 1 to 3 above are very largely a comparison of "
          "stop-gains against missense changes, dressed as a comparison of pathogenic against benign. The "
          "significant result in the essential-gene stratum must therefore be re-tested on missense changes "
          "alone, which is the only comparison that could show ClinVar's JUDGEMENT adding anything beyond "
          "'this change truncates the protein', a fact our own screen annotation already records.\n")
mis_pooled = [(r["clinvar_class"], int(r["review_stars"]), float(r["mean_lfc"])) for r in rows
              if r["clinvar_class"] in ("PLP", "BLB") and r["alt"] != "*"]
block("MISSENSE ONLY, pooled over genes and cell lines", mis_pooled, out)
mis_ess, mis_non = [], []
for r in rows:
    if r["clinvar_class"] not in ("PLP", "BLB") or r["alt"] == "*":
        continue
    for cl in r["cell_lines"].split("|"):
        k = (r["gene"], cl)
        if k not in essential:
            continue
        v = chg.get((r["gene"], cl, int(r["screen_pos"]), r["ref"], r["alt"]))
        if not v:
            continue
        rec = (r["clinvar_class"], int(r["review_stars"]), statistics.mean(v))
        (mis_ess if essential[k][0] else mis_non).append(rec)
block("MISSENSE ONLY, gene IS measurably essential in that cell line", mis_ess, out)
block("MISSENSE ONLY, gene is NOT measurably essential in that cell line", mis_non, out)

# ---------- gene composition: why the missense-only direction reverses -------------------------------------
out.write("\n### Why the missense-only direction reverses, and why it is also not real\n\n"
          "The missense-only comparison runs BACKWARDS: ClinVar-pathogenic changes look less depleted than "
          "benign ones. That is not evidence that pathogenic variants are protective. It is a second "
          "composition confound, in the opposite direction to the first, and the gene breakdown shows it "
          "immediately.\n\n")
mg = collections.defaultdict(collections.Counter)
mrows = [r for r in rows if r["clinvar_class"] in ("PLP", "BLB") and r["alt"] != "*"]
for r in mrows:
    mg[r["gene"]][r["clinvar_class"]] += 1
ess_any = {g for (g, cl), (is_e, _, _, _) in essential.items() if is_e}
out.write("| gene | P/LP missense | B/LB missense | gene essential in any line? |\n|---|---|---|---|\n")
for k in sorted(mg, key=lambda x: -(mg[x]["PLP"] + mg[x]["BLB"])):
    out.write(f"| {k} | {mg[k]['PLP']} | {mg[k]['BLB']} | {'YES' if k in ess_any else 'no'} |\n")
out.write("\nThe pathogenic missense changes are concentrated in genes that are essential in NONE of the "
          "five lines (NF1 7, PIK3CA 4), where nothing can deplete cells. The benign missense changes are "
          "concentrated in genes that ARE essential (BRCA1 11, BRCA2 10, MED12 7, HNRNPU 4), where "
          "everything tends to deplete somewhat. So the direction reverses because of WHERE the variants "
          "are, not WHAT they are.\n\n"
          "The only comparison free of gene composition is within a single gene. Six genes have at least "
          "one missense change of each class, all with very small counts:\n\n")
out.write("| gene | P/LP n | median LFC | B/LB n | median LFC | difference | expected direction? |\n")
out.write("|---|---|---|---|---|---|---|\n")
agree = tested = 0
for k in sorted(mg):
    if mg[k]["PLP"] >= 1 and mg[k]["BLB"] >= 1:
        p = [float(r["mean_lfc"]) for r in mrows if r["gene"] == k and r["clinvar_class"] == "PLP"]
        b = [float(r["mean_lfc"]) for r in mrows if r["gene"] == k and r["clinvar_class"] == "BLB"]
        d = statistics.median(p) - statistics.median(b)
        tested += 1
        ok = d < 0
        agree += ok
        out.write(f"| {k} | {len(p)} | {statistics.median(p):+.3f} | {len(b)} | {statistics.median(b):+.3f} | "
                  f"{d:+.3f} | {'yes' if ok else 'NO'} |\n")
out.write(f"\n**{agree} of {tested} genes** show the expected direction (pathogenic more depleted than "
          f"benign), on counts as small as one change per side. That is indistinguishable from chance.\n\n"
          "**Conclusion, replacing the one in sections 1-3.** On missense changes alone - the only changes "
          "where ClinVar's judgement adds anything our own screen annotation does not already record - this "
          "dataset shows NO usable relationship between ClinVar's call and depletion, in either direction. "
          "There are 23 pathogenic missense overlaps spread across 10 genes, confounded by gene essentiality, "
          "and the within-gene test that would remove that confound has no power at these counts. The earlier "
          "significant result (p = 0.000088) was the stop-gain confound; the apparent reversal is a gene "
          "composition confound. Neither is a finding about ClinVar.\n")

out.write("\n## 4. Which genes could test anything at all\n\n"
          "Per gene and cell line: the stop-gain mean, its distance from the control mean in control "
          "standard deviations, and whether the gene clears the 2-sigma bar. This is the ceiling on any "
          "score the box can report for that gene: where stop-gains do not deplete cells, no missense "
          "prediction can be graded against this screen.\n\n")
out.write("| gene | cell line | stop-gain mean LFC | z vs control | n guides | measurably essential |\n")
out.write("|---|---|---|---|---|---|\n")
genes_ess = collections.defaultdict(set)
for (g, cl), (is_e, m, z, n) in sorted(essential.items()):
    out.write(f"| {g} | {cl} | {m:+.3f} | {z:+.2f} | {n} | {'YES' if is_e else 'no'} |\n")
    if is_e:
        genes_ess[g].add(cl)
out.write(f"\n**{len(genes_ess)} of {len({g for g, _ in essential})} genes are measurably essential in at "
          f"least one of the five cell lines.** Genes essential in at least one line: "
          f"{', '.join(sorted(genes_ess))}.\n")
out.close()
print(open(outpath, encoding="utf-8").read())
