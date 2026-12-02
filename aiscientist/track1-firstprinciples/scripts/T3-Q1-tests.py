"""T3-Q1 step 6: the three PRESPECIFIED tests, reported whatever they say.

(a) LEAKAGE  -- decides whether the mask ships.
    (a1) Spearman rank correlation of propensity_computed with n_guides.
    (a2) MCC of the mask used ALONE as a fatal/tolerated classifier, missense-only, per gene.
(b) INTERNAL POSITIVE CONTROL -- stop-gains, favourable vs disfavoured motif.
(c) MATCHED BACKGROUND -- every enrichment against the silent-guide null for the SAME gene and line.

Decisions are taken on the 44 genes that are NOT proto5 targets. BRCA1, HNRNPU and MED12 are reported
separately and used for NOTHING, because proto5 is the test box (HIERARCHY.md).

Run:  python -P t3q1_tests.py <scorability.csv> <outdir>
"""
import csv, json, math, sys, collections

SCOR, OUT = sys.argv[1], sys.argv[2]
TESTBOX = {"BRCA1", "HNRNPU", "MED12"}

rows = list(csv.DictReader(open(SCOR, newline="", encoding="utf-8")))


def mcc(tp, tn, fp, fn):
    den = (tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)
    if den == 0:
        return None            # undefined is reported as undefined, never as zero (D-021)
    return (tp * tn - fp * fn) / math.sqrt(den)


def spearman(xs, ys):
    n = len(xs)
    if n < 3:
        return None, n

    def rank(v):
        order = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if dx == 0 or dy == 0:
        return None, n
    return num / (dx * dy), n


def wilson(k, n, z=1.96):
    if n == 0:
        return None, None
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, c - h), 4), round(min(1.0, c + h), 4)


res = {"_meta": {
    "unit": "one (gene, position, ref_aa, alt_aa, cell_line) change",
    "label": "the PUBLIC three-valued rule of ffff-proto5 (sandbox.py header): fatal = mean LFC "
             "below the cut; tolerated = at or above the cut with >=2 guides, every one at or "
             "above the cut; undetermined = anything else. Recomputed here from the public Zenodo "
             "guide table, NOT read from proto5's private/.",
    "cut": "5th percentile of that cell line's and editor's non-targeting control guides",
    "decision_set": "the 44 genes that are not proto5 targets; BRCA1, HNRNPU and MED12 are reported "
                    "separately and used for no decision",
}}

miss = [x for x in rows if x["alt_aa"] != "*"]
stop = [x for x in rows if x["alt_aa"] == "*"]
dec = [x for x in miss if x["gene"] not in TESTBOX]
tbx = [x for x in miss if x["gene"] in TESTBOX]

# ------------------------------------------------------------------ (a1) propensity vs n_guides
def a1(sub, name):
    pairs = [(float(x["propensity_computed"]), int(x["n_guides"]))
             for x in sub if x["propensity_computed"] != ""]
    rho, n = spearman([p for p, _ in pairs], [g for _, g in pairs])
    vals = collections.Counter(p for p, _ in pairs)
    return {"set": name, "n": n, "spearman_rho_propensity_vs_n_guides": None if rho is None else round(rho, 4),
            "propensity_value_counts": {str(k): v for k, v in sorted(vals.items())},
            "n_rows_with_no_propensity": sum(1 for x in sub if x["propensity_computed"] == "")}


res["a1_propensity_vs_n_guides"] = [a1(dec, "missense, 44 non-test-box genes"),
                                    a1(tbx, "missense, proto5 targets (reported, not used)")]

# ------------------------------------------------------------------ (a2) MCC of the mask alone
# The mask: 1 = the row the mask would EXCLUDE from scoring. Used alone as a fatal/tolerated
# classifier, "exclude" is scored as a prediction of fatal, then of tolerated, and the larger
# magnitude is reported, because a mask that predicts either way is leakage.
def a2(sub, maskcol, maskval, name):
    per_gene = {}
    for x in sub:
        lab = x["label_public_rule"]
        if lab not in ("fatal", "tolerated"):
            continue
        g = x["gene"]
        d = per_gene.setdefault(g, {"tp": 0, "tn": 0, "fp": 0, "fn": 0, "n_masked": 0, "n": 0})
        m = 1 if x[maskcol] == maskval else 0
        d["n"] += 1
        d["n_masked"] += m
        if m == 1 and lab == "fatal":
            d["tp"] += 1
        elif m == 1 and lab == "tolerated":
            d["fp"] += 1
        elif m == 0 and lab == "tolerated":
            d["tn"] += 1
        else:
            d["fn"] += 1
    out = {}
    vals = []
    for g, d in sorted(per_gene.items()):
        v = mcc(d["tp"], d["tn"], d["fp"], d["fn"])
        out[g] = {"n": d["n"], "n_masked": d["n_masked"],
                  "mcc_mask_predicts_fatal": None if v is None else round(v, 4),
                  "tp": d["tp"], "tn": d["tn"], "fp": d["fp"], "fn": d["fn"]}
        if v is not None:
            vals.append(v)
    return {"set": name, "mask": f"{maskcol} == {maskval}",
            "n_genes_with_defined_mcc": len(vals),
            "n_genes_undefined_mcc": len(per_gene) - len(vals),
            "mean_mcc_over_genes": round(sum(vals) / len(vals), 4) if vals else None,
            "min_mcc": round(min(vals), 4) if vals else None,
            "max_mcc": round(max(vals), 4) if vals else None,
            "per_gene": out}


res["a2_mask_alone_mcc"] = [
    a2(dec, "verdict_attributability", "unattributable", "missense, 44 non-test-box genes"),
    a2(tbx, "verdict_attributability", "unattributable", "missense, proto5 targets (not used)"),
]

# the comparator D-051 measured: "fatal if and only if one guide"
def a2_guidecount(sub, name):
    per_gene = {}
    for x in sub:
        lab = x["label_public_rule"]
        if lab not in ("fatal", "tolerated"):
            continue
        d = per_gene.setdefault(x["gene"], {"tp": 0, "tn": 0, "fp": 0, "fn": 0, "n": 0})
        m = 1 if int(x["n_guides"]) == 1 else 0
        d["n"] += 1
        if m and lab == "fatal":
            d["tp"] += 1
        elif m and lab == "tolerated":
            d["fp"] += 1
        elif not m and lab == "tolerated":
            d["tn"] += 1
        else:
            d["fn"] += 1
    vals = [mcc(d["tp"], d["tn"], d["fp"], d["fn"]) for d in per_gene.values()]
    vals = [v for v in vals if v is not None]
    return {"set": name, "mask": "n_guides == 1 (the D-051 comparator)",
            "n_genes_with_defined_mcc": len(vals),
            "mean_mcc_over_genes": round(sum(vals) / len(vals), 4) if vals else None,
            "min_mcc": round(min(vals), 4) if vals else None,
            "max_mcc": round(max(vals), 4) if vals else None}


res["a2_comparator_guide_count"] = [a2_guidecount(dec, "missense, 44 non-test-box genes"),
                                    a2_guidecount(tbx, "missense, proto5 targets (not used)")]

# ------------------------------------------------------------------ (b) stop-gain positive control
# genes whose stop-gains deplete at all: the gene's stop-gain mean LFC is below its own silent-guide
# null mean for that cell line.
dep = set()
for x in stop:
    try:
        if x["silent_null_mean"] == "":
            continue
    except KeyError:
        continue
bygl = collections.defaultdict(list)
for x in stop:
    bygl[(x["gene"], x["cell_line"])].append(x)
depleting = []
for (g, c), xs in sorted(bygl.items()):
    sm = [float(x["silent_null_mean"]) for x in xs if x["silent_null_mean"] != ""]
    if not sm:
        continue
    m = sum(float(x["mean_lfc"]) for x in xs) / len(xs)
    if m < sm[0]:
        depleting.append((g, c))
depset = set(depleting)
grp = collections.defaultdict(lambda: {"n": 0, "fatal": 0})
for x in stop:
    if (x["gene"], x["cell_line"]) not in depset:
        continue
    k = x["motif_class"]
    grp[k]["n"] += 1
    if x["label_public_rule"] == "fatal":
        grp[k]["fatal"] += 1
res["b_stopgain_positive_control"] = {
    "definition_of_depleting": "the gene x cell line whose stop-gain mean LFC is below that gene's "
                               "and that line's own silent-guide null mean",
    "n_gene_x_line_depleting": len(depleting),
    "n_gene_x_line_total": len(bygl),
    "fatal_fraction_by_motif_class": {
        k: {"n": v["n"], "fatal": v["fatal"],
            "fatal_fraction": round(v["fatal"] / v["n"], 4) if v["n"] else None,
            "wilson_95ci": wilson(v["fatal"], v["n"])}
        for k, v in sorted(grp.items())},
    "TEST_STATUS": "UNRUNNABLE",
    "why": "the test compares favourable-motif rows against DISFAVOURED-motif rows, and the "
           "disfavoured group has n = 0 stop-gain rows in the whole 47-gene panel, because the "
           "screen's annotation contains no cytosine with a 5'-G neighbour at all "
           "(T3-Q1-motif-opportunity.json: expected 962 of 3,655 under motif-blind sampling, "
           "observed 0, log10 P = -484.7). With a zero denominator the comparison has no power at "
           "any sample size; it is not a null result, it is an absent contrast.",
}

# ------------------------------------------------------------------ (c) matched background
# enrichment of fatal, per gene x cell line, against that gene's and line's own silent null
mb = []
byglm = collections.defaultdict(list)
for x in miss:
    byglm[(x["gene"], x["cell_line"])].append(x)
for (g, c), xs in sorted(byglm.items()):
    sn = [x for x in xs if x["silent_null_frac_below_cut"] != ""]
    if not sn:
        continue
    base = float(sn[0]["silent_null_frac_below_cut"])
    nsil = int(sn[0]["silent_null_n"])
    nf = sum(1 for x in xs if x["label_public_rule"] == "fatal")
    mb.append({"gene": g, "cell_line": c, "n_missense_changes": len(xs),
               "frac_fatal": round(nf / len(xs), 4),
               "silent_null_frac_below_cut": round(base, 4),
               "n_silent_guides": nsil,
               "enrichment_vs_own_silent_null": round((nf / len(xs)) / base, 3) if base > 0 else None,
               "enrichment_undefined_because_null_is_zero": base == 0})
res["c_matched_background"] = {
    "rule": "every enrichment is the gene's and cell line's own fatal fraction divided by that same "
            "gene's and cell line's silent-guide fraction below the same cut; no panel-wide mean is "
            "used anywhere",
    "n_gene_x_line": len(mb),
    "n_with_zero_silent_null": sum(1 for m in mb if m["enrichment_undefined_because_null_is_zero"]),
    "rows": mb,
}

with open(OUT + "/T3-Q1-prespecified-tests.json", "w", encoding="utf-8") as f:
    json.dump(res, f, indent=1)

print("=== (a1) Spearman of propensity_computed with n_guides ===")
for d in res["a1_propensity_vs_n_guides"]:
    print(f"  {d['set']}: rho={d['spearman_rho_propensity_vs_n_guides']} n={d['n']} "
          f"values={d['propensity_value_counts']} no_propensity={d['n_rows_with_no_propensity']}")
print("\n=== (a2) MCC of the mask ALONE, missense, per gene ===")
for d in res["a2_mask_alone_mcc"]:
    print(f"  {d['set']}  mask={d['mask']}")
    print(f"    mean MCC over genes = {d['mean_mcc_over_genes']}  "
          f"(min {d['min_mcc']}, max {d['max_mcc']}, defined for {d['n_genes_with_defined_mcc']} "
          f"genes, undefined for {d['n_genes_undefined_mcc']})")
print("\n=== (a2) comparator: the D-051 rule 'fatal iff one guide' ===")
for d in res["a2_comparator_guide_count"]:
    print(f"  {d['set']}: mean MCC = {d['mean_mcc_over_genes']} "
          f"(min {d['min_mcc']}, max {d['max_mcc']}, {d['n_genes_with_defined_mcc']} genes)")
print("\n=== (b) stop-gain positive control ===")
print("  STATUS:", res["b_stopgain_positive_control"]["TEST_STATUS"])
for k, v in res["b_stopgain_positive_control"]["fatal_fraction_by_motif_class"].items():
    print(f"    {k}: {v['fatal']}/{v['n']} = {v['fatal_fraction']} CI95 {v['wilson_95ci']}")
print("\n=== (c) matched background: first 6 gene x line rows ===")
for m in res["c_matched_background"]["rows"][:6]:
    print(f"    {m['gene']:9s} {m['cell_line']:8s} fatal {m['frac_fatal']:.3f} vs own silent null "
          f"{m['silent_null_frac_below_cut']:.3f} (n_silent={m['n_silent_guides']}) "
          f"-> {m['enrichment_vs_own_silent_null']}x")
print(f"  gene x line pairs with a ZERO silent null (enrichment undefined): "
      f"{res['c_matched_background']['n_with_zero_silent_null']} of {res['c_matched_background']['n_gene_x_line']}")
print(f"\nwrote {OUT}/T3-Q1-prespecified-tests.json")
