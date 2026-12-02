"""Q3 beta-branch rule: build the row table, then the mandatory increment analysis against
the baseline's buried-bulk feature.

Usage: python -P q3_rule.py <repo_root> <elements_dir> <outdir>
"""
import csv, json, os, sys, collections
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import matthews_corrcoef

ROOT, ELDIR, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
FATAL_CUT = -0.8547
PLDDT_MIN = 70.0
RSA_BURIED = 0.25
BRANCHED = set("IVT")

# ---- propensity scales, transcribed from AAindex (see Q3-propensity_sources.md) ----
HELIX_ODG = {"A": -0.77, "R": -0.68, "N": -0.07, "D": -0.15, "C": -0.23, "Q": -0.33,
             "E": -0.27, "G": 0.00, "H": -0.06, "I": -0.23, "L": -0.62, "K": -0.65,
             "M": -0.50, "F": -0.41, "P": 3.00, "S": -0.35, "T": -0.11, "W": -0.45,
             "Y": -0.17, "V": -0.14}
SHEET_KB = {"A": -0.35, "R": -0.44, "N": -0.38, "D": -0.41, "C": -0.47, "Q": -0.40,
            "E": -0.41, "G": 0.00, "H": -0.46, "I": -0.56, "L": -0.48, "K": -0.41,
            "M": -0.46, "F": -0.55, "P": -0.23, "S": -0.39, "T": -0.48, "W": -0.48,
            "Y": -0.50, "V": -0.53}
HELIX_KL = {"A": -0.04, "R": -0.30, "N": 0.25, "D": 0.27, "C": 0.57, "Q": -0.02,
            "E": -0.33, "G": 1.24, "H": -0.11, "I": -0.26, "L": -0.38, "K": -0.18,
            "M": -0.09, "F": -0.01, "P": None, "S": 0.15, "T": 0.39, "W": 0.21,
            "Y": 0.05, "V": -0.06}
SHEET_KL = {"A": -0.12, "R": 0.34, "N": 1.05, "D": 1.12, "C": -0.63, "Q": 1.67,
            "E": 0.91, "G": 0.76, "H": 1.34, "I": -0.77, "L": 0.15, "K": 0.29,
            "M": -0.71, "F": -0.67, "P": None, "S": 1.45, "T": -0.70, "W": -0.14,
            "Y": -0.49, "V": -0.70}


def rd(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def fnum(r, k):
    try:
        return float(r.get(k, ""))
    except Exception:
        return None


def inum(r, k):
    try:
        return int(float(r.get(k, "")))
    except Exception:
        return None


feat = rd(ROOT + "/features/residue_features.csv")
els = rd(os.path.join(ELDIR, "elements.csv"))
by_acc = collections.defaultdict(list)
for e in els:
    by_acc[e["uniprot_accession"]].append(
        (e["element_type"], int(e["start"]), int(e["end"]), e["evidence_codes"]))

mis = [r for r in feat if r["is_stop_gain"] == "False" and len(r["ref_aa"]) == 1
       and len(r["alt_aa"]) == 1 and r["ref_aa"] != r["alt_aa"] and r["alt_aa"] not in ("*", "X")]

rows = []
for r in mis:
    acc = r["uniprot_accession"]
    cp = inum(r, "canonical_position")
    rsa, pl, vd = fnum(r, "rsa"), fnum(r, "plddt"), fnum(r, "volume_delta_A3")
    buried = rsa is not None and pl is not None and pl >= PLDDT_MIN and rsa < RSA_BURIED
    hits = [(t, s, e, ev) for (t, s, e, ev) in by_acc.get(acc, []) if cp and s <= cp <= e]
    hel = [h for h in hits if h[0] == "Helix"]
    sht = [h for h in hits if h[0] == "Beta strand"]

    def best(hh):
        # the element giving the largest distance to the nearer end
        out = (None, None, None, None)
        bestd = -1
        for (t, s, e, ev) in hh:
            d = min(cp - s, e - cp)
            if d > bestd:
                bestd, out = d, (s, e, e - s + 1, ev)
        return out, bestd
    (hs, he, hlen, hev), hd = best(hel)
    (ss_, se, slen, sev), sd = best(sht)
    lfc = fnum(r, "lfc_mean")
    rows.append({
        "gene": r["gene"], "position": r["position"], "canonical_position": cp,
        "ref_aa": r["ref_aa"], "alt_aa": r["alt_aa"], "editor": r["editor"],
        "cell_line": r["cell_line"], "n_guides": r["n_guides"],
        "uniprot_accession": acc, "rsa": rsa, "plddt": pl,
        "volume_delta_A3": vd, "buried_confident": buried,
        "buried_bulk_baseline": (vd / 60.0) if (buried and vd is not None) else 0.0,
        "ref_beta_branched": r["ref_aa"] in BRANCHED,
        "alt_beta_branched": r["alt_aa"] in BRANCHED,
        "beta_branch_introduced": (r["alt_aa"] in BRANCHED) and (r["ref_aa"] not in BRANCHED),
        "exp_helix_element": bool(hel), "exp_helix_start": hs, "exp_helix_end": he,
        "exp_helix_length": hlen, "exp_helix_min_end_distance": hd if hel else None,
        "exp_helix_evidence": hev,
        "exp_strand_element": bool(sht), "exp_strand_length": slen,
        "exp_strand_min_end_distance": sd if sht else None,
        "dhelix_helix_basin": r["approx_secondary_structure"] == "approx_helix",
        "dG_helix_ONeil_DeGrado_ref": HELIX_ODG[r["ref_aa"]],
        "dG_helix_ONeil_DeGrado_alt": HELIX_ODG[r["alt_aa"]],
        "ddG_helix_ONeil_DeGrado": round(HELIX_ODG[r["alt_aa"]] - HELIX_ODG[r["ref_aa"]], 3),
        "dG_sheet_Kim_Berg_ref": SHEET_KB[r["ref_aa"]],
        "dG_sheet_Kim_Berg_alt": SHEET_KB[r["alt_aa"]],
        "ddG_sheet_Kim_Berg": round(SHEET_KB[r["alt_aa"]] - SHEET_KB[r["ref_aa"]], 3),
        "ddG_helix_Koehl_Levitt": (None if HELIX_KL[r["ref_aa"]] is None or HELIX_KL[r["alt_aa"]] is None
                                   else round(HELIX_KL[r["alt_aa"]] - HELIX_KL[r["ref_aa"]], 3)),
        "ddG_sheet_Koehl_Levitt": (None if SHEET_KL[r["ref_aa"]] is None or SHEET_KL[r["alt_aa"]] is None
                                   else round(SHEET_KL[r["alt_aa"]] - SHEET_KL[r["ref_aa"]], 3)),
        "lfc_mean": lfc, "fatal": (lfc is not None and lfc < FATAL_CUT),
    })

with open(os.path.join(OUT, "Q3-branch_rows.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

res = {"n_rows": len(rows), "fatal_cut": FATAL_CUT,
       "n_fatal": sum(1 for r in rows if r["fatal"])}

# ---- agreement between the UniProt element table and the repo's own feature column ----
agree = {"both_helix": 0, "repo_only": 0, "mine_only": 0}
for r, f in zip(rows, mis):
    repo_h = "Helix" in [x.strip() for x in (f.get("uniprot_feature_types") or "").split(";")]
    if repo_h and r["exp_helix_element"]:
        agree["both_helix"] += 1
    elif repo_h:
        agree["repo_only"] += 1
    elif r["exp_helix_element"]:
        agree["mine_only"] += 1
res["element_table_vs_repo_helix_column"] = agree

# ---- the class, stratified ----
def tab(sel, name):
    s = [r for r in rows if sel(r)]
    n = len(s); nf = sum(1 for r in s if r["fatal"])
    return {"name": name, "n": n, "n_fatal": nf,
            "fatal_rate": round(nf / n, 4) if n else None,
            "n_genes": len({r["gene"] for r in s}),
            "top_gene_share": (round(max(collections.Counter(r["gene"] for r in s).values()) / n, 3)
                               if n else None)}

res["strata"] = [
    tab(lambda r: True, "all missense"),
    tab(lambda r: r["alt_aa"] == "I", "alt=I (the king's class)"),
    tab(lambda r: r["beta_branch_introduced"], "true beta-branch introduction"),
    tab(lambda r: r["ref_beta_branched"] and r["alt_beta_branched"], "branched->branched"),
    tab(lambda r: r["beta_branch_introduced"] and r["exp_helix_element"],
        "branch introduced + experimental helix"),
    tab(lambda r: r["beta_branch_introduced"] and r["exp_helix_element"]
        and (r["exp_helix_min_end_distance"] or 0) >= 2,
        "branch introduced + experimental helix interior (>=2 from each end)"),
    tab(lambda r: r["alt_aa"] == "I" and r["exp_helix_element"]
        and (r["exp_helix_min_end_distance"] or 0) >= 2,
        "alt=I + experimental helix interior"),
    tab(lambda r: r["beta_branch_introduced"] and r["dhelix_helix_basin"],
        "branch introduced + dihedral helix basin"),
]

# ---- constant sweep: element length and end distance ----
sweep = []
for minlen in (0, 4, 6, 8, 10):
    for mind in (0, 1, 2, 3, 4):
        for pop, popname in ((lambda r: r["beta_branch_introduced"], "branch_introduced"),
                             (lambda r: r["alt_aa"] == "I", "alt_is_I")):
            s = [r for r in rows if pop(r) and r["exp_helix_element"]
                 and (r["exp_helix_length"] or 0) >= minlen
                 and (r["exp_helix_min_end_distance"] or 0) >= mind]
            n = len(s); nf = sum(1 for x in s if x["fatal"])
            # MCC of the rule used as a standalone predictor over ALL missense rows
            fire = set(id(x) for x in s)
            y = np.array([1 if r["fatal"] else 0 for r in rows])
            p = np.array([1 if id(r) in fire else 0 for r in rows])
            mcc = float(matthews_corrcoef(y, p)) if p.sum() and p.sum() < len(p) else None
            sweep.append({"population": popname, "min_element_length": minlen,
                          "min_end_distance": mind, "n_fires": n, "n_fatal_among_fires": nf,
                          "fatal_rate": round(nf / n, 4) if n else None,
                          "mcc_as_standalone_over_all_missense": None if mcc is None else round(mcc, 4),
                          "n_genes": len({x["gene"] for x in s})})
res["sweep"] = sweep

# ---- the mandatory increment analysis ----
def build(population, feature_sets, label, group_col="gene"):
    sub = [r for r in rows if population(r)]
    y = np.array([1 if r["fatal"] else 0 for r in sub])
    groups = np.array([r[group_col] for r in sub])
    out = {"population": label, "n": len(sub), "n_fatal": int(y.sum()),
           "n_genes": len(set(groups)), "models": []}
    if y.sum() < 10 or len(set(groups)) < 5:
        out["note"] = ("not scored: fewer than 10 fatal rows or fewer than 5 genes; "
                       "a cross-validated MCC here would be the D-308 trap")
        return out
    for fname, cols in feature_sets:
        X = np.array([[c(r) for c in cols] for r in sub], dtype=float)
        pred = np.zeros(len(sub))
        gkf = GroupKFold(n_splits=5)
        for tr, te in gkf.split(X, y, groups):
            if y[tr].sum() == 0 or y[tr].sum() == len(tr):
                pred[te] = 0.0
                continue
            m = LogisticRegression(max_iter=2000, class_weight=None)
            m.fit(X[tr], y[tr])
            pred[te] = m.predict_proba(X[te])[:, 1]
        # same-budget threshold, as features/baseline.py does: call exactly n_fatal positive
        k = int(y.sum())
        order = np.argsort(-pred)
        call = np.zeros(len(sub), dtype=int)
        call[order[:k]] = 1
        mcc = float(matthews_corrcoef(y, call)) if call.sum() and call.sum() < len(call) else None
        out["models"].append({"features": fname,
                              "mcc_grouped5foldCV_same_budget": None if mcc is None else round(mcc, 4)})
    return out

BB = lambda r: r["buried_bulk_baseline"]
RSAf = lambda r: r["rsa"] if r["rsa"] is not None else 0.5
VD = lambda r: r["volume_delta_A3"] if r["volume_delta_A3"] is not None else 0.0


def ruleflag(minlen=6, mind=2, introduced_only=True):
    def f(r):
        ok = r["beta_branch_introduced"] if introduced_only else r["alt_beta_branched"]
        return 1.0 if (ok and r["exp_helix_element"]
                       and (r["exp_helix_length"] or 0) >= minlen
                       and (r["exp_helix_min_end_distance"] or 0) >= mind) else 0.0
    return f


def propdelta(r):
    # helix penalty only where the backbone is actually a measured helix interior
    if r["exp_helix_element"] and (r["exp_helix_min_end_distance"] or 0) >= 2:
        return r["ddG_helix_ONeil_DeGrado"]
    return 0.0


SETS = [
    ("buried_bulk only", [BB]),
    ("branch_rule only", [ruleflag()]),
    ("buried_bulk + branch_rule", [BB, ruleflag()]),
    ("buried_bulk + rsa + volume_delta", [BB, RSAf, VD]),
    ("buried_bulk + rsa + volume_delta + branch_rule", [BB, RSAf, VD, ruleflag()]),
    ("buried_bulk + rsa + volume_delta + helix_propensity_delta_gated", [BB, RSAf, VD, propdelta]),
    ("branch_rule_relaxed_alt_branched only", [ruleflag(introduced_only=False)]),
    ("buried_bulk + rsa + volume_delta + branch_rule_relaxed", [BB, RSAf, VD, ruleflag(introduced_only=False)]),
]

res["increment"] = [
    build(lambda r: True, SETS, "all missense, 47 genes"),
    build(lambda r: r["alt_aa"] == "I", SETS, "alt=I rows only"),
    build(lambda r: r["beta_branch_introduced"], SETS, "true beta-branch introduction only"),
]

# ---- de facto held-out genes: the 8 panel genes absent from ffff-proto5 ----
proto5 = set(json.load(open(ROOT + "/starter/sandboxes/ffff-proto5/public.json"))["genes"])
heldout = sorted({r["gene"] for r in rows} - proto5)
res["de_facto_heldout_genes"] = heldout
res["heldout_strata"] = [
    tab(lambda r, g=set(heldout): r["gene"] in g, "all missense, 8 non-proto5 genes"),
    tab(lambda r, g=set(heldout): r["gene"] in g and r["alt_aa"] == "I", "alt=I, 8 non-proto5 genes"),
    tab(lambda r, g=set(heldout): r["gene"] in g and r["beta_branch_introduced"],
        "branch introduced, 8 non-proto5 genes"),
]

# ---- what else differs between the groups (the mandatory confound list) ----
def confound(sel, name):
    s = [r for r in rows if sel(r)]
    o = [r for r in rows if not sel(r)]

    def m(xs, k):
        v = [x[k] for x in xs if x[k] is not None]
        return round(sum(v) / len(v), 3) if v else None
    return {"name": name, "n_in": len(s), "n_out": len(o),
            "mean_rsa_in": m(s, "rsa"), "mean_rsa_out": m(o, "rsa"),
            "mean_plddt_in": m(s, "plddt"), "mean_plddt_out": m(o, "plddt"),
            "mean_volume_delta_in": m(s, "volume_delta_A3"), "mean_volume_delta_out": m(o, "volume_delta_A3"),
            "editors_in": dict(collections.Counter(r["editor"] for r in s)),
            "cell_lines_in": dict(collections.Counter(r["cell_line"] for r in s)),
            "top3_genes_in": collections.Counter(r["gene"] for r in s).most_common(3),
            "mean_n_guides_in": round(sum(float(r["n_guides"]) for r in s) / len(s), 3) if s else None,
            "mean_n_guides_out": round(sum(float(r["n_guides"]) for r in o) / len(o), 3) if o else None}

res["confounds"] = [
    confound(lambda r: r["alt_aa"] == "I", "alt=I vs rest"),
    confound(lambda r: r["beta_branch_introduced"], "branch introduced vs rest"),
    confound(lambda r: r["beta_branch_introduced"] and r["exp_helix_element"]
             and (r["exp_helix_min_end_distance"] or 0) >= 2, "fired rule vs rest"),
]

# ---- scale disagreement on the substitutions this rule touches ----
res["scale_disagreement"] = [
    {"substitution": f"{a}>I",
     "ddG_helix_ONeil_DeGrado": round(HELIX_ODG["I"] - HELIX_ODG[a], 3),
     "ddG_helix_Koehl_Levitt": round(HELIX_KL["I"] - HELIX_KL[a], 3),
     "ddG_sheet_Kim_Berg": round(SHEET_KB["I"] - SHEET_KB[a], 3),
     "ddG_sheet_Koehl_Levitt": round(SHEET_KL["I"] - SHEET_KL[a], 3),
     "signs_agree_helix": (HELIX_ODG["I"] - HELIX_ODG[a] > 0) == (HELIX_KL["I"] - HELIX_KL[a] > 0)}
    for a in ("T", "V", "M", "A")]

json.dump(res, open(os.path.join(OUT, "Q3-branch_rule_results.json"), "w"), indent=1)
print("wrote", OUT)
print(json.dumps({k: res[k] for k in ("n_rows", "n_fatal", "element_table_vs_repo_helix_column",
                                      "strata", "de_facto_heldout_genes", "heldout_strata",
                                      "scale_disagreement")}, indent=1))
