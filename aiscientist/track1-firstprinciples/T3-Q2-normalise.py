"""T3-Q2: normalise the per-cell-line apoptosis-gene depletion against matched nulls.

Usage:  python -P t3q2_normalise.py <path to guide_lfc.csv> <out dir>

Everything here is COMPUTED from the local screen table. Nothing is observed externally.
"""
import sys, os, json
import numpy as np
import pandas as pd

LFC_PATH = sys.argv[1]
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)

df = pd.read_csv(LFC_PATH)
df["LFC"] = pd.to_numeric(df["LFC"], errors="coerce")
df = df.dropna(subset=["LFC"])

APOP = ["BCL2L1", "BCL2L2", "MCL1", "BAX", "BAK1", "FAS", "TNFSF10", "PMAIP1"]
CTRL_POS = ["EEF2"]
CTRL_NEG = ["CD81"]
LINES = ["HAP1", "MELJUSO", "OVCAR8", "HA1E", "A375"]

rep = {}

# ---------- 1. the two matched nulls, per (cell_line, editor) ----------
# Non-targeting: README says the 671 "No Mutation" guides are the SAME guides repeated
# in every one of the 47 gene files. Dedupe by guide_id or they are counted 47 times.
ntc_rows = []
sil_rows = []
for (line, ed), g in df.groupby(["cell_line", "editor"]):
    ntc = g[g.category == "No Mutation"].drop_duplicates(subset=["guide_id"])
    sil = g[g.category == "Silent"]
    for tag, sub, store in (("ntc", ntc, ntc_rows), ("silent", sil, sil_rows)):
        v = sub.LFC.values
        mad = float(np.median(np.abs(v - np.median(v))))
        store.append(dict(cell_line=line, editor=ed, null=tag, n=len(v),
                          mean=float(v.mean()), median=float(np.median(v)),
                          sd=float(v.std(ddof=1)), mad_sd=float(1.4826 * mad),
                          p05=float(np.percentile(v, 5)), p01=float(np.percentile(v, 1))))
nulls = pd.DataFrame(ntc_rows + sil_rows)
nulls.to_csv(os.path.join(OUT, "T3-Q2-nulls.csv"), index=False)
rep["nulls"] = nulls.to_dict("records")

nullidx = {(r["cell_line"], r["editor"], r["null"]): r for r in nulls.to_dict("records")}

# ---------- 2. per-line dynamic range (screen sensitivity) ----------
# EEF2 is the designed indispensable positive control. Range = how far the screen can
# push a gene that the cell certainly needs, measured from the non-targeting centre.
rng_rows = []
for (line, ed), g in df.groupby(["cell_line", "editor"]):
    c = nullidx[(line, ed, "ntc")]["median"]
    e = g[g.gene.isin(CTRL_POS)]
    for cat in ("Missense", "Nonsense", "ALL_EDITED"):
        sub = e[e.category != "No Mutation"] if cat == "ALL_EDITED" else e[e.category == cat]
        if len(sub) == 0:
            continue
        rng_rows.append(dict(cell_line=line, editor=ed, basis=f"EEF2_{cat}", n=len(sub),
                             mean_lfc=float(sub.LFC.mean()),
                             range_from_ntc=float(c - sub.LFC.mean())))
ranges = pd.DataFrame(rng_rows)
ranges.to_csv(os.path.join(OUT, "T3-Q2-sensitivity-range.csv"), index=False)
rep["ranges"] = ranges.to_dict("records")
rngidx = {(r["cell_line"], r["editor"], r["basis"]): r for r in ranges.to_dict("records")}

# ---------- 3. per gene x line x editor x category, three normalisations ----------
rows = []
for (gene, line, ed, cat), g in df[df.gene.isin(APOP + CTRL_POS + CTRL_NEG)].groupby(
        ["gene", "cell_line", "editor", "category"]):
    if cat == "No Mutation":
        continue
    v = g.LFC.values
    n = len(v)
    ntc = nullidx[(line, ed, "ntc")]
    sil = nullidx[(line, ed, "silent")]
    rr = rngidx.get((line, ed, "EEF2_ALL_EDITED"))
    m = float(v.mean())
    se = float(v.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan")
    rows.append(dict(
        gene=gene, cell_line=line, editor=ed, category=cat, n_guides=n,
        mean_lfc=m, sd_lfc=float(v.std(ddof=1)) if n > 1 else float("nan"), se_lfc=se,
        # (a) z against the NON-TARGETING null: removes per-line offset and spread
        z_vs_ntc=(m - ntc["median"]) / ntc["mad_sd"],
        # (b) z against the SILENT null: matched for library, delivery, guide composition
        z_vs_silent=(m - sil["median"]) / sil["mad_sd"],
        # (c) t-like signal-to-noise of the gene's own mean against the ntc centre
        t_vs_ntc=(m - ntc["median"]) / se if n > 1 else float("nan"),
        # (d) fraction of the line's own EEF2 dynamic range -- the EEF2-gradient correction
        frac_eef2_range=((ntc["median"] - m) / rr["range_from_ntc"]) if rr and rr["range_from_ntc"] else float("nan"),
        # fraction of guides below the line's own 5th-percentile non-targeting cut
        frac_below_ntc_p05=float((v < ntc["p05"]).mean()),
        ntc_median=ntc["median"], ntc_mad_sd=ntc["mad_sd"],
        silent_median=sil["median"], silent_mad_sd=sil["mad_sd"],
        eef2_range=rr["range_from_ntc"] if rr else float("nan"),
    ))
norm = pd.DataFrame(rows).sort_values(["gene", "category", "cell_line", "editor"])
norm.to_csv(os.path.join(OUT, "T3-Q2-apoptosis-normalised.csv"), index=False)

# ---------- 4. WITHIN-GUIDE PAIRED contrast: the strongest form ----------
# The same guides appear in every cell line (BE3). Pair each guide's LFC across lines,
# so guide composition cannot explain a difference. Reference line = A375 (least BCL2L1
# depletion in F3). Paired difference per guide, bootstrap CI over guides.
rng = np.random.default_rng(20261202)

def paired(gene, cat, line_a, line_b, editor="be3"):
    s = df[(df.gene == gene) & (df.category == cat) & (df.editor == editor)]
    a = s[s.cell_line == line_a].set_index("guide_id").LFC
    b = s[s.cell_line == line_b].set_index("guide_id").LFC
    common = a.index.intersection(b.index)
    if len(common) < 3:
        return None
    d = (a.loc[common] - b.loc[common]).values
    boot = np.array([rng.choice(d, len(d), replace=True).mean() for _ in range(5000)])
    return dict(gene=gene, category=cat, editor=editor, line=line_a, ref_line=line_b,
                n_paired_guides=int(len(common)), mean_paired_diff=float(d.mean()),
                sd_paired_diff=float(d.std(ddof=1)),
                ci95_lo=float(np.percentile(boot, 2.5)), ci95_hi=float(np.percentile(boot, 97.5)),
                frac_guides_lower=float((d < 0).mean()))

pair_rows = []
for gene in APOP + CTRL_POS + CTRL_NEG:
    for cat in ("Missense", "Nonsense", "Silent"):
        for line in LINES:
            if line == "A375":
                continue
            r = paired(gene, cat, line, "A375")
            if r:
                pair_rows.append(r)
paired_df = pd.DataFrame(pair_rows)
paired_df.to_csv(os.path.join(OUT, "T3-Q2-paired-vs-A375.csv"), index=False)

# ---------- 5. RATIO-normalised paired contrast: paired diff / that pair's EEF2 diff ----------
# If the whole per-line difference is screen sensitivity, then every gene's paired
# difference should be the same multiple of EEF2's. Dividing kills the sensitivity term.
eef2_pair = {(r["line"], r["category"]): r["mean_paired_diff"]
             for r in pair_rows if r["gene"] == "EEF2"}
ratio_rows = []
for r in pair_rows:
    k = (r["line"], r["category"])
    if k in eef2_pair and eef2_pair[k] != 0:
        ratio_rows.append(dict(gene=r["gene"], category=r["category"], line=r["line"],
                               ref_line=r["ref_line"], n_paired_guides=r["n_paired_guides"],
                               mean_paired_diff=r["mean_paired_diff"],
                               eef2_paired_diff=eef2_pair[k],
                               ratio_to_eef2=r["mean_paired_diff"] / eef2_pair[k]))
pd.DataFrame(ratio_rows).to_csv(os.path.join(OUT, "T3-Q2-paired-ratio-to-EEF2.csv"), index=False)

# ---------- 6. printed digest ----------
def show(title, d):
    print("\n==== " + title + " ====")
    print(d.to_string(index=False))

show("NULLS per line/editor", nulls.round(4))
show("EEF2 dynamic range per line/editor", ranges.round(4))
for cat in ("Missense", "Nonsense", "Silent"):
    piv = norm[(norm.category == cat) & (norm.editor == "be3")].pivot_table(
        index="gene", columns="cell_line", values="z_vs_silent")
    if len(piv):
        show(f"z_vs_silent, {cat}, BE3", piv.reindex(columns=LINES).round(3).reset_index())
    piv2 = norm[(norm.category == cat) & (norm.editor == "be3")].pivot_table(
        index="gene", columns="cell_line", values="frac_eef2_range")
    if len(piv2):
        show(f"frac of EEF2 range, {cat}, BE3", piv2.reindex(columns=LINES).round(3).reset_index())
show("n_guides, Missense, BE3", norm[(norm.category == "Missense") & (norm.editor == "be3")]
     .pivot_table(index="gene", columns="cell_line", values="n_guides").reindex(columns=LINES).reset_index())
show("PAIRED vs A375 (missense)", paired_df[paired_df.category == "Missense"].round(4))
show("PAIRED ratio to EEF2 (missense)", pd.DataFrame(ratio_rows).query("category=='Missense'").round(4))
show("A375 BE3 vs BE4 (missense)", norm[(norm.category == "Missense") & (norm.cell_line == "A375")]
     [["gene", "editor", "n_guides", "mean_lfc", "z_vs_silent", "frac_eef2_range"]].round(4))

with open(os.path.join(OUT, "T3-Q2-normalisation-report.json"), "w") as f:
    json.dump(rep, f, indent=1)
print("\nwrote to", OUT)
