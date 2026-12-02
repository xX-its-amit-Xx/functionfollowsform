"""T3-Q2 part 2: the GENE-AND-LINE-MATCHED background test.

The king's plan requires every enrichment to be reported against the silent-guide null
for THE SAME GENE and THE SAME CELL LINE, never a panel-wide mean. This script does that,
and it is the test that decides Q2's kill criterion.

Usage:  python -P t3q2_matched.py <guide_lfc.csv> <out dir>
"""
import sys, os
import numpy as np
import pandas as pd

df = pd.read_csv(sys.argv[1])
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
df["LFC"] = pd.to_numeric(df["LFC"], errors="coerce")
df = df.dropna(subset=["LFC"])

GENES = ["BCL2L1", "BCL2L2", "MCL1", "BAX", "BAK1", "FAS", "TNFSF10", "PMAIP1", "EEF2", "CD81"]
LINES = ["HAP1", "MELJUSO", "OVCAR8", "HA1E", "A375"]
rng = np.random.default_rng(20261202)


def boot_diff(a, b, n=5000):
    """Bootstrap CI for mean(a) - mean(b), resampling each group independently."""
    if len(a) < 2 or len(b) < 2:
        return float("nan"), float("nan")
    s = np.array([rng.choice(a, len(a), True).mean() - rng.choice(b, len(b), True).mean()
                  for _ in range(n)])
    return float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))


# per-line EEF2 dynamic range, measured the same matched way: EEF2 missense minus EEF2 silent
eef2_range = {}
for (line, ed), g in df[df.gene == "EEF2"].groupby(["cell_line", "editor"]):
    mm = g[g.category == "Missense"].LFC
    ss = g[g.category == "Silent"].LFC
    eef2_range[(line, ed)] = float(ss.mean() - mm.mean())

rows = []
for (gene, line, ed), g in df[df.gene.isin(GENES)].groupby(["gene", "cell_line", "editor"]):
    sil = g[g.category == "Silent"].LFC.values
    ntc = g[g.category == "No Mutation"].drop_duplicates(subset=["guide_id"]).LFC.values
    rr = eef2_range.get((line, ed), float("nan"))
    for cat in ("Missense", "Nonsense"):
        v = g[g.category == cat].LFC.values
        if len(v) == 0:
            continue
        d_sil = float(v.mean() - sil.mean()) if len(sil) else float("nan")
        lo, hi = boot_diff(v, sil) if len(sil) else (float("nan"), float("nan"))
        d_ntc = float(v.mean() - ntc.mean())
        lo2, hi2 = boot_diff(v, ntc)
        rows.append(dict(
            gene=gene, cell_line=line, editor=ed, category=cat,
            n=len(v), n_gene_silent=len(sil), n_ntc=len(ntc),
            mean_lfc=float(v.mean()), gene_silent_mean=float(sil.mean()) if len(sil) else float("nan"),
            ntc_mean=d_ntc + float(v.mean()) - d_ntc if False else float(ntc.mean()),
            # the matched contrast: this gene's own silent guides, this line
            diff_vs_gene_silent=d_sil, ci_lo_gene_silent=lo, ci_hi_gene_silent=hi,
            sig_vs_gene_silent=bool(not np.isnan(lo) and hi < 0),
            # the non-targeting contrast, for comparison
            diff_vs_ntc=d_ntc, ci_lo_ntc=lo2, ci_hi_ntc=hi2,
            sig_vs_ntc=bool(hi2 < 0),
            # scaled by this line's own EEF2 range measured the same matched way
            eef2_matched_range=rr,
            frac_eef2_matched=(-d_sil / rr) if rr and not np.isnan(rr) and rr != 0 else float("nan"),
        ))
m = pd.DataFrame(rows)
m.to_csv(os.path.join(OUT, "T3-Q2-matched-background.csv"), index=False)


def show(t, d):
    print("\n==== " + t + " ====")
    print(d.to_string(index=False))


print("EEF2 matched range (EEF2 silent mean - EEF2 missense mean), per line/editor:")
for k, v in sorted(eef2_range.items()):
    print(f"  {k}: {v:.4f}")

be3 = m[m.editor == "be3"]
for cat in ("Missense", "Nonsense"):
    s = be3[be3.category == cat]
    show(f"{cat}: mean LFC minus THIS GENE's silent guides, same line (negative = depleted)",
         s.pivot_table(index="gene", columns="cell_line", values="diff_vs_gene_silent")
          .reindex(columns=LINES).round(4).reset_index())
    show(f"{cat}: CI95 excludes zero on the downside? (matched to gene's own silent guides)",
         s.pivot_table(index="gene", columns="cell_line", values="sig_vs_gene_silent", aggfunc="first")
          .reindex(columns=LINES).reset_index())
    show(f"{cat}: that matched contrast as a fraction of the line's own EEF2 matched range",
         s.pivot_table(index="gene", columns="cell_line", values="frac_eef2_matched")
          .reindex(columns=LINES).round(3).reset_index())
    show(f"{cat}: n guides",
         s.pivot_table(index="gene", columns="cell_line", values="n")
          .reindex(columns=LINES).reset_index())

show("BCL2L1 and MCL1 full detail, BE3",
     be3[be3.gene.isin(["BCL2L1", "MCL1"])][
         ["gene", "cell_line", "category", "n", "n_gene_silent", "mean_lfc", "gene_silent_mean",
          "diff_vs_gene_silent", "ci_lo_gene_silent", "ci_hi_gene_silent", "frac_eef2_matched"]].round(4))
print("\nwrote", os.path.join(OUT, "T3-Q2-matched-background.csv"))
