"""T3-Q2 part 3: the kill-criterion test.

Q2's kill criterion: "if the per-line contrast disappears once normalised against the
silent and non-targeting nulls, say so". Part 2 showed the MISSENSE contrast disappears
and the NONSENSE contrast survives in raw LFC units. This script asks the harder
question: does the NONSENSE contrast survive once each line's own dynamic range is
divided out? The statistic is

    R(gene, line) = -[mean(gene nonsense) - mean(gene silent)]
                    / -[mean(EEF2 missense) - mean(EEF2 silent)]

i.e. the gene's matched depletion expressed in units of that line's own measured
depletion of an indispensable gene. If R is flat across lines, the raw per-line
difference was screen sensitivity and nothing else.

Bootstrap resamples guides in all four groups, so the denominator's own instability
(A375's EEF2 range is only 0.118) shows up in the interval instead of being hidden.

Usage: python -P t3q2_ratio.py <guide_lfc.csv> <out dir>
"""
import sys, os
import numpy as np
import pandas as pd

df = pd.read_csv(sys.argv[1])
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
df["LFC"] = pd.to_numeric(df["LFC"], errors="coerce")
df = df.dropna(subset=["LFC"])
df = df[df.editor == "be3"]
LINES = ["HAP1", "MELJUSO", "OVCAR8", "HA1E", "A375"]
rng = np.random.default_rng(20261202)
B = 10000


def grab(gene, line, cat):
    return df[(df.gene == gene) & (df.cell_line == line) & (df.category == cat)].LFC.values


rows = []
for gene in ["BCL2L1", "BCL2L2", "MCL1", "BAX", "BAK1", "FAS", "TNFSF10", "PMAIP1", "CD81"]:
    for cat in ["Nonsense", "Missense"]:
        for line in LINES:
            v, s = grab(gene, line, cat), grab(gene, line, "Silent")
            em, es = grab("EEF2", line, "Missense"), grab("EEF2", line, "Silent")
            if len(v) < 2 or len(s) < 2:
                rows.append(dict(gene=gene, category=cat, cell_line=line, n=len(v),
                                 n_silent=len(s), R=float("nan"), R_lo=float("nan"),
                                 R_hi=float("nan"), note="n<2, no interval"))
                continue
            num = s.mean() - v.mean()
            den = es.mean() - em.mean()
            R = num / den
            bs = np.empty(B)
            for i in range(B):
                n_ = rng.choice(s, len(s), True).mean() - rng.choice(v, len(v), True).mean()
                d_ = rng.choice(es, len(es), True).mean() - rng.choice(em, len(em), True).mean()
                bs[i] = n_ / d_ if d_ != 0 else np.nan
            bs = bs[~np.isnan(bs)]
            rows.append(dict(gene=gene, category=cat, cell_line=line, n=len(v), n_silent=len(s),
                             matched_depletion=float(num), eef2_range=float(den), R=float(R),
                             R_lo=float(np.percentile(bs, 2.5)), R_hi=float(np.percentile(bs, 97.5)),
                             note=""))
r = pd.DataFrame(rows)
r.to_csv(os.path.join(OUT, "T3-Q2-ratio-kill-test.csv"), index=False)

# Direct between-line test: is line X's R different from A375's R? Bootstrap the difference.
diff_rows = []
for gene in ["BCL2L1", "BCL2L2", "BAX", "BAK1", "FAS", "TNFSF10", "PMAIP1"]:
    for cat in ["Nonsense", "Missense"]:
        for line in LINES:
            if line == "A375":
                continue
            sets = {}
            ok = True
            for L in (line, "A375"):
                sets[L] = dict(v=grab(gene, L, cat), s=grab(gene, L, "Silent"),
                               em=grab("EEF2", L, "Missense"), es=grab("EEF2", L, "Silent"))
                if len(sets[L]["v"]) < 2:
                    ok = False
            if not ok:
                continue
            bs = np.empty(B)
            for i in range(B):
                out = {}
                for L in (line, "A375"):
                    d = sets[L]
                    n_ = rng.choice(d["s"], len(d["s"]), True).mean() - rng.choice(d["v"], len(d["v"]), True).mean()
                    dd = rng.choice(d["es"], len(d["es"]), True).mean() - rng.choice(d["em"], len(d["em"]), True).mean()
                    out[L] = n_ / dd if dd != 0 else np.nan
                bs[i] = out[line] - out["A375"]
            bs = bs[~np.isnan(bs)]
            pt = ((sets[line]["s"].mean() - sets[line]["v"].mean())
                  / (sets[line]["es"].mean() - sets[line]["em"].mean())) - \
                 ((sets["A375"]["s"].mean() - sets["A375"]["v"].mean())
                  / (sets["A375"]["es"].mean() - sets["A375"]["em"].mean()))
            diff_rows.append(dict(gene=gene, category=cat, line=line, ref="A375",
                                  dR=float(pt), dR_lo=float(np.percentile(bs, 2.5)),
                                  dR_hi=float(np.percentile(bs, 97.5)),
                                  excludes_zero=bool(np.percentile(bs, 2.5) > 0 or np.percentile(bs, 97.5) < 0)))
d = pd.DataFrame(diff_rows)
d.to_csv(os.path.join(OUT, "T3-Q2-ratio-between-line.csv"), index=False)

# BAX / BAK1 upside test: is loss of a pore former ENRICHING vs its own silent guides?
up_rows = []
for gene in ["BAX", "BAK1", "PMAIP1", "TNFSF10", "FAS"]:
    for cat in ["Nonsense", "Missense"]:
        for line in LINES:
            v, s = grab(gene, line, cat), grab(gene, line, "Silent")
            if len(v) < 2 or len(s) < 2:
                continue
            bs = np.array([rng.choice(v, len(v), True).mean() - rng.choice(s, len(s), True).mean()
                           for _ in range(B)])
            up_rows.append(dict(gene=gene, category=cat, cell_line=line, n=len(v),
                                diff=float(v.mean() - s.mean()),
                                lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)),
                                enriching_ci_excl_zero=bool(np.percentile(bs, 2.5) > 0),
                                depleting_ci_excl_zero=bool(np.percentile(bs, 97.5) < 0)))
u = pd.DataFrame(up_rows)
u.to_csv(os.path.join(OUT, "T3-Q2-poreformer-direction.csv"), index=False)


def show(t, x):
    print("\n==== " + t + " ====")
    print(x.to_string(index=False))


show("R = matched depletion in units of the line's OWN EEF2 range, NONSENSE",
     r[(r.category == "Nonsense")][["gene", "cell_line", "n", "matched_depletion",
                                    "eef2_range", "R", "R_lo", "R_hi"]].round(3))
show("R, MISSENSE (BCL2L1 and MCL1 only)",
     r[(r.category == "Missense") & r.gene.isin(["BCL2L1", "MCL1", "BAX"])]
     [["gene", "cell_line", "n", "matched_depletion", "eef2_range", "R", "R_lo", "R_hi"]].round(3))
show("Between-line difference in R, vs A375 (the kill-criterion test)",
     d.round(3))
show("Pore-former / ligand direction vs own silent guides",
     u.round(3))
print("\nwrote three files to", OUT)
