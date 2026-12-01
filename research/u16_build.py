"""Build the ffff-proto box tables from the curated Zenodo-4 file (public, CC BY 4.0)."""
import json, sys
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score  # noqa

SRC = "C:/Temp/ffff/curated/guide_lfc.csv"
OUT = "starter/sandboxes/ffff-proto/private/"
SCREENS = ["HAP1", "MELJUSO", "OVCAR8"]
CLASS = {}
for cls, gl in {
 "tumour_suppressor": "BRCA1 BRCA2 NF1 NF2 CUL3 FBXO42 ARNT",
 "oncogene_signalling": "KRAS NRAS HRAS ERBB2 PIK3CA YAP1 MCL1",
 "core_machinery": "KPNB1 EEF2 SF3B1 HNRNPU POLR1C PSMA6 RPS20 TFRC SNRPD1 ELOF1 NUDT5 HPRT1",
 "apoptosis_death": "BAK1 BAX BCL2L1 BCL2L2 FAS PMAIP1 TNFSF10",
 "transcription_factor": "FOXA2 PAX8 SOX10 NFE2L2 MED12 PELP1",
 "other": "CD33 CD81 ICAM1 STEAP3 PEX10 PEX6 RNH1 SLC25A28"}.items():
    for g in gl.split(): CLASS[g] = cls

d = pd.read_csv(SRC)
d = d[(d.editor == "be3") & d.cell_line.isin(SCREENS)]
ctrl = d[d.category == "No Mutation"]
ed = d[d.first_edit_pos.notna()].copy()
ed["position"] = ed.first_edit_pos.astype(int)
ed["alt_aa"] = ed.first_edit_alt
ed["ref_aa"] = ed.first_edit_ref
# gene-level stop-gain vs control AUC on the 3 screens (mean of per-screen AUCs)
auc = {}
for g, gg in ed.groupby("gene"):
    a = []
    for s in SCREENS:
        ns = gg[(gg.cell_line == s) & (gg.alt_aa == "*")].LFC.values
        c = ctrl[ctrl.cell_line == s].LFC.values
        if len(ns) >= 3:
            # P(stop-gain LFC < control LFC)
            r = pd.Series(np.concatenate([ns, c])).rank().values[:len(ns)]
            a.append(1 - (r.sum() - len(ns)*(len(ns)+1)/2) / (len(ns)*len(c)))
    auc[g] = float(np.mean(a)) if a else None
rows = (ed.groupby(["gene", "position", "ref_aa", "alt_aa"])
        .agg(lfc=("LFC", "mean"), n_guides=("guide_id", "nunique"), n_obs=("LFC", "size")).reset_index())
rows["lfc"] = rows.lfc.round(4)
usable = sorted(g for g, a in auc.items() if a is not None)
print(len(usable), "usable genes (>=3 stop-gains in some screen):", len(rows), "rows")
json.dump({"auc": auc, "class": CLASS}, open("C:/Temp/ffff/proto_gene_auc.json", "w"), indent=1)
ranked = sorted(usable, key=lambda g: auc[g])
for g in ranked: print(g, round(auc[g], 3), CLASS.get(g), int((rows.gene == g).sum()))
rows.to_pickle("C:/Temp/ffff/proto_rows.pkl")

# ---- part 2: split and write ----
HELD = "BAX ICAM1 ERBB2 PEX6 FBXO42 MED12 SF3B1 KPNB1 CUL3 BCL2L1".split()
PER_GENE = 12
rng = np.random.RandomState(16)
use = rows[rows.gene.isin(usable)]
dev = use[~use.gene.isin(HELD)]
cases, meta = [], {}
for g in HELD:
    gg = use[use.gene == g]
    stop = gg[gg.alt_aa == "*"]
    mis = gg[gg.alt_aa != "*"]
    ns = min(len(stop), PER_GENE // 3)
    pick = pd.concat([stop.sample(ns, random_state=rng), mis.sample(PER_GENE - ns, random_state=rng)])
    for _, r in pick.sort_values("position").iterrows():
        cid = f"{g}_{r.ref_aa}{r.position}{r.alt_aa}"
        cases.append({"id": cid, "input": {"gene": g, "position": int(r.position), "alt_aa": r.alt_aa},
                      "truth": {"lfc": [float(r.lfc)], "n_guides": [int(r.n_guides)]}})
        meta[cid] = {"gene": g, "position": int(r.position), "lfc": float(r.lfc), "n_guides": int(r.n_guides),
                     "gene_class": CLASS[g], "stop_gain_auc": round(auc[g], 3)}
ho = pd.DataFrame([{**c["input"], "lfc": c["truth"]["lfc"][0], "n_guides": c["truth"]["n_guides"][0]} for c in cases])
# replay table = all dev rows + ONLY the 120 listed held-out rows (the kit refuses requests for those); other rows of held-out genes are dropped
pd.concat([dev[["gene", "position", "alt_aa", "lfc", "n_guides"]], ho]).to_csv(OUT + "lfc.csv", index=False)
json.dump(cases, open(OUT + "held_out.json", "w"), indent=1)
json.dump(meta, open(OUT + "case_meta.json", "w"), indent=1)

def valid_set(order, minsep=10, k=10):
    chosen = []
    for c in order:
        if all(meta[c]["gene"] != meta[o]["gene"] or abs(meta[c]["position"] - meta[o]["position"]) >= minsep for o in chosen):
            chosen.append(c)
        if len(chosen) == k: break
    return chosen
order = sorted(meta, key=lambda c: meta[c]["lfc"])
picks = valid_set(order)
json.dump({"selection": {"picks": picks}, "lfc": {"lfc": {c: meta[c]["lfc"] for c in meta}}},
          open(OUT + "reference.json", "w"), indent=1)
print(len(dev), "dev rows", dev.gene.nunique(), "dev genes;", len(cases), "held-out cases; truth top10:", picks)
