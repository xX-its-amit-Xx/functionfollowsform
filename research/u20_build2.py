"""Build the ffff-proto2 box: per-protein task, residue-level hold-out, binary fatal labels (D-013, D-017).

Run from the repository root (the folder that holds `starter/`):
    cd starter && uv run --with pandas python -P ../research/u20_build2.py

Source: the curated table from data/curate_zenodo.py, passed as the first argument
(default C:/Temp/ffff/curated/guide_lfc.csv). Hanna et al. 2021 base-editing screens, repackaged on
Zenodo dataset 4 "4_HannaClinVarGenes2021", CC BY 4.0 -- public data only).

What this writes into starter/sandboxes/ffff-proto2/private/:
  lfc.csv            EVERY usable row of EVERY usable gene (held-out rows included; BroadBox needs the
                     held-out cases to be in the replay table, and refuses requests for them for free).
  <GENE>_cases.json  one held-out case file per target protein.
  case_meta.json     per-case truth and labels, read by sandbox.py.
  reference.json     the reference answer, keyed by stage name.
  HIDDEN.md          the hidden rule in words.
"""
import json, sys
import os

import numpy as np
import pandas as pd

SRC = sys.argv[1] if len(sys.argv) > 1 else "C:/Temp/ffff/curated/guide_lfc.csv"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "starter", "sandboxes", "ffff-proto2", "private") + os.sep
SCREENS = ["HAP1", "MELJUSO", "OVCAR8"]
EDITOR = "be3"

# Targets (chosen in u20-proto2.md): the genes with at least 80 measured changes, at least 20 fatal ones
# and the strongest stop-gain-vs-control separation. Hold-out size per protein.
TARGETS = {"HNRNPU": 32, "KPNB1": 30, "SF3B1": 34}
SEED = 20

# ---------------------------------------------------------------- 1. read and filter, exactly as u16_build.py
d = pd.read_csv(SRC)
d = d[(d.editor == EDITOR) & d.cell_line.isin(SCREENS)]
ctrl = d[d.category == "No Mutation"]
ed = d[d.first_edit_pos.notna()].copy()
ed["position"] = ed.first_edit_pos.astype(int)
ed["alt_aa"] = ed.first_edit_alt
ed["ref_aa"] = ed.first_edit_ref

# gene-level stop-gain vs no-mutation-control AUC, mean over the three screens (as u16_build.py)
auc = {}
for g, gg in ed.groupby("gene"):
    a = []
    for s in SCREENS:
        ns = gg[(gg.cell_line == s) & (gg.alt_aa == "*")].LFC.values
        c = ctrl[ctrl.cell_line == s].LFC.values
        if len(ns) >= 3:
            r = pd.Series(np.concatenate([ns, c])).rank().values[:len(ns)]
            a.append(1 - (r.sum() - len(ns) * (len(ns) + 1) / 2) / (len(ns) * len(c)))
    auc[g] = float(np.mean(a)) if a else None
usable = sorted(g for g, a in auc.items() if a is not None)

rows = (ed.groupby(["gene", "position", "ref_aa", "alt_aa"])
        .agg(lfc=("LFC", "mean"), n_guides=("guide_id", "nunique"), n_obs=("LFC", "size")).reset_index())
rows["lfc"] = rows.lfc.round(4)
rows = rows[rows.gene.isin(usable)].reset_index(drop=True)

# ---------------------------------------------------------------- 2. the fatal cut (D-017)
# The 5th percentile of the non-targeting control guides on the same screens: a 5% empirical
# false-positive rate, not a hand-picked number.
CUT = round(float(np.percentile(ctrl.LFC.values, 5)), 4)
rows["fatal"] = (rows.lfc < CUT).astype(int)
print(f"controls n={len(ctrl)} mean={ctrl.LFC.mean():+.4f} sd={ctrl.LFC.std():.4f}  CUT (5th pct) = {CUT}")
print(f"{len(rows)} changes in {rows.gene.nunique()} usable genes; fatal {rows.fatal.mean() * 100:.1f}% "
      f"(stop-gain {rows[rows.alt_aa == '*'].fatal.mean() * 100:.1f}%, missense "
      f"{rows[rows.alt_aa != '*'].fatal.mean() * 100:.1f}%)")

# ---------------------------------------------------------------- 3. the replay table: nothing is dropped
os.makedirs(OUT, exist_ok=True)
rows[["gene", "position", "alt_aa", "lfc", "n_guides"]].to_csv(OUT + "lfc.csv", index=False)
print(f"wrote lfc.csv: {len(rows)} rows, every usable gene, held-out rows included")


# ------------------------------------------------- 4. hold out a stratified sample WITHIN each target protein
def sample_holdout(gg, n, seed):
    """Proportional stratified sample: keep the protein's own stop-gain:missense ratio and spread the
    picks along the sequence (one draw per equal-sized block of ordered positions)."""
    rng = np.random.RandomState(seed)
    # kind="stable" is load-bearing, not tidiness. pandas defaults to quicksort, which is not
    # stable, so residues carrying more than one amino-acid change are ordered arbitrarily and
    # differently across pandas builds. Those ties decide which alt_aa the stratified draw takes,
    # so without this the hold-out set is not reproducible and RUNNING.md's promise is false.
    # Measured on pandas 3.1.2 / numpy 2.5.5: quicksort draws HNRNPU_G56E and HNRNPU_G185K where
    # stable draws HNRNPU_G56R and HNRNPU_G185E. HNRNPU has 5 such tied positions of 87, KPNB1 2
    # of 80 and SF3B1 none, which is why only HNRNPU moved.
    gg = gg.sort_values("position", kind="stable").reset_index(drop=True)
    stop, mis = gg[gg.alt_aa == "*"], gg[gg.alt_aa != "*"]
    frac = n / len(gg)
    n_stop = min(len(stop) - 2, max(2, int(round(len(stop) * frac))))
    n_mis = n - n_stop

    def spread(df, k):
        if k <= 0 or not len(df):
            return df.iloc[[]]
        if k >= len(df):
            return df
        blocks = np.array_split(np.arange(len(df)), k)
        return df.iloc[sorted({int(rng.choice(b)) for b in blocks if len(b)})]

    return pd.concat([spread(stop, n_stop), spread(mis, n_mis)]).drop_duplicates(subset=["position", "alt_aa"])


meta, ref_labels, ref_lfc = {}, {}, {}
for gene, n_hold in TARGETS.items():
    gg = rows[rows.gene == gene]
    # stable here too. This sort runs after the draw, so it cannot change which changes are held
    # out, only the order they are written in. That still matters: `broadbox pack` reports a
    # sha256 of the public and private archives, so an unstable tie-break would give the same
    # sandbox two different checksums on two machines.
    hold = sample_holdout(gg, n_hold, SEED).sort_values("position", kind="stable")
    cases = []
    for _, r in hold.iterrows():
        cid = f"{gene}_{r.ref_aa}{int(r.position)}{r.alt_aa}"
        cases.append({"id": cid, "input": {"gene": gene, "position": int(r.position), "alt_aa": r.alt_aa}})
        meta[cid] = {"gene": gene, "position": int(r.position), "ref_aa": r.ref_aa, "alt_aa": r.alt_aa,
                     "lfc": float(r.lfc), "n_guides": int(r.n_guides), "fatal": int(r.fatal)}
        ref_labels.setdefault(gene, {})[cid] = float(r.fatal)
        ref_lfc.setdefault(gene, {})[cid] = float(r.lfc)
    with open(f"{OUT}{gene}_cases.json", "w") as f:
        json.dump(cases, f, indent=1)
    left = gg[[(p, a) not in set(zip(hold.position, hold.alt_aa))
               for p, a in zip(gg.position, gg.alt_aa)]]
    print(f"{gene}: auc={auc[gene]:.3f} measured={len(gg)} held_out={len(hold)} "
          f"(stop-gain {int((hold.alt_aa == '*').sum())}, fatal {int(hold.fatal.sum())}) "
          f"still measurable={len(left)} positions {int(hold.position.min())}-{int(hold.position.max())}")

with open(OUT + "case_meta.json", "w") as f:
    json.dump({"cut": CUT, "cases": meta}, f, indent=1)
with open(OUT + "reference.json", "w") as f:
    json.dump({"labels": {f"fatal_{g}": ref_labels[g] for g in TARGETS},
               "values": {f"lfc_{g}": ref_lfc[g] for g in TARGETS}}, f, indent=1)
with open(OUT + "HIDDEN.md", "w") as f:
    f.write(
        "The hidden rule, in words.\n\n"
        "For every amino-acid change in the table the value is the mean log2 fold change (LFC) of the\n"
        "base-editing guides that make that change, averaged over the HAP1, MELJUSO and OVCAR8 screens\n"
        f"with the {EDITOR.upper()} editor (Hanna et al. 2021, Zenodo dataset 4, CC BY 4.0).\n\n"
        f"A change counts as FATAL when its LFC is below {CUT}, the 5th percentile of the non-targeting\n"
        "control guides on the same three screens (n=%d, mean %+.4f, sd %.4f). That cut is calibrated to\n"
        % (len(ctrl), ctrl.LFC.mean(), ctrl.LFC.std()) +
        "the measured spread of the controls, so it carries a 5%% empirical false-positive rate.\n\n"
        "Target proteins and their held-out changes: " +
        ", ".join(f"{g} ({TARGETS[g]})" for g in TARGETS) + ".\n"
        "Every other change of those same proteins stays in the replay table and can be measured, which is\n"
        "the point of the design (D-013): an experiment on a neighbouring change can inform the answer.\n\n"
        "The data are public. They are kept in private/ only because the held-out values are what is scored.\n")
print("wrote cases, case_meta.json, reference.json, HIDDEN.md")
