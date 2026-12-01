"""Build the ffff-proto3 box: the ffff-proto2 design with its three target proteins changed to
HNRNPU, MED12 and NFE2L2 (decision D-031, as corrected mid-build; see research/u31-proto3.md section 2).

Run from the repository root (the folder that holds `starter/`):
    cd starter && uv run --with pandas python -P ../research/u31_build3.py [CURATED_CSV]

Source: the curated table from data/curate_zenodo.py, passed as the first argument
(default C:/Temp/ffff/curated/guide_lfc.csv). Hanna et al. 2021 base-editing screens, repackaged on
Zenodo dataset 4 "4_HannaClinVarGenes2021", CC BY 4.0 -- public data only.

WHAT DIFFERS FROM u20_build2.py, and nothing else does:
  1. TARGETS: HNRNPU, MED12, NFE2L2 instead of HNRNPU, KPNB1, SF3B1. D-031 crossed five measured axes
     (disease relevance, screen power, structural tractability, measured-mechanism availability, label
     reliability) and first named CUL3, HNRNPU and POLR1C. The reliability axis was then RETRACTED: the two
     sessions that measured it had keyed replicate pairs on (change, editor, cell line), so one change
     measured by two guides contributed six pairs from the SAME two guide RNAs, inflating every count about
     sixfold. On the distinct-amino-acid-change unit, measured again here, CUL3 has 5 replicate pairs with
     1 carrying a fatal call and POLR1C has 7 with 1, so neither can support a binary task at all.
     The three kept, with (distinct multi-guide changes / pairs carrying a fatal call / split-half r
     [95% interval]) and the stop-gain-versus-control AUC that stands for essentiality in these lines:
       HNRNPU  13 / 4 / +0.730 [+0.30, +0.91]   AUC 0.878   - MARGINAL on replicate count, say so
       MED12   52 / 5 / +0.679 [+0.50, +0.80]   AUC 0.757   - best measured of the panel
       NFE2L2  14 / 4 / +0.892 [+0.69, +0.97]   AUC 0.961   - most clearly essential of the panel
     PIK3CA (15 / 5 / +0.772 [+0.43, +0.92], AUC 0.734) was the other candidate and was not taken: its
     stop-gain guides never reach the fatal cut in any of the three lines (mean LFC -0.67, -0.34, -0.36),
     so it is the weakest of the candidates on the requirement that the protein be essential somewhere.
     BRCA1 was not taken either: 140 changes over 1,884 residues is one measured change every 13 residues,
     so a held-out change usually has no measured neighbour inside the window, and its positions follow
     isoform P38398-7 rather than the canonical sequence.
  2. Hold-out sizes follow from what each gene supports, not from a fixed fraction.
     HNRNPU 32 of 93, as in ffff-proto2. NFE2L2 20 of 51, because 51 is all it has.
     MED12 60 of 310, which looks large and is forced: only 8.7% of MED12's missense changes reach the
     fatal cut, so a 32-change hold-out carries 2 fatal missense cases and a 44-change one carries 3,
     and a coefficient on 2 positives is noise. 60 buys 5, which is the most the gene supports, and still
     leaves 250 of its changes measurable. Reliability and label balance are different axes and MED12
     trades one for the other: it is the best-measured gene in the panel and the worst balanced.
  3. PREFER_GUIDES: within each block of ordered positions the sample now takes the change measured by the
     MOST guides instead of a random one. A change measured by two guides has a less noisy label, and
     D-030 measured that two guides on the same change disagree on the binary label 11.5% of the time.
     This is a tie-break inside the existing stratification, not a change of stratification: the sample
     still keeps each protein's stop-gain ratio and still spreads along the sequence, so it costs nothing
     in set size. It is deliberately NOT a filter to multi-guide changes only -- see the printed counts:
     the three proteins hold only 25 multi-guide changes between them, with one fatal missense change
     each, so a multi-guide-only hold-out could not carry a coefficient at all.

What this writes into starter/sandboxes/ffff-proto3/private/:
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
OUT = os.path.join(HERE, "..", "starter", "sandboxes", "ffff-proto3", "private") + os.sep
SCREENS = ["HAP1", "MELJUSO", "OVCAR8"]
EDITOR = "be3"

# Targets: see the module docstring. Sizes are what each gene's own data supports.
TARGETS = {"HNRNPU": 32, "MED12": 60, "NFE2L2": 20}
SEED = 31
PREFER_GUIDES = True     # within a block of ordered positions, take the best-measured change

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
missing = [g for g in TARGETS if g not in set(rows.gene)]
if missing:
    raise SystemExit(f"target gene(s) not in the usable table: {missing}")

# ---------------------------------------------------------------- 2. the fatal cut (D-017)
# The 5th percentile of the non-targeting control guides on the same screens: a 5% empirical
# false-positive rate, not a hand-picked number.
CUT = round(float(np.percentile(ctrl.LFC.values, 5)), 4)
rows["fatal"] = (rows.lfc < CUT).astype(int)
print(f"controls n={len(ctrl)} mean={ctrl.LFC.mean():+.4f} sd={ctrl.LFC.std():.4f}  CUT (5th pct) = {CUT}")
print(f"{len(rows)} changes in {rows.gene.nunique()} usable genes; fatal {rows.fatal.mean() * 100:.1f}% "
      f"(stop-gain {rows[rows.alt_aa == '*'].fatal.mean() * 100:.1f}%, missense "
      f"{rows[rows.alt_aa != '*'].fatal.mean() * 100:.1f}%)")
print(f"guides per change over the whole table: one guide {(rows.n_guides == 1).mean() * 100:.1f}%, "
      f"two or more {(rows.n_guides >= 2).mean() * 100:.1f}%")

# ---------------------------------------------------------------- 3. the replay table: nothing is dropped
os.makedirs(OUT, exist_ok=True)
rows[["gene", "position", "alt_aa", "lfc", "n_guides"]].to_csv(OUT + "lfc.csv", index=False)
print(f"wrote lfc.csv: {len(rows)} rows, every usable gene, held-out rows included")


# ------------------------------------------------- 4. hold out a stratified sample WITHIN each target protein
def sample_holdout(gg, n, seed, prefer_guides=PREFER_GUIDES):
    """Proportional stratified sample: keep the protein's own stop-gain:missense ratio and spread the
    picks along the sequence (one draw per equal-sized block of ordered positions). With prefer_guides,
    each block gives up its BEST-MEASURED change (the most guides) rather than a random one, ties broken
    at random; the number of blocks, and so the size of the sample, is unchanged."""
    rng = np.random.RandomState(seed)
    gg = gg.sort_values("position").reset_index(drop=True)
    stop, mis = gg[gg.alt_aa == "*"], gg[gg.alt_aa != "*"]
    frac = n / len(gg)
    n_stop = min(max(len(stop) - 2, 0), max(2, int(round(len(stop) * frac))))
    n_mis = n - n_stop

    def spread(df, k):
        if k <= 0 or not len(df):
            return df.iloc[[]]
        if k >= len(df):
            return df
        picks = set()
        for block in np.array_split(np.arange(len(df)), k):
            if not len(block):
                continue
            if prefer_guides:
                guides = df.iloc[block].n_guides.values
                best = [i for i, ng in zip(block, guides) if ng == guides.max()]
                picks.add(int(rng.choice(best)))
            else:
                picks.add(int(rng.choice(block)))
        return df.iloc[sorted(picks)]

    return pd.concat([spread(stop, n_stop), spread(mis, n_mis)]).drop_duplicates(subset=["position", "alt_aa"])


meta, ref_labels, ref_lfc = {}, {}, {}
tot = {"held": 0, "multi": 0, "mis": 0, "mis_fatal": 0}
for gene, n_hold in TARGETS.items():
    gg = rows[rows.gene == gene]
    hold = sample_holdout(gg, n_hold, SEED).sort_values("position")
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
    mis, stop = hold[hold.alt_aa != "*"], hold[hold.alt_aa == "*"]
    multi = int((hold.n_guides >= 2).sum())
    pool_multi = int((gg.n_guides >= 2).sum())
    print(f"{gene}: auc={auc[gene]:.3f} measured={len(gg)} held_out={len(hold)} "
          f"(missense {len(mis)}: {int(mis.fatal.sum())} fatal / {len(mis) - int(mis.fatal.sum())} not; "
          f"stop-gain {len(stop)}: {int(stop.fatal.sum())} fatal) "
          f"two-or-more-guide {multi} of {len(hold)} (the protein has {pool_multi}) "
          f"still measurable={len(left)} (of which two-or-more-guide {int((left.n_guides >= 2).sum())}) "
          f"positions {int(hold.position.min())}-{int(hold.position.max())}")
    tot["held"] += len(hold); tot["multi"] += multi
    tot["mis"] += len(mis); tot["mis_fatal"] += int(mis.fatal.sum())
print(f"TOTAL held out {tot['held']}: {tot['mis']} missense ({tot['mis_fatal']} fatal), "
      f"{tot['held'] - tot['mis']} stop-gain. Resting on two or more guides: {tot['multi']} "
      f"({tot['multi'] / tot['held'] * 100:.1f}%); on a single guide: {tot['held'] - tot['multi']} "
      f"({(tot['held'] - tot['multi']) / tot['held'] * 100:.1f}%).")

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
        "They were chosen on measurement quality rather than on biological interest: of the panel's 39\n"
        "usable genes these are the ones that are both essential in these cell lines (stop-gain versus\n"
        "control AUC 0.878 / 0.757 / 0.961) and reliably measured on the distinct-change unit (split-half\n"
        "r 0.730 / 0.679 / 0.892 over 13 / 52 / 14 replicated changes). HNRNPU is MARGINAL on replicate\n"
        "count and MED12 is poorly balanced (8.7% of its missense changes reach the cut); both are stated\n"
        "in the specification rather than hidden.\n"
        "Within each block of ordered positions the sample took the change measured by the most guides.\n\n"
        "Every other change of those same proteins stays in the replay table and can be measured, which is\n"
        "the point of the design (D-013): an experiment on a neighbouring change can inform the answer.\n\n"
        "The data are public. They are kept in private/ only because the held-out values are what is scored.\n")
print("wrote cases, case_meta.json, reference.json, HIDDEN.md")
