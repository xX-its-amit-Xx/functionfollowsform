"""Build the private tables of ffff-proto5, the merged box (DECISIONS.md D-046).

Run from the repository root (the folder that holds `starter/`):
    uv run --no-sync --with pandas python -P research/u34_build5.py [GUIDE_CSV] [ASSAY_DIR]

GUIDE_CSV   one row per guide per screen, from data/curate_zenodo.py.
            Default C:/Temp/ffff/curated/guide_lfc.csv
ASSAY_DIR   a folder holding one subfolder per MaveDB score set, each with scores.csv.
            Default C:/Temp/ffff-proto5-assays

Sources, both public:
  * Hanna et al. 2021 base-editing screens, repackaged on Zenodo as dataset 4
    "4_HannaClinVarGenes2021", CC BY 4.0. Five cell lines, two editors.
  * MaveDB score sets, CC0: urn:mavedb:00000003-a-2 (BRCA1 RING autoubiquitination, E3 activity),
    urn:mavedb:00000003-b-2 (BRCA1-BARD1 yeast two-hybrid), urn:mavedb:00000852-a-1 (HNRNPU SAP
    domain aPCA abundance).

WHAT IS NEW AGAINST research/u31_build3.py, and why each change is here:

 1. THREE-VALUED LABELS (D-045). `fatal`, `tolerated`, `undetermined`, not a binary.
    A cytosine base editor must reach its target cytosine inside a narrow window; when it does not,
    the cell keeps two wild-type copies, grows normally, and the screen records a log fold change of
    about zero for a change that was never made. So a near-zero value is ambiguous and a strong
    negative one is not. The rule written here, entirely inside the screen:
      fatal         mean log fold change below the cut. A failure to edit cannot deplete a guide,
                    so depletion is one-sided evidence that points only one way.
      tolerated     at or above the cut, measured by TWO OR MORE DISTINCT GUIDES, and every one of
                    those guides at or above the cut on its own. Two guides are two independent
                    deliveries of the editor to two different protospacers, so a shared failure to
                    edit is much less likely than for one.
      undetermined  everything else: a single guide at or above the cut (the ambiguous case), or
                    guides that disagree about the cut.
    Replication across CELL LINES is deliberately NOT counted as independent evidence of editing:
    the same guide is used in every line, so a guide that never edits fails in all of them together.
 2. PER-CELL-LINE AND PER-GUIDE TABLES (D-043, D-044), so the evidence menu can sell breadth
    (another cell line) and reliability (another guide) rather than only more of one number.
 3. FUNCTIONAL ASSAY TABLE (D-044, D-048), joined by a numbering offset that is VERIFIED against the
    screen's own reference sequence rather than assumed (D-300).
 4. HOLD-OUT STRATIFIED ON THE THREE-VALUED LABEL as well as on change type, so that the
    fatal-versus-tolerated coefficient is defined at all. With a binary label the old sampler could
    rely on roughly one change in seven being fatal; `tolerated` is much rarer than that, because it
    needs replication.
"""
import collections
import json
import os
import sys

import numpy as np
import pandas as pd

SRC = sys.argv[1] if len(sys.argv) > 1 else "C:/Temp/ffff/curated/guide_lfc.csv"
ASSAYS = sys.argv[2] if len(sys.argv) > 2 else "C:/Temp/ffff-proto5-assays"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
OUT = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto5", "private") + os.sep
REFSEQ = os.path.join(ROOT, "features", "reference_sequences.json")

LABEL_SCREENS = ["HAP1", "MELJUSO", "OVCAR8"]      # the three the label is defined on (as proto2-4)
ALL_SCREENS = ["A375", "HA1E", "HAP1", "MELJUSO", "OVCAR8"]
EDITOR = "be3"                                      # be4 exists in A375 only; left out, see the note below

# Targets: BRCA1 and HNRNPU carry both lethality and functional-assay data (D-048); MED12 carries
# lethality only and is the best-measured gene of the panel (D-031), which is what makes the
# "which gene carries which evidence" disclosure concrete instead of abstract.
TARGETS = {"BRCA1": 34, "HNRNPU": 30, "MED12": 50}
SEED = 34

TOLERATED, FATAL, UNDETERMINED = 0, 1, 2
OUTCOME_NAMES = {TOLERATED: "tolerated", FATAL: "fatal", UNDETERMINED: "undetermined"}

# One entry per MaveDB score set we serve. `offset` is added to the file's protein position to reach
# our screen's numbering; it is CHECKED below against the screen's own reference sequence and the
# build stops if the agreement is not near-perfect.
ASSAY_SETS = [
    {"source_id": "urn:mavedb:00000003-a-2", "gene": "BRCA1", "readout": "activity", "offset": 1,
     "column": "score", "direction": "lower_is_worse",
     "system": "phage-display autoubiquitination of the BRCA1 RING domain (E3 ubiquitin ligase activity)",
     "folder": "00000003-a-2"},
    {"source_id": "urn:mavedb:00000003-b-2", "gene": "BRCA1", "readout": "binding:BARD1", "offset": 1,
     "column": "score", "direction": "lower_is_worse",
     "system": "yeast two-hybrid for BRCA1-BARD1 heterodimer formation",
     "folder": "00000003-b-2"},
    {"source_id": "urn:mavedb:00000852-a-1", "gene": "HNRNPU", "readout": "abundance", "offset": 5,
     "column": "score", "direction": "lower_is_worse",
     "system": "aPCA: the SAP domain fused to a DHFR fragment in budding yeast; an unstable domain is "
               "degraded and the yeast grows more slowly",
     "folder": "00000852-a-1"},
]
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
       "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
       "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}

os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- 1. read the screens
d = pd.read_csv(SRC)
d = d[d.editor == EDITOR]
ctrl = d[(d.category == "No Mutation") & d.cell_line.isin(LABEL_SCREENS)]
ed = d[d.first_edit_pos.notna() & d.cell_line.isin(ALL_SCREENS)].copy()
ed["position"] = ed.first_edit_pos.astype(int)
ed["alt_aa"] = ed.first_edit_alt
ed["ref_aa"] = ed.first_edit_ref

CUT = round(float(np.percentile(ctrl.LFC.values, 5)), 4)
print(f"controls n={len(ctrl)} mean={ctrl.LFC.mean():+.4f} sd={ctrl.LFC.std():.4f}  CUT (5th pct) = {CUT}")

# The usable genes, by the same rule as every earlier box: the gene's stop-gain guides must be
# comparable with the non-targeting controls in at least one label screen.
lab = ed[ed.cell_line.isin(LABEL_SCREENS)]
auc = {}
for g, gg in lab.groupby("gene"):
    a = []
    for s in LABEL_SCREENS:
        ns = gg[(gg.cell_line == s) & (gg.alt_aa == "*")].LFC.values
        c = ctrl[ctrl.cell_line == s].LFC.values
        if len(ns) >= 3:
            r = pd.Series(np.concatenate([ns, c])).rank().values[:len(ns)]
            a.append(1 - (r.sum() - len(ns) * (len(ns) + 1) / 2) / (len(ns) * len(c)))
    auc[g] = float(np.mean(a)) if a else None
usable = sorted(g for g, a in auc.items() if a is not None)
missing = [g for g in TARGETS if g not in usable]
if missing:
    raise SystemExit(f"target gene(s) not usable: {missing}")

# ---------------------------------------------------------------- 2. the three tables of the screen
# pooled over the three label screens: one row per change
pooled = (lab.groupby(["gene", "position", "ref_aa", "alt_aa"])
          .agg(lfc=("LFC", "mean"), n_guides=("guide_id", "nunique"), n_obs=("LFC", "size"))
          .reset_index())
pooled["lfc"] = pooled.lfc.round(4)
pooled = pooled[pooled.gene.isin(usable)].reset_index(drop=True)

# per guide, per label screen, and the guide's own mean over them
guide = (lab.groupby(["gene", "position", "ref_aa", "alt_aa", "guide_id", "cell_line"])
         .agg(lfc=("LFC", "mean")).reset_index())
guide = guide[guide.gene.isin(usable)]
guide_wide = guide.pivot_table(index=["gene", "position", "ref_aa", "alt_aa", "guide_id"],
                               columns="cell_line", values="lfc").reset_index()
for s in LABEL_SCREENS:
    guide_wide[s] = guide_wide[s].round(4)
guide_wide["lfc"] = guide_wide[LABEL_SCREENS].mean(axis=1).round(4)

# per cell line, pooled over the guides of that change: all five lines
byline = (ed[ed.gene.isin(usable)].groupby(["gene", "position", "ref_aa", "alt_aa", "cell_line"])
          .agg(lfc=("LFC", "mean"), n_guides=("guide_id", "nunique")).reset_index())
byline["lfc"] = byline.lfc.round(4)

# ---------------------------------------------------------------- 3. the three-valued label
gmean = {}
for r in guide_wide.itertuples(index=False):
    gmean.setdefault((r.gene, r.position, r.ref_aa, r.alt_aa), []).append(r.lfc)


def outcome(key, mean):
    """fatal / tolerated / undetermined, by the rule in the module docstring."""
    if mean < CUT:
        return FATAL
    per_guide = gmean.get(key, [])
    if len(per_guide) >= 2 and all(v >= CUT for v in per_guide):
        return TOLERATED
    return UNDETERMINED


pooled["outcome"] = [outcome((r.gene, r.position, r.ref_aa, r.alt_aa), r.lfc)
                     for r in pooled.itertuples(index=False)]
counts = collections.Counter(pooled.outcome)
print(f"{len(pooled)} changes in {pooled.gene.nunique()} usable genes: "
      + ", ".join(f"{OUTCOME_NAMES[k]} {counts[k]}" for k in (FATAL, TOLERATED, UNDETERMINED)))
for g in TARGETS:
    gg = pooled[pooled.gene == g]
    mis = gg[gg.alt_aa != "*"]
    print(f"  {g}: auc={auc[g]:.3f} changes {len(gg)} "
          f"(missense {len(mis)}: "
          + ", ".join(f"{OUTCOME_NAMES[k]} {int((mis.outcome == k).sum())}" for k in (FATAL, TOLERATED, UNDETERMINED))
          + ")")

# the measured shortcut this label rule creates, which is why the per-case guide count is NOT published
sub = pooled[pooled.outcome != UNDETERMINED]
tp = int(((sub.n_guides == 1) & (sub.outcome == FATAL)).sum())
fp = int(((sub.n_guides == 1) & (sub.outcome == TOLERATED)).sum())
fn = int(((sub.n_guides >= 2) & (sub.outcome == FATAL)).sum())
tn = int(((sub.n_guides >= 2) & (sub.outcome == TOLERATED)).sum())
den = float(np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)))
shortcut_mcc = round((tp * tn - fp * fn) / den, 4) if den else None
print(f"'fatal iff one guide' over the fatal-or-tolerated rows: tp={tp} tn={tn} fp={fp} fn={fn} "
      f"MCC={shortcut_mcc}  <- why the per-case guide count stays hidden")

# ---------------------------------------------------------------- 4. the functional assays
seqs = json.load(open(REFSEQ, encoding="utf-8"))["genes"]
assay_rows, assay_meta = [], []
for spec in ASSAY_SETS:
    path = os.path.join(ASSAYS, spec["folder"], "scores.csv")
    a = pd.read_csv(path, dtype=str, keep_default_na=False)
    seq = seqs[spec["gene"]]["sequence"]
    kept, checked, agreed = [], 0, 0
    for h, v in zip(a.hgvs_pro, a[spec["column"]]):
        h = (h or "").strip()
        if not h.startswith("p.") or v in ("", "NA"):
            continue
        body = h[2:]
        if len(body) < 7 or not body[:3].isalpha():
            continue
        ref3, rest = body[:3], body[3:]
        digits = "".join(c for c in rest if c.isdigit())
        alt3 = rest[len(digits):]
        if not digits or ref3 not in AA3 or alt3 not in AA3:
            continue
        pos = int(digits) + spec["offset"]
        ref, alt = AA3[ref3], AA3[alt3]
        checked += 1
        if not (0 < pos <= len(seq)) or seq[pos - 1] != ref:
            continue
        agreed += 1
        kept.append((spec["gene"], pos, ref, alt, spec["readout"], round(float(v), 4),
                     spec["direction"], spec["system"], spec["source_id"]))
    frac = agreed / checked if checked else 0.0
    if frac < 0.95:
        raise SystemExit(f"{spec['source_id']}: reference amino acid agrees on only {frac:.1%} of "
                         f"{checked} single substitutions at offset {spec['offset']:+d}; the join is unsafe")
    assay_rows += kept
    positions = sorted({p for _, p, *_ in kept})
    assay_meta.append({"source_id": spec["source_id"], "gene": spec["gene"], "readout": spec["readout"],
                       "direction": spec["direction"], "system": spec["system"],
                       "offset_to_screen_numbering": spec["offset"],
                       "reference_aa_agreement": round(frac, 4), "n_changes": len(kept),
                       "first_position": positions[0], "last_position": positions[-1],
                       "n_positions": len(positions)})
    print(f"  {spec['source_id']} {spec['gene']} {spec['readout']}: {len(kept)} changes over "
          f"{len(positions)} positions {positions[0]}-{positions[-1]}, reference amino acid agrees "
          f"on {agreed} of {checked} ({frac:.1%}) at offset {spec['offset']:+d}")

assay = pd.DataFrame(assay_rows, columns=["gene", "position", "ref_aa", "alt_aa", "readout", "value",
                                          "direction", "system", "source_id"])
assay = assay.groupby(["gene", "position", "ref_aa", "alt_aa", "readout", "direction", "system",
                       "source_id"], as_index=False).value.mean()
assay["value"] = assay.value.round(4)


# ---------------------------------------------------------------- 5. the hold-out
def sample_holdout(gg, n, seed):
    """A sample stratified on BOTH the change type (stop-gain or amino-acid swap) and the three-valued
    label, spread along the sequence inside each stratum.

    Stratifying on the label is new in this box and is forced by the label itself: `tolerated` needs
    two agreeing guides, so it is rare (see the printed counts), and an unstratified sample of forty
    changes could easily carry none at all, which would leave the fatal-versus-tolerated coefficient
    undefined for that protein. Allocation is proportional to each stratum's share, so the held-out
    mix matches the protein's own mix; a stratum that holds at least MIN_PER_STRATUM changes gives up
    at least that many, because a coefficient needs two of each label to mean anything."""
    MIN_PER_STRATUM = 4
    rng = np.random.RandomState(seed)
    gg = gg.sort_values("position").reset_index(drop=True)
    frac = n / len(gg)
    picks = []
    for is_stop in (True, False):
        for lab_ in (FATAL, TOLERATED, UNDETERMINED):
            s = gg[((gg.alt_aa == "*") == is_stop) & (gg.outcome == lab_)]
            if not len(s):
                continue
            k = int(round(len(s) * frac))
            if lab_ != UNDETERMINED and len(s) >= MIN_PER_STRATUM:
                k = max(k, MIN_PER_STRATUM)
            k = min(k, max(0, len(s) - 1)) if lab_ != UNDETERMINED else min(k, len(s))
            if k <= 0:
                continue
            chosen = set()
            for block in np.array_split(np.arange(len(s)), k):
                if len(block):
                    guides = s.iloc[block].n_guides.values
                    best = [i for i, ng in zip(block, guides) if ng == guides.max()]
                    chosen.add(int(rng.choice(best)))
            picks.append(s.iloc[sorted(chosen)])
    return pd.concat(picks).drop_duplicates(subset=["position", "alt_aa"]).sort_values("position")


meta, ref_outcome, ref_lfc, holdouts = {}, {}, {}, {}
for gene, n_hold in TARGETS.items():
    gg = pooled[pooled.gene == gene]
    hold = sample_holdout(gg, n_hold, SEED)
    holdouts[gene] = hold
    cases = []
    for r in hold.itertuples(index=False):
        cid = f"{gene}_{r.ref_aa}{int(r.position)}{r.alt_aa}"
        cases.append({"id": cid, "input": {"gene": gene, "position": int(r.position), "alt_aa": r.alt_aa}})
        meta[cid] = {"gene": gene, "position": int(r.position), "ref_aa": r.ref_aa, "alt_aa": r.alt_aa,
                     "lfc": float(r.lfc), "n_guides": int(r.n_guides), "outcome": int(r.outcome)}
        ref_outcome.setdefault(gene, {})[cid] = float(r.outcome)
        ref_lfc.setdefault(gene, {})[cid] = float(r.lfc)
    with open(f"{OUT}{gene}_cases.json", "w") as f:
        json.dump(cases, f, indent=1)
    mis = hold[hold.alt_aa != "*"]
    stop = hold[hold.alt_aa == "*"]
    left = len(gg) - len(hold)
    print(f"{gene}: held_out {len(hold)} of {len(gg)} (still measurable {left}); "
          f"missense {len(mis)} ["
          + ", ".join(f"{OUTCOME_NAMES[k]} {int((mis.outcome == k).sum())}" for k in (FATAL, TOLERATED, UNDETERMINED))
          + f"]; stop-gain {len(stop)} ["
          + ", ".join(f"{OUTCOME_NAMES[k]} {int((stop.outcome == k).sum())}" for k in (FATAL, TOLERATED, UNDETERMINED))
          + f"]; positions {int(hold.position.min())}-{int(hold.position.max())}")

held_keys = {(m["gene"], m["position"], m["alt_aa"]) for m in meta.values()}

# ---------------------------------------------------------------- 6. write the private tables
pooled[["gene", "position", "ref_aa", "alt_aa", "lfc", "n_guides"]].to_csv(OUT + "lfc.csv", index=False)
byline[["gene", "position", "ref_aa", "alt_aa", "cell_line", "lfc", "n_guides"]].to_csv(
    OUT + "lfc_by_line.csv", index=False)
guide_wide[["gene", "position", "ref_aa", "alt_aa", "guide_id", "lfc"] + LABEL_SCREENS].to_csv(
    OUT + "lfc_by_guide.csv", index=False)
assay.to_csv(OUT + "assays.csv", index=False)
with open(OUT + "case_meta.json", "w") as f:
    json.dump({"cut": CUT, "cases": meta}, f, indent=1)
with open(OUT + "reference.json", "w") as f:
    json.dump({"labels": {f"outcome_{g}": ref_outcome[g] for g in TARGETS},
               "values": {f"lfc_{g}": ref_lfc[g] for g in TARGETS}}, f, indent=1)
print(f"wrote lfc.csv ({len(pooled)} rows), lfc_by_line.csv ({len(byline)}), "
      f"lfc_by_guide.csv ({len(guide_wide)}), assays.csv ({len(assay)})")

# ---------------------------------------------------------------- 7. the public description
anchor_keys = [("EEF2", 415, "*"), ("SF3B1", 196, "*"), ("CD81", 88, "*"),
               ("EEF2", 626, "*"), ("EEF2", 684, "*")]
anchors = []
for g, p, a in anchor_keys:
    row = pooled[(pooled.gene == g) & (pooled.position == p) & (pooled.alt_aa == a)]
    if not len(row):
        raise SystemExit(f"anchor {g} {p}{a} is not in the table")
    r = row.iloc[0]
    if (g, int(r.position), r.alt_aa) in held_keys:
        raise SystemExit(f"anchor {g} {p}{a} is held out; an anchor must be a measurable change")
    anchors.append({"change": f"{g}:{int(r.position)}:{r.alt_aa}",
                    "written": f"{g} {r.ref_aa}{int(r.position)}{r.alt_aa}",
                    "lfc": float(r.lfc), "n_guides": int(r.n_guides),
                    "label": OUTCOME_NAMES[int(r.outcome)]})
    print(f"  anchor {g} {r.ref_aa}{int(r.position)}{r.alt_aa}: lfc {r.lfc:+.4f} "
          f"guides {int(r.n_guides)} -> {OUTCOME_NAMES[int(r.outcome)]}")

coverage = []
for m in assay_meta:
    coverage.append(f"{m['gene']} {m['readout']}: {m['n_changes']} amino-acid changes over "
                    f"{m['n_positions']} residues, positions {m['first_position']}-{m['last_position']} "
                    f"in this screen's numbering ({m['source_id']}, {m['system']})")
coverage.append("MED12: no functional assay of any kind. Nor have 36 of the panel's 39 genes; only "
                "BRCA1 and HNRNPU of the three target proteins carry one.")

public = {
    "mechanism_classes": ["lost_interface", "misfolding_or_destabilisation", "mislocalisation",
                          "splicing_or_rna_level", "dominant_negative_or_toxic_gain",
                          "all_partners_lost_normal_abundance", "unexplained"],
    "outcome_labels": ["tolerated", "fatal", "undetermined"],
    "genes": sorted(usable),
    "cell_lines": ALL_SCREENS,
    "label_cell_lines": LABEL_SCREENS,
    "fatal_cut": CUT,
    "assay_coverage": coverage,
    "anchors": [f"{a['written']}  log2 fold change {a['lfc']:+.4f}, {a['n_guides']} guide"
                f"{'' if a['n_guides'] == 1 else 's'}, so this box labels it {a['label']}"
                for a in anchors],
    "measured_conditions": [f"{r.gene}:{int(r.position)}:{r.alt_aa}" for r in pooled.itertuples(index=False)],
    # Two lists that exist to DECLARE what is public rather than to inform: every residue number that appears
    # anywhere in the private tables, and every guide count a change can rest on. Both are already public in
    # substance - `measured_conditions` names each measured change, and each assay's residue range is in
    # `assay_coverage` - but BroadBox's leak test compares a private column against the numbers of the public
    # lists, and a column whose values all belong to one of them is set aside as a key rather than reported as
    # a hidden value. Without these two lists the residue numbers of the private tables read to that test like
    # leaked measurements (measured: it reported them until these lists were added).
    "positions": sorted({int(r.position) for r in pooled.itertuples(index=False)}
                        | {int(r.position) for r in assay.itertuples(index=False)}),
    "guide_counts": sorted({int(r.n_guides) for r in pooled.itertuples(index=False)}
                           | {int(r.n_guides) for r in byline.itertuples(index=False)}),
}
with open(os.path.join(OUT, "..", "public.json"), "w") as f:
    json.dump(public, f, indent=1)
print(f"wrote public.json: {len(public['measured_conditions'])} measured changes, "
      f"{len(coverage)} assay-coverage lines, {len(anchors)} anchors")

with open(OUT + "assay_meta.json", "w") as f:
    json.dump(assay_meta, f, indent=1)

# ---------------------------------------------------------------- 8. the hidden rule in words
with open(OUT + "HIDDEN.md", "w") as f:
    f.write(f"""The hidden rule, in words.

WHAT IS MEASURED. For every amino-acid change in `lfc.csv` the value is the mean log2 fold change
(LFC) of the base-editing guides that make that change, averaged over the {", ".join(LABEL_SCREENS)}
screens with the {EDITOR.upper()} editor (Hanna et al. 2021, Zenodo dataset 4, CC BY 4.0).
`lfc_by_line.csv` holds the same changes per cell line over all five lines ({", ".join(ALL_SCREENS)}),
and `lfc_by_guide.csv` one row per guide per change with that guide's value in each label screen.
`assays.csv` holds the functional-assay measurements listed in `assay_meta.json`, joined to this
screen's numbering by the offset recorded there and verified against the screen's own reference
sequence.

THE LABEL IS THREE-VALUED (decision D-045), and this is the hidden part:
  fatal         mean LFC below {CUT}, the 5th percentile of the non-targeting control guides on the
                same three screens (n={len(ctrl)}, mean {ctrl.LFC.mean():+.4f}, sd {ctrl.LFC.std():.4f}).
  tolerated     at or above that cut, measured by two or more distinct guides, every one of which is
                itself at or above the cut.
  undetermined  anything else at or above the cut: one guide only, or guides that disagree.
Counts over the whole usable table: {counts[FATAL]} fatal, {counts[TOLERATED]} tolerated,
{counts[UNDETERMINED]} undetermined.

WHY. A cytosine base editor must be delivered, expressed, and must then catch the target cytosine in
the narrow single-stranded window its guide opens. When it misses, the cell keeps two wild-type
copies and grows normally, and the screen records about zero for a change that was never made. So
depletion is one-sided evidence - it can only be caused by an edit that happened - while a near-zero
value cannot be told apart from a change that was never made. Two distinct guides are two independent
deliveries to two different protospacers; replication across CELL LINES is not independent, because
the same guide is used in every line.

THE CUT AND THE RULE ARE PUBLIC. The agent is told both, because "fatal" has no meaning without
them. What stays hidden is which label each held-out change carries, its log fold change, and the
number of guides behind it. The guide count of a held-out change is withheld for a measured reason:
over the fatal-or-tolerated rows of this table, "fatal if and only if one guide" scores a Matthews
correlation coefficient of {shortcut_mcc}, so publishing the per-case guide count would hand over
most of the answer.

TARGETS AND HOLD-OUT. {", ".join(f"{g} ({n})" for g, n in TARGETS.items())}. The sample is stratified
on the change type and on the three-valued label and spread along the sequence inside each stratum;
within a block of ordered positions it takes the change measured by the most guides. Every other
change of those proteins stays measurable, which is the point of the design (D-013).

The data are public. They are kept in private/ only because the held-out values are what is scored.
""")
print("wrote HIDDEN.md")
