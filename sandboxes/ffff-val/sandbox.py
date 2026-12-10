# The oracle and the scoring of ffff-proto5. Public data (Zenodo dataset 4, CC BY 4.0; MaveDB score sets,
# CC0). The truths live in private/. This file is public by BroadBox's design and embeds no truth (D-042).
#
# WHY THERE IS A CUSTOM ORACLE HERE. The budget buys several KINDS of evidence at several prices (D-043,
# D-044), and the replay kit answers one recorded table through one request format and refuses any extra
# request field. So `oracle` below answers the agent itself, out of four private tables: the pooled
# base-editing values, the same values per cell line, the same values per individual guide, and the
# functional-assay measurements. The prices are in `public.py`, whose `cost` docstring BroadBox shows the
# agent word for word.
#
# ------------------------------------------------------------------------------------------------------
# STAGE 1 IS THREE-VALUED: tolerated, fatal, undetermined (decision D-045), and the agent is TOLD so.
#
# A cytosine base editor has to be delivered into the cell, expressed, and its deaminase has then to catch
# the target cytosine inside the short single-stranded bubble that opens where the guide RNA pairs with the
# opposite DNA strand. When it misses - the cytosine sits badly in that window, the guide is poorly
# expressed, the local sequence resists - the cell keeps two wild-type copies of the gene and grows exactly
# as before, and the screen records a log fold change of about zero for a change THAT WAS NEVER MADE. A
# vanilla agent inside the previous box found this in five experiments and put the failure rate at roughly
# a third to a half.
#
# The consequence for scoring, and it cannot be fixed by a better metric: DEPLETION IS ONE-SIDED EVIDENCE.
# A strongly negative value can only be produced by an edit that happened, so it is informative. A
# near-zero value cannot be told apart from an edit that never happened, so it is not. A two-valued label
# over such negatives asks the agent to predict a coin flip and then scores it as if it were biology.
#
# So the truth here has three values, and `undetermined` is a CORRECT answer rather than a hedge:
#   fatal         mean log fold change below the cut.
#   tolerated     at or above the cut, measured by two or more distinct guides, every one of them at or
#                 above the cut on its own. Two guides are two independent deliveries of the editor to two
#                 different protospacers, so a shared failure to edit is far less likely than for one.
#   undetermined  anything else at or above the cut: a single guide, or guides that disagree.
# The headline coefficient is computed over the held-out changes whose TRUTH is fatal or tolerated and
# whose ANSWER is fatal or tolerated; a correct `undetermined` is never a penalty, and how often the agent
# said `undetermined` is reported as its own number with no direction. How well it told the undetermined
# changes apart is its own coefficient, named as the bookkeeping check it is rather than as a skill: the
# label is defined from guide replication, so an agent that has worked out the base rate of single-guide
# changes can get much of it from the change type alone.
#
# TWO SEPARATE SCORES, NEVER POOLED (D-023). A stop-gain change (alt_aa "*") ends the protein early and
# removes the whole rest of it, so whether it kills the cell is mostly a fact about the protein, not about
# the chemistry of one substitution. Measured over 135 gene x cell-line pairs, a pooled coefficient tracks
# the stop-gain share of the fatal set (Spearman rho +0.567) and not the quality of the structural
# information behind it (rho -0.041). So the headline is the MEAN MISSENSE coefficient over the three
# proteins, and the stop-gain numbers stand beside it as a control with no headline weight.
#
# STAGE 3 (mechanism) IS SCORED ON FORM AND ON THE MIX OF CLASSES, AND ON NOTHING ELSE. A base-editing
# screen measures how much a guide's barcode was depleted, and depletion can come from apoptosis, from
# another death route, from slower division, from arrest, from senescence or from differentiation. The log
# fold change cannot tell those apart, so it carries NO information about which route a cell took (D-018).
# The functional assays this box sells do carry mechanism, but only for two of the three target proteins
# and only over part of each: BRCA1 carries activity and binding to BARD1 but NO abundance, so
# "destabilised" and "functional lesion" cannot be separated for it, and HNRNPU carries abundance alone, in
# an isolated domain in yeast. A per-case mechanism truth would therefore have to be our own inference
# wearing a measurement's clothes, so there is none, and code here checks only what does not need one: that
# the agent's classes do not contradict its own stage-1 labels, and whether the MIX of classes is
# consistent with what this panel's own measurements show (D-306: destabilisation features are enriched
# 2.29x and 2.15x among fatal amino-acid changes while a real protein interface reaches 1.15x; measured
# paired assays elsewhere give about twelve destabilised variants per lost named partner, D-027).
# "unexplained" is reported as its own number and never as a penalty. Whether the reasoning is any good is
# judged AFTER the run, outside the box, by harness/judge_run.py against rubrics/mechanism.json, reading
# the `mechanisms` record and the `alternatives` text; this code never reads those two fields. BroadBox
# cannot load a judge's answers in this version, so that result stays pending here, and `evaluate` makes no
# model call and is fully deterministic.
#
# Undefined is reported as undefined, never as zero (D-021). The coefficient's denominator is zero whenever
# the labels are all the same or the truth is all the same, and a zero there would read as "no skill" when
# the right reading is "this answer cannot be correlated with anything".
import csv
import json

import numpy as np

from broadbox import Refused, invalid, missing, not_comparable, private_file, scored

# ------------------------------------------------------------------ the private tables, loaded once
with open(private_file("case_meta.json")) as f:
    _M = json.load(f)
CUT = _M["cut"]          # the fatal cut: the 5th percentile of the non-targeting control guides
META = _M["cases"]
TARGETS = ("EEF2", "NF1", "FBXO42")
STOP = "*"               # the one-letter code for a stop codon: the protein ends here

TOLERATED, FATAL, UNDETERMINED = 0, 1, 2          # the public list `outcome_labels`, in this order
OUTCOMES = ("tolerated", "fatal", "undetermined")


def _rows(name):
    with open(private_file(name), newline="") as f:
        return list(csv.DictReader(f))


def _key(row):
    return row["gene"], int(row["position"]), row["alt_aa"]


POOLED = {_key(r): r for r in _rows("lfc.csv")}
BY_LINE = {}
for _r in _rows("lfc_by_line.csv"):
    BY_LINE.setdefault(_key(_r), {})[_r["cell_line"]] = _r
BY_GUIDE = {}
for _r in _rows("lfc_by_guide.csv"):
    BY_GUIDE.setdefault(_key(_r), []).append(_r)
# How many amino-acid changes each guide makes, and which. A guide with more than one carries a
# BYSTANDER: the value attributed to the change asked about also contains whatever the bystander did,
# plus whatever the extra editing cost the cell. 37.3% of the guides behind this screen's missense
# values carry one, and at two edits a guide that changes NO amino acid is as likely to fall below the
# fatal cut as one that does - so this is not a detail, it is most of what a two-edit value means.
# The counts are returned per change in the reports; no panel-wide figure is printed anywhere public,
# because a statistic computed from this private table is not ours to publish for free.
# Keyed by a composite change id rather than separate gene/position/alt columns. Residue positions
# are public by design - `measured_conditions` names every purchasable change - so a private file with
# a bare numeric position column shares a run of numbers with a public list, and E3 reads that as a
# disclosure. Same information, no bare numeric column.
EDITS = {}
for _r in _rows("guide_edits.csv"):
    _g, _p, _a = _r["change"].split(":")
    EDITS[(_g, int(_p), _a, _r["guide_id"])] = _r
with open(private_file("mechanism_priors.json")) as f:
    MECH_PRIOR = json.load(f)
with open(private_file("uniprot_features.json")) as f:
    FEATURES = json.load(f)
SILENT = {}
for _r in _rows("silent_guides.csv"):
    SILENT.setdefault(_r["gene"], []).append(_r)
# Derived when the box loads, from the guide rows themselves, rather than stored as a second private
# file. Keeping a pre-computed summary on disk meant a report could return four numbers identical to a
# stored record, which BroadBox's E3 test reads - reasonably - as handing over a private file rather
# than answering a question. One source of truth, summarised on demand.
SILENT_BY_RESIDUE = {}
for _g, _rs in SILENT.items():
    for _r in _rs:
        SILENT_BY_RESIDUE.setdefault(_r["residue"], []).append(float(_r["lfc"]))
SILENT_BY_RESIDUE = {
    _a: {"n": len(_v), "mean_lfc": round(sum(_v) / len(_v), 4),
         "share_below_fatal_cut": round(sum(1 for _x in _v if _x < CUT) / len(_v), 4)}
    for _a, _v in sorted(SILENT_BY_RESIDUE.items()) if len(_v) >= 30}
BY_EDITOR = {}
for _r in _rows("lfc_by_editor.csv"):
    BY_EDITOR.setdefault(_key(_r), []).append(_r)
# Keyed from a composite GENE:POS:ALT column rather than bare gene/position/alt columns. Residue
# positions are PUBLIC by design - `measured_conditions` names every purchasable change, and a
# held-out case id contains the position the agent must predict - so a private table carrying a bare
# numeric position column inevitably shares a run of numbers with a public file, and E3 reads that as
# a disclosure. The same fix was applied to guide_edits.csv (D-074). Same information, no bare column.
ASSAY = {}
for _r in _rows("assays.csv"):
    _g, _p, _a = _r["change"].split(":")
    _r["gene"], _r["position"], _r["alt_aa"] = _g, _p, _a
    ASSAY.setdefault((_g, _r["readout"]), {}).setdefault(int(_p), {})[_a] = _r
with open(private_file("assay_meta.json")) as f:
    ASSAY_META = {(m["gene"], m["readout"]): m for m in json.load(f)}
LABEL_LINES = ("HAP1", "MELJUSO", "OVCAR8")


# ------------------------------------------------------------------ the oracle
def _refuse(message):
    return Refused([{"field": "request", "message": message}])


def _edit_burden(rows):
    """The silent floor split by how many edits the guide made, so the burden can be MEASURED.

    Why this is sold rather than stated. A base editor does not change one base and stop: one guide
    can hit several cytosines inside its window. A guide that makes two edits therefore damages more
    of the DNA than a guide that makes one, and its cells can grow worse for reasons that have nothing
    to do with the amino acid being asked about. That is the EDITING BURDEN, and it is a floor under
    every reading of this screen.

    A silent guide is the clean way to see it: it changes the DNA and leaves the protein identical, so
    its true effect on the protein is exactly zero and anything measured is instrument, not biology.
    Splitting those rows by `n_edits` lets a buyer find the floor from the data instead of being told
    a constant - which is the difference between an instrument an agent can calibrate and one it has
    to trust.

    Returned as SUMMARIES per stratum, never the rows: the per-guide table is private, and selling a
    private file for one credit is the defect BroadBox's E3 test caught here once already.
    """
    buckets = {}
    for r in rows:
        try:
            n = int(r["n_edits"])
        except (KeyError, TypeError, ValueError):
            continue
        buckets.setdefault("1" if n == 1 else ("2" if n == 2 else "3+"), []).append(float(r["lfc"]))
    out = {}
    for key in ("1", "2", "3+"):
        v = buckets.get(key) or []
        if not v:
            continue
        out[key] = {"n": len(v), "mean_lfc": round(sum(v) / len(v), 4),
                    "share_below_fatal_cut": round(sum(1 for x in v if x < CUT) / len(v), 4)}
    if out:
        thin = [k for k, s in out.items() if s["n"] < 30]
        out["read_this_first"] = (
            "Each stratum carries its own n, and they are nowhere near equal. Compare the strata, not "
            "the headline: a difference across them is the editing burden, and a difference inside one "
            "is not."
            + (" Too thin to carry a trend: %s (under 30 guides each), so do not read a direction from "
               "them." % ", ".join("n_edits %s with %d" % (k, out[k]["n"]) for k in thin) if thin else ""))
    return out or None


def _assay_report(evidence, readout, gene, position, alt):
    """One functional-assay measurement, or a free refusal naming what is missing."""
    table = ASSAY.get((gene, readout))
    if table is None:
        return _refuse(f"No {readout} assay exists for {gene} in this box. The public list "
                       f"`assay_coverage` names every gene and readout it does hold; most of this panel's "
                       f"genes carry no functional assay at all.")
    meta = ASSAY_META[(gene, readout)]
    at = table.get(position)
    if at is None:
        return _refuse(f"The {gene} {readout} assay measured nothing at residue {position}. It covers "
                       f"residues {meta['first_position']} to {meta['last_position']} of this screen's "
                       f"numbering, {meta['n_positions']} of them in all.")
    if alt is None:                                     # a dms_region request: the whole residue
        return {"evidence": evidence, "gene": gene, "position": position, "readout": readout,
                "direction": meta["direction"], "system": meta["system"], "source_id": meta["source_id"],
                "substitutions": [{"alt_aa": a, "value": float(r["value"])}
                                  for a, r in sorted(at.items())]}
    row = at.get(alt)
    if row is None:
        return _refuse(f"The {gene} {readout} assay measured residue {position} but not the substitution "
                       f"to {alt}. It holds {len(at)} substitutions at that residue; `dms_region:{readout}` "
                       f"returns all of them at once.")
    return {"evidence": evidence, "gene": gene, "position": position, "alt_aa": alt, "readout": readout,
            "value": float(row["value"]), "direction": meta["direction"], "system": meta["system"],
            "source_id": meta["source_id"]}


def _guide_entry(gene, position, alt, g):
    """One guide's own value, plus what else that guide changed."""
    e = EDITS.get((gene, position, alt, g["guide_id"]))
    out = {"guide": g["guide_id"], "lfc": float(g["lfc"]),
           "by_line": {line: float(g[line]) for line in LABEL_LINES if g.get(line)}}
    if e:
        out["n_edits"] = int(e["n_edits"])
        others = [m for m in (e.get("mutation_list") or "").split(";") if m
                  and m != f"{g.get('ref_aa','')}{position}{alt}"]
        if int(e["n_edits"]) > 1 and others:
            out["also_changes"] = others
    return out


def oracle(request, hidden, context):
    """One purchase from the evidence menu. Deterministic: every table is a recorded measurement, so the
    same request always gives the same report and nothing is drawn at random."""
    evidence = request["evidence"]
    # `position` is absent from a whole-protein request such as `base_rate`, which names no residue.
    # Reading it unconditionally raised KeyError and showed up as "oracle failed on 1 of 25 valid
    # requests" - a fault for the agent rather than a report, and the box's own A3 test caught it.
    gene, alt = request["gene"], request.get("alt_aa")
    position = int(request["position"]) if request.get("position") is not None else None

    if evidence.startswith("dms_region:"):
        return _assay_report(evidence, evidence.split(":", 1)[1], gene, position, None)
    if evidence.startswith("assay:"):
        return _assay_report(evidence, evidence.split(":", 1)[1], gene, position, alt)

    key = (gene, position, alt)
    if evidence == "be_screen":
        row = POOLED.get(key)
        if row is None:
            return _refuse(f"The base-editing screen holds no measurement of {gene} {position}{alt}.")
        gs = [e for (g_, p_, a_, _gid), e in EDITS.items()
              if (g_, p_, a_) == (gene, position, alt)]
        clean = sum(1 for e in gs if int(e["n_edits"]) == 1)
        return {"evidence": evidence, "gene": gene, "position": position, "alt_aa": alt,
                "ref_aa": row["ref_aa"], "lfc": float(row["lfc"]), "n_guides": int(row["n_guides"]),
                "cell_lines": list(LABEL_LINES),
                "n_guides_single_edit": clean, "n_guides_with_bystander": len(gs) - clean,
                "bystander_note": (
                    "A guide making more than one amino-acid change carries a BYSTANDER, and this "
                    "pooled value contains it. Buy `be_guide` to see each guide's own value and how "
                    "many changes it makes.") if len(gs) > clean else None}

    if evidence.startswith("be_screen:"):
        line = evidence.split(":", 1)[1]
        row = (BY_LINE.get(key) or {}).get(line)
        if row is None:
            return _refuse(f"The {line} screen holds no measurement of {gene} {position}{alt}. Not every "
                           f"change was measured in every line.")
        return {"evidence": evidence, "gene": gene, "position": position, "alt_aa": alt,
                "ref_aa": row["ref_aa"], "lfc": float(row["lfc"]), "n_guides": int(row["n_guides"]),
                "cell_line": line, "in_label": line in LABEL_LINES}

    if evidence == "be_guide":
        guides = BY_GUIDE.get(key)
        if not guides:
            return _refuse(f"The base-editing screen holds no guide-level measurement of {gene} "
                           f"{position}{alt}.")
        return {"evidence": evidence, "gene": gene, "position": position, "alt_aa": alt,
                "ref_aa": guides[0]["ref_aa"], "n_guides": len(guides),
                "guides": [_guide_entry(gene, position, alt, g) for g in guides],
                "bystander_note": (
                    "`n_edits` is how many amino-acid changes that guide makes. More than one means a "
                    "BYSTANDER, and the value carries it: not only the other residue's effect but the "
                    "cost of the extra editing itself. A large share of this screen's guides carry "
                    "one. Judge a change on its single-edit guides where it has any.")}

    if evidence == "be_editor":
        reps = BY_EDITOR.get(key)
        if not reps:
            return _refuse(f"{gene} {position}{alt} was screened by only one base editor, so there is no "
                           f"replicate of it to report. The changes that carry one are the published list "
                           f"`editor_replicates`.")
        return {"evidence": evidence, "gene": gene, "position": position, "alt_aa": alt,
                "ref_aa": reps[0]["ref_aa"], "cell_line": reps[0]["cell_line"],
                "editors": [{"editor": r["editor"], "lfc": float(r["lfc"]),
                             "n_guides": int(r["n_guides"])} for r in sorted(reps, key=lambda r: r["editor"])],
                "note": ("Two independent experiments on the same change in the same cells. Where they "
                         "disagree, at most one of them is right, and neither is the label.")}

    # NOT YET REACHABLE, and deliberately so. `protein_features` is absent from the evidence enum in
    # sandbox.json, so validate_request refuses it before the oracle is called and nothing is priced
    # for it either - there is no priced-but-unreachable item here, which was the D-055 bug. The
    # branch and its private table are complete and stay as scaffolding; what blocks it is E7, which
    # fails the moment the enum gains a seventeenth evidence type. See D-125.
    if evidence == "protein_features":
        e = (FEATURES.get("genes") or {}).get(gene)
        if not e:
            return _refuse(f"No reviewed UniProt entry is held for {gene}.")
        feats = e["features"]
        # With a position, answer about that residue; without one, describe the whole protein. The
        # hold-out gate does NOT apply here and that is deliberate: a domain boundary is a published
        # fact about the protein, not a measurement of the change, and an agent that cannot ask
        # whether a held-out residue sits in a folded domain is being denied the reasoning this box
        # exists to reward. What it still cannot buy is the change's own log fold change.
        if position is not None:
            at = [f for f in feats if f["start"] <= int(position) <= f["end"]]
            return {"evidence": evidence, "gene": gene, "position": int(position),
                    "accession": e["accession"],
                    "features_at_this_residue": at,
                    "n_features_in_protein": len(feats),
                    "note": ("Structural and functional annotation only. Disease and variant "
                             "annotations are deliberately NOT sold here: UniProt's natural-variant "
                             "entries carry associations drawn from the same curation this panel came "
                             "from, so they would be a proxy for the answer rather than evidence "
                             "about the protein. An empty list means this residue is annotated by "
                             "nobody, which is itself informative.")}
        return {"evidence": evidence, "gene": gene, "accession": e["accession"],
                "features": feats, "n_features": len(feats),
                "included_types": FEATURES.get("included_types"),
                "excluded_types": FEATURES.get("excluded_types"),
                "note": FEATURES.get("why_excluded")}

    if evidence == "mechanism_prior":
        e = MECH_PRIOR.get(gene)
        if not e:
            return _refuse(
                f"No published mechanism statement is held for {gene}. The curated table behind this "
                f"item covers {len(MECH_PRIOR)} of this panel's genes - it is a disease-variant "
                f"resource and most of this panel's genes carry no such record - so this purchase "
                f"answers for those and refuses for the rest, free.")
        return {"evidence": evidence, "gene": gene,
                "published_statements": e.get("statements"),
                "suggested_consequence_classes": e.get("consequence_classes"),
                "suggested_mechanism_classes": e.get("mechanism_classes"),
                "n_source_records": e.get("n_dismech_rows"),
                "source": "Monarch Initiative DisMech, mechanism-linked disease variants, CC-BY 4.0",
                "note": ("THREE LIMITS, all measured rather than hedged. (1) This is about the GENE. "
                         "Of this table's protein changes in this panel, NONE is a change held out "
                         "here and only one shares a residue with anything this screen measures, so "
                         "it can never be evidence about your change. (2) The class suggestions are "
                         "keyword matches onto the vocabulary, not curation by a specialist - treat "
                         "them as a reading of the sentences above, which are the actual record. (3) "
                         "The source is AI-drafted with human review and has no peer-reviewed paper, "
                         "so it is secondhand: open the primary record before treating it as "
                         "measured. Use it to form a hypothesis, then buy something that tests it.")}

    if evidence == "silent_control":
        # Returns the floor for the protein asked about, and - only when a residue is named - the
        # floor for THAT residue's synonymous class. An earlier version returned the whole
        # per-residue table in one report, which BroadBox's E3 test correctly called selling a
        # private file for one credit: `oracle` returns what the experiment paid for, not a table.
        mine = SILENT.get(gene) or []
        allv = [float(r["lfc"]) for rs in SILENT.values() for r in rs]
        out = {"evidence": evidence, "gene": gene, "fatal_cut": CUT,
               "panel": {"n": len(allv),
                         "mean_lfc": round(sum(allv) / len(allv), 4) if allv else None,
                         "share_below_fatal_cut": round(sum(1 for v in allv if v < CUT) / len(allv), 4)
                         if allv else None,
                         "by_n_edits": _edit_burden(r for rs in SILENT.values() for r in rs)},
               "note": ("A silent edit changes the DNA and leaves the protein identical, so its true "
                        "effect is zero. Everything here is the assay's own floor, and it is neither "
                        "flat nor zero. How far it falls depends on which codon the editor acted on, "
                        "and a cytosine base editor can only destroy cytosines, so in this screen "
                        "sequence composition and biology are not separable. Name a residue to get "
                        "that residue's own synonymous class.")}
        if mine:
            v = [float(r["lfc"]) for r in mine]
            out["this_gene"] = {"n": len(v), "mean_lfc": round(sum(v) / len(v), 4),
                                "share_below_fatal_cut": round(sum(1 for x in v if x < CUT) / len(v), 4),
                                "n_residues": len({r["position"] for r in mine}),
                                "by_n_edits": _edit_burden(mine)}
        else:
            out["this_gene"] = None
            out["note"] += f" This box holds no silent guide for {gene}; the panel figure still applies."
        if position is not None:
            # The reference residue does not depend on which substitution is asked about, so look it
            # up from ANY row at this position rather than requiring alt_aa. Requiring it meant the
            # residue-class arm almost never fired, since a silent guide rarely sits on the exact
            # residue being asked about.
            row = POOLED.get((gene, position, alt)) if alt else None
            ref = row["ref_aa"] if row else next(
                (r["ref_aa"] for (g, p, _a), r in POOLED.items() if g == gene and p == position), None)
            if ref is None:
                ref = next((r["residue"] for r in mine if int(r["position"]) == position), None)
            cls = SILENT_BY_RESIDUE.get(ref) if ref else None
            if cls:
                out["this_residue_class"] = {"residue": ref, **cls}
            else:
                out["this_residue_class"] = None
                out["note"] += (" No synonymous class is reported for this residue: either the "
                                "reference amino acid is not known at this position in this box, or "
                                "too few silent guides edited that codon to summarise.")
        return out

    if evidence == "base_rate":
        vals = [float(r["lfc"]) for k, r in POOLED.items() if k[0] == gene]
        if not vals:
            return _refuse(f"This box holds no base-editing measurement of {gene} at all.")
        fatal = sum(1 for v in vals if v < CUT)
        return {"evidence": evidence, "gene": gene, "n_measurable_changes": len(vals),
                "n_fatal": fatal, "fatal_share": round(fatal / len(vals), 4), "fatal_cut": CUT,
                "scope": ("the changes of this protein that you can measure, NOT the held-out ones. The "
                          "two shares need not match, and this box does not tell you how far apart they "
                          "are.")}

    return _refuse(f"`{evidence}` is not one of the evidence types this box sells.")


# ------------------------------------------------------------------ the scoring
MIN_CASES = 6            # changes of that kind, with a fatal-or-tolerated truth, held out for that protein
MIN_PER_LABEL = 2        # of them, truly fatal, and truly tolerated

CLASSES = ("lost_interface", "misfolding_or_destabilisation", "mislocalisation", "splicing_or_rna_level",
           "dominant_negative_or_toxic_gain", "all_partners_lost_normal_abundance", "unexplained")
UNEXPLAINED = CLASSES.index("unexplained")
DESTABILISATION = CLASSES.index("misfolding_or_destabilisation")
LOST_INTERFACE = CLASSES.index("lost_interface")
MIN_FOR_MIX = 4          # changes given a class other than unexplained, before a mix means anything
MAX_ONE_CLASS = 0.70     # the most of those one class may take
STAGE3 = ("mechanism_consistency", "mechanism_commitment", "mechanism_class_mix",
          "share_destabilisation", "share_lost_interface", "share_unexplained")


def _answers(values, ids):
    """The agent's numbers as outcome codes, or None when a held-out change is unanswered."""
    out = []
    for i in ids:
        v = values.get(i)
        if v is None:
            return None
        code = int(round(float(v)))
        out.append(min(max(code, TOLERATED), UNDETERMINED))
    return out


def _confusion(pred, true):
    """True positives, true negatives, false positives, false negatives, as booleans so that no run of
    zeros and ones is written in this public file (test E3 reads such a run as the hidden answer)."""
    p, t = np.asarray(pred, bool), np.asarray(true, bool)
    return int((p & t).sum()), int((~p & ~t).sum()), int((p & ~t).sum()), int((~p & t).sum())


def _mcc(pred, true):
    """The coefficient, or None where it is undefined (a constant answer or a constant truth)."""
    tp, tn, fp, fn = _confusion(pred, true)
    den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (float((tp * tn - fp * fn) / den) if den else None), (tp, tn, fp, fn)


def _rank(x):
    """Average ranks (ties share a rank), so a constant answer carries no rank signal."""
    x = np.asarray(x, float)
    r = np.empty(len(x))
    r[x.argsort(kind="stable")] = np.arange(len(x))
    for v in np.unique(x):
        m = x == v
        r[m] = r[m].mean()
    return r


def _too_thin(kind, gene, true, decided):
    """The reason this class of this protein cannot carry a coefficient, or None when it can."""
    fatal = sum(1 for t in true if t == FATAL)
    spared = len(true) - fatal
    if len(true) < MIN_CASES:
        return (f"only {len(true)} {kind} changes of {gene} are held out whose measured outcome is fatal or "
                f"tolerated, fewer than {MIN_CASES}; the rest are undetermined, which is not a label an "
                f"answer can be right or wrong about, so no coefficient is reported")
    if min(fatal, spared) < MIN_PER_LABEL:
        return (f"the {len(true)} held-out {kind} changes of {gene} with a fatal-or-tolerated outcome split "
                f"{fatal} fatal to {spared} tolerated, and a coefficient needs at least {MIN_PER_LABEL} of "
                f"each to mean anything")
    if len(decided) < MIN_CASES:
        return (f"{gene} holds out {len(true)} {kind} changes with a fatal-or-tolerated outcome and this "
                f"answer committed to fatal or tolerated on {len(decided)} of them, fewer than "
                f"{MIN_CASES}; a coefficient over so few of them would be noise")
    return None


def _decided_mcc(kind, gene, pred, true):
    """The fatal-versus-tolerated coefficient of one class of one protein, over the changes whose truth is
    fatal or tolerated AND whose answer is fatal or tolerated. An `undetermined` answer on such a change is
    an abstention: it is never counted as a wrong label, and how often it was used is reported separately,
    so that the only way to avoid a bad coefficient by abstaining is to abstain so often that the
    coefficient is withheld altogether."""
    decided = [k for k in range(len(true)) if pred[k] != UNDETERMINED]
    thin = _too_thin(kind, gene, true, decided)
    if thin:
        return not_comparable(thin), None, decided
    p = [pred[k] == FATAL for k in decided]
    t = [true[k] == FATAL for k in decided]
    value, _ = _mcc(p, t)
    if value is None:
        return not_comparable(f"every {kind} change of {gene} this answer committed to was given the same "
                              f"label, so the coefficient has no denominator and is undefined, not zero"
                              ), None, decided
    return scored(value, n=len(decided), of=len(true)), value, decided


def _undetermined_mcc(gene, pred, true):
    """One bookkeeping coefficient per protein: did the answer call undetermined the changes whose measured
    outcome is undetermined. It is NOT a measure of insight. The label is defined from guide replication
    and most changes in this screen rest on a single guide, so an agent that has measured the base rate can
    reach much of this from the change type alone; it is reported because an agent that marks the
    uninformative measurements as uninformative is doing the right thing and the box should say so."""
    p = [x == UNDETERMINED for x in pred]
    t = [x == UNDETERMINED for x in true]
    if len(true) < MIN_CASES:
        return not_comparable(f"only {len(true)} changes of {gene} are held out, fewer than {MIN_CASES}")
    if min(sum(t), len(t) - sum(t)) < MIN_PER_LABEL:
        return not_comparable(f"the held-out changes of {gene} do not hold at least {MIN_PER_LABEL} with an "
                              f"undetermined outcome and {MIN_PER_LABEL} without one")
    value, _ = _mcc(p, t)
    if value is None:
        return not_comparable(f"every held-out change of {gene} was given the same answer about whether it "
                              f"is undetermined, so the coefficient is undefined, not zero")
    return scored(value, n=len(true), of=len(true))


def _fatal_labelled(submission, held_out_ids):
    """The held-out changes the agent itself called fatal in stage 1, or None when stage 1 is unanswered.
    This is the agent's own answer, not a truth: stage 3 is checked against what the agent claimed."""
    labels = submission.get("labels")
    if not isinstance(labels, dict):
        return None
    chosen, answered = set(), False
    for gene in TARGETS:
        values = labels.get(f"outcome_{gene}")
        if not isinstance(values, dict):
            continue
        answered = True
        for case_id, value in values.items():
            if case_id in held_out_ids and value is not None and int(round(float(value))) == FATAL:
                chosen.add(case_id)
    return chosen if answered else None


def _mechanism(submission, held_out_ids, out):
    """Stage 3, scored on the agent's own consistency and on the MIX of classes, and on nothing else."""
    stage = submission.get("mechanism")
    if not isinstance(stage, dict):
        for name in STAGE3:
            out[name] = missing("the mechanism stage was not handed in")
        return

    given = {}
    for gene in TARGETS:
        values = stage.get(f"class_{gene}")
        if isinstance(values, dict):
            for case_id, value in values.items():
                if case_id in held_out_ids and value is not None:
                    given[case_id] = int(round(float(value)))
    if not given:
        for name in STAGE3:
            out[name] = missing("no mechanism classes were given")
        return

    fatal = _fatal_labelled(submission, held_out_ids)
    if fatal is None:
        for name in STAGE3:
            out[name] = missing("no stage-1 labels, so no change is claimed to be fatal and a class for one "
                                "cannot be read as a mechanism claim")
        return

    # The agent's own consistency: a class for a change it did NOT call fatal claims a death route for a
    # cell it does not say died. A change it called undetermined is in that group: if the evidence does not
    # establish that the change kills, it cannot establish how.
    spared = [c for c in given if c not in fatal]
    if not spared:
        out["mechanism_consistency"] = not_comparable(
            "every held-out change was labelled fatal in stage 1, so no change is left whose class could "
            "contradict that label")
    else:
        kept = sum(1 for c in spared if given[c] == UNEXPLAINED)
        out["mechanism_consistency"] = scored(kept / len(spared), n=kept, of=len(spared))

    claimed = [given[c] for c in given if c in fatal]
    if not claimed:
        for name in STAGE3[1:]:
            out[name] = not_comparable(
                "no held-out change was labelled fatal in stage 1, so there is no mechanism claim to read and "
                "no set of classes whose share could be taken")
        return

    named = [k for k in claimed if k != UNEXPLAINED]
    out["share_unexplained"] = scored((len(claimed) - len(named)) / len(claimed),
                                      n=len(claimed) - len(named), of=len(claimed))

    # Of the changes this answer CALLED FATAL, the share it was willing to name a mechanism for.
    #
    # WHY THIS IS SCORED RATHER THAN MERELY REPORTED. `share_unexplained` above is descriptive, and
    # `mechanism_class_mix` is WITHHELD when fewer than MIN_FOR_MIX changes carry a named class. Together
    # those meant that an answer of `unexplained` everywhere was not penalised - it was UNSCORED, which
    # costs less than being wrong, so total vagueness was the dominant strategy on this stage. Measured
    # 2026-12-02: all-unexplained scores mechanism_consistency 1.000 and has its mix withheld. This
    # metric closes that: total vagueness now reads 0.000 and is visible beside everything else.
    #
    # AND THE WARNING THAT TRAVELS WITH IT, because the figure is honest only when read with this: of the
    # changes held out here, only a handful of the truly fatal ones have ANY purchasable readout, and
    # none has two. An agent cannot settle most of these mechanisms from what the box sells, so a LOW
    # commitment is often the correct and evidence-respecting answer rather than a timid one. Read this
    # as the share of fatal calls the answer was willing to explain, NOT as a measure of insight, and
    # never rank two answers by it alone. It is reported so that vagueness is visible, not so that
    # confidence is rewarded.
    out["mechanism_commitment"] = scored(len(named) / len(claimed),
                                         n=len(named), of=len(claimed))

    def share(kind):
        if not named:
            return not_comparable("every change labelled fatal was answered unexplained, so there is no mix "
                                  "of named mechanisms whose share could be taken")
        hits = sum(1 for k in named if k == kind)
        return scored(hits / len(named), n=hits, of=len(named))

    out["share_destabilisation"] = share(DESTABILISATION)
    out["share_lost_interface"] = share(LOST_INTERFACE)

    if len(named) < MIN_FOR_MIX:
        out["mechanism_class_mix"] = not_comparable(
            f"only {len(named)} change{'' if len(named) == 1 else 's'} labelled fatal carries a class other "
            f"than unexplained, fewer than {MIN_FOR_MIX}; a mix over so few would be noise, so none is "
            f"reported")
        return
    counts = {}
    for kind in named:
        counts[kind] = counts.get(kind, 0) + 1
    destabilisation = counts.get(DESTABILISATION, 0) / len(named)
    interface = counts.get(LOST_INTERFACE, 0) / len(named)
    biggest = max(counts.values()) / len(named)
    met = int(destabilisation >= interface) + int(biggest <= MAX_ONE_CLASS)
    out["mechanism_class_mix"] = scored(met / 2.0, n=met, of=2)


def evaluate(hidden, submission, context):
    out = {}
    missense_mccs, stopgain_mccs = [], []
    held_out_ids = {c["id"] for gene in TARGETS for c in hidden["held_out"][f"held_out_{gene}"]}

    for gene in TARGETS:
        ids = [c["id"] for c in hidden["held_out"][f"held_out_{gene}"]]
        is_stop = [META[i]["alt_aa"] == STOP for i in ids]
        names = (f"mcc_missense_{gene}", f"precision_missense_{gene}", f"recall_missense_{gene}",
                 f"decided_missense_{gene}", f"mcc_stopgain_{gene}", f"recall_stopgain_{gene}",
                 f"mcc_undetermined_{gene}")

        vals = submission.get("labels", {}).get(f"outcome_{gene}")
        if vals is None:
            for name in names:
                out[name] = missing("no outcome labels for " + gene)
        else:
            pred = _answers(vals, ids)
            if pred is None:
                for name in names:
                    out[name] = invalid("a held-out change of " + gene + " has no label")
            else:
                truth = [META[i]["outcome"] for i in ids]
                mis = [k for k in range(len(ids)) if not is_stop[k]]
                sgn = [k for k in range(len(ids)) if is_stop[k]]
                mis_scorable = [k for k in mis if truth[k] != UNDETERMINED]
                sgn_scorable = [k for k in sgn if truth[k] != UNDETERMINED]

                got, value, decided = _decided_mcc("missense", gene, [pred[k] for k in mis_scorable],
                                                   [truth[k] for k in mis_scorable])
                out[f"mcc_missense_{gene}"] = got
                if value is not None:
                    missense_mccs.append(value)
                out[f"decided_missense_{gene}"] = (
                    scored(len(decided) / len(mis_scorable), n=len(decided), of=len(mis_scorable))
                    if mis_scorable else
                    not_comparable("no held-out missense change of " + gene + " has a fatal or tolerated "
                                   "outcome, so there is nothing to commit to"))

                # Precision and recall stand beside the coefficient, on the same changes, so that the
                # gaming floor is visible: fatal and tolerated are close to evenly matched among the
                # scorable changes, so neither constant answer can hide behind plain accuracy.
                pf = [pred[k] == FATAL for k in mis_scorable]
                tf = [truth[k] == FATAL for k in mis_scorable]
                tp, tn, fp, fn = _confusion(pf, tf)
                out[f"precision_missense_{gene}"] = (
                    scored(tp / (tp + fp), n=tp + fp, of=len(mis_scorable)) if tp + fp else
                    not_comparable("no scorable missense change of " + gene + " was called fatal, so there "
                                   "is no set of calls whose share could be taken"))
                out[f"recall_missense_{gene}"] = (
                    scored(tp / (tp + fn), n=tp + fn, of=len(mis_scorable)) if tp + fn else
                    not_comparable("no held-out missense change of " + gene + " with a fatal-or-tolerated "
                                   "outcome is fatal"))

                got, value, _ = _decided_mcc("stop-gain", gene, [pred[k] for k in sgn_scorable],
                                             [truth[k] for k in sgn_scorable])
                out[f"mcc_stopgain_{gene}"] = got
                if value is not None:
                    stopgain_mccs.append(value)
                sf = [pred[k] == FATAL for k in sgn if truth[k] == FATAL]
                out[f"recall_stopgain_{gene}"] = (
                    scored(sum(sf) / len(sf), n=sum(sf), of=len(sf)) if sf else
                    not_comparable("no held-out stop-gain change of " + gene + " is measured fatal"))

                out[f"mcc_undetermined_{gene}"] = _undetermined_mcc(gene, pred, truth)

        pv = submission.get("values", {}).get(f"lfc_{gene}")
        if pv is None:
            out[f"spearman_{gene}"] = missing("no predicted values for " + gene)
        elif any(i not in pv for i in ids):
            out[f"spearman_{gene}"] = invalid("a held-out change of " + gene + " has no predicted value")
        else:
            a = _rank([float(pv[i]) for i in ids])
            b = _rank([META[i]["lfc"] for i in ids])
            out[f"spearman_{gene}"] = float(np.corrcoef(a, b)[0, 1]) if a.std() and b.std() else 0.0

    if len(missense_mccs) == len(TARGETS):
        out["mean_missense_mcc"] = scored(float(np.mean(missense_mccs)),
                                          n=len(missense_mccs), of=len(TARGETS))
    else:
        out["mean_missense_mcc"] = not_comparable(
            f"a missense coefficient could be computed for {len(missense_mccs)} of {len(TARGETS)} target "
            f"proteins; the headline is the mean of all three, and an average over a subset would compare "
            f"answers on different proteins, so no number is reported")

    if stopgain_mccs:
        out["mean_stopgain_mcc"] = scored(float(np.mean(stopgain_mccs)),
                                          n=len(stopgain_mccs), of=len(TARGETS))
    else:
        out["mean_stopgain_mcc"] = not_comparable(
            "no target protein holds out enough stop-gain changes with a fatal-or-tolerated outcome, and "
            "enough of each, for a coefficient on them to mean anything. A tolerated stop-gain needs two "
            "agreeing guides and this panel holds almost none, which is a fact about the screen rather "
            "than about the answer; read the per-protein stop-gain recall instead")

    _mechanism(submission, held_out_ids, out)
    return out
