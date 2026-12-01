#!/usr/bin/env python
"""THE DELIVERABLE: a measurement-adequacy map, not a gene list.

WHY THIS SHAPE. Both streams spent the day building gates to decide which genes
were good enough to score, and every exclusion either of us proposed was withdrawn
(D-314, ffff-cases's D-212/D-213). The exercise was never "finding the good genes";
it was "discovering which genes we have enough measurements for". So the output is a
map of what the data can currently support, per gene, and no gene is described as
UNABLE to support a task. The honest labels are:

    "shown capable"                 - a fatal signal was observed
    "not yet measured enough to say" - nothing was observed, and nothing would have
                                       been expected to be observed either

A gene list implies a judgement about biology. A map states a fact about the data.

SCOPE MATTERS AS MUCH AS THE UNIT, and it dissolved the only borderline case. Every
figure here is reported for TWO scopes: all changes, and MISSENSE ONLY. The missense
scope is the one that matters, because D-304 established that the all-changes
baseline is largely a stop-gain detector and the missense-only number is the valid
bar, and because task 1 is scored on missense separately. A gene can carry a
replicated change that is a stop-gain and therefore be unassessable for the missense
task while looking assessable overall - PMAIP1 is exactly that case, with one
replicated change which is Q11Ter. ffff-cases raised this, and both counts are
right with their scope attached; neither of us was wrong.

Stating the scope also dissolved the panel's one borderline case: PEX10's P(zero) is
0.0441-0.0509 under the all-changes scope, a knife-edge, but **0.0758 under the
missense scope**, comfortably undetermined. Including stop-gains raises the
panel-wide fatal probability (0.2889 against 0.2492) and so lowers the number of
changes a zero needs, which is what put PEX10 on the edge. In the scope that
matters there is no borderline case at all.

THE UNIT, which took both streams three attempts to get right. The question is
whether a gene shows any lethal signal at all, so:

  - WRONG (mine first): each gene's best-SAMPLED cell line. A gene essential in one
    line is tolerated in another (D-016), so the line with the most measurements is
    not where lethality shows. Worse, ffff-cases found it can INVENT a categorical
    zero that does not exist: CUL3's best-sampled line has 0 fatal pairs while its
    HA1E line has 2. We were excluding genes on zeros the aggregation created.
  - WRONG (theirs first): all lines pooled as independent trials. That treats 10
    distinct changes measured in 6 cell lines as 60 trials, inflating n sixfold -
    the same error as D-309, in a new place.
  - CORRECT: the independent unit is one DISTINCT REPLICATED CHANGE, counted once,
    scored as fatal if it is fatal in AT LEAST ONE cell line.

WHY A ZERO NEEDS POWER. With n replicated changes in a gene and a panel-wide
probability p that such a change is fatal somewhere, the chance of observing zero is
(1-p)^n. So a gene showing no lethal signal is only informative if n was large
enough that a signal would probably have appeared. Otherwise "no signal" and "no
measurement" are indistinguishable, and only the first would justify exclusion.

Usage:  python features/measurement_adequacy.py
Reads:  C:\\Temp\\ffff\\curated\\guide_lfc.csv, features/reliability_ci.json,
        features/reference_sequences.json
Writes: features/measurement_adequacy.csv, features/measurement_adequacy.md,
        features/measurement_adequacy.json
"""
import csv
import json
import math
import os
import random
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from baseline import control_thresholds  # noqa: E402

SCREEN = r"C:\Temp\ffff\curated\guide_lfc.csv"
SEED = 20261201
ALPHA = 0.05


def main():
    rng = random.Random(SEED)
    thr = control_thresholds()
    refseqs = json.load(open(os.path.join(HERE, "reference_sequences.json")))["genes"]
    rel = json.load(open(os.path.join(HERE, "reliability_ci.json")))["per_gene"]

    # group guide measurements by (gene, change, editor, line, screen, library)
    obs = defaultdict(list)
    with open(SCREEN, newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                lfc = float(r["LFC"])
            except (ValueError, KeyError):
                continue
            if r["category"] == "No Mutation":
                continue
            if not (r["first_edit_pos"] and r["first_edit_ref"] and r["first_edit_alt"]):
                continue
            obs[(r["gene"], r["first_edit_pos"], r["first_edit_ref"], r["first_edit_alt"],
                 r["editor"], r["cell_line"], r["screen"], r["library"])].append(
                     (r["guide_id"], lfc))

    # THE UNIT: one distinct replicated change, fatal if fatal in >=1 line.
    change_fatal = {}          # (gene, pos, ref, alt) -> bool
    change_lines = defaultdict(set)
    for k, v in obs.items():
        ids = [g for g, _ in v]
        if len(v) < 2 or len(set(ids)) < len(ids):
            continue           # not replicated by distinct guides
        cut = thr.get((k[4], k[5]), {}).get("threshold_lfc")
        if cut is None:
            continue
        # USE EVERY GUIDE, do not sample two. Sampling two guides when three or four
        # exist discards data, and that discard is itself an arbitrary choice whose
        # effect is not negligible here: across 13 random seeds PEX10's p-value
        # ranged 0.0465 to 0.0508, straddling 0.05, so the seed alone decided its
        # verdict in 2 of 13 runs. Using all guides removes one arbitrary choice
        # from a question that turned out to be decided at the third decimal place.
        ch = (k[0], k[1], k[2], k[3])
        change_lines[ch].add(f"{k[4]}/{k[5]}")
        fatal_here = any(lfc < cut for _gid, lfc in v)
        change_fatal[ch] = change_fatal.get(ch, False) or fatal_here

    def scope_stats(keep):
        sub = {ch: f for ch, f in change_fatal.items() if keep(ch)}
        n = len(sub)
        nf = sum(1 for v in sub.values() if v)
        pp = nf / n
        need = math.ceil(math.log(ALPHA) / math.log(1 - pp))
        bg = defaultdict(lambda: {"n": 0, "fatal": 0})
        for (g, _p, _r, _a), isf in sub.items():
            e = bg[g]
            e["n"] += 1
            if isf:
                e["fatal"] += 1
        return {"n_changes": n, "n_fatal": nf, "p": round(pp, 4),
                "n_needed": need, "by_gene": bg}

    ALL = scope_stats(lambda ch: True)
    MIS = scope_stats(lambda ch: ch[3] != "*")
    # the missense scope is the one that matters (D-304); it drives the labels
    n_changes, n_fatal, p, n_needed = (MIS["n_changes"], MIS["n_fatal"],
                                       MIS["p"], MIS["n_needed"])
    by_gene = MIS["by_gene"]

    rows, out = [], {"_meta": {
        "deliverable": "a measurement-adequacy map, not a gene list",
        "why": "every gene exclusion either stream proposed was withdrawn; the "
               "exercise was never 'finding the good genes' but 'discovering which "
               "genes we have enough measurements for'",
        "unit": "one DISTINCT REPLICATED CHANGE (>=2 distinct guides within one "
                "editor, cell line, screen and library), counted once, scored fatal "
                "if fatal in AT LEAST ONE cell line",
        "units_rejected": {
            "best_sampled_line": "a gene essential in one line is tolerated in "
                                 "another (D-016); worse, it can INVENT a categorical "
                                 "zero - CUL3's best-sampled line has 0 fatal while "
                                 "its HA1E line has 2",
            "all_lines_pooled": "treats one change measured in 6 lines as 6 "
                                "independent trials, inflating n sixfold (D-309's "
                                "error in a new place)",
        },
        "scope_used_for_labels": "MISSENSE ONLY (D-304: the all-changes baseline is "
                                 "largely a stop-gain detector; task 1 is scored on "
                                 "missense separately)",
        "all_changes_scope": {k: v for k, v in ALL.items() if k != "by_gene"},
        "missense_scope": {k: v for k, v in MIS.items() if k != "by_gene"},
        "scope_dissolved_the_borderline_case": "PEX10 P(zero) = 0.0441-0.0509 under "
                                               "all-changes (a knife-edge) but 0.0758 "
                                               "under missense - comfortably "
                                               "undetermined. Including stop-gains "
                                               "raises p (0.2889 vs 0.2492) and so "
                                               "lowers the n a zero needs.",
        "panel_replicated_changes": n_changes,
        "panel_fatal_somewhere": n_fatal,
        "panel_probability_a_replicated_change_is_fatal_somewhere": round(p, 4),
        "changes_needed_for_a_zero_to_be_informative": n_needed,
        "alpha": ALPHA,
        "labels": {"shown capable": "a fatal signal was observed",
                   "not yet measured enough to say": "none observed, and none would "
                                                     "have been expected either"},
        "no_gene_is_labelled_unable": True,
        "seed": SEED,
    }, "per_gene": {}}

    for g in sorted(set(list(by_gene) + list(refseqs))):
        e = by_gene.get(g, {"n": 0, "fatal": 0})
        n, nf = e["n"], e["fatal"]
        rv = rel.get(g, {})
        if n == 0:
            # NEVER MEASURED, which is categorically different from measured-and-
            # nothing-found (ffff-cases's D-214). No change in this gene was targeted
            # by two or more distinct guides in any single screen, so there is no
            # replicate to compare and the question cannot be asked of this screen at
            # all - not "no signal", but "no measurement capable of showing one".
            # This is the one distinction in the map that is a fact about the data
            # rather than about either stream's method.
            cap = ("NEVER MEASURED - no replicated MISSENSE change exists in this "
                   "screen (a gene may still carry a replicated stop-gain, as PMAIP1 "
                   "does: Q11Ter)")
        elif nf > 0:
            cap = "shown capable"
        else:
            pz = (1 - p) ** n if n else 1.0
            # A KNIFE-EDGE IS NOT A VERDICT. PEX10's p-value lands at 0.0465 here,
            # 0.0509 on ffff-cases's implementation, and anywhere in 0.0465-0.0508
            # depending only on which guides are sampled. A conclusion that flips
            # under defensible implementation choices is not a conclusion, so the
            # band around alpha is labelled as borderline rather than resolved in
            # either direction - and the asymmetric principle says do not exclude
            # on it.
            # The borderline band is set from OBSERVED implementation variance, not
            # an arbitrary multiple of alpha. PEX10's p-value moved over
            # 0.0441-0.0509 across the two streams' implementations and 13 seeds -
            # roughly +/-10% around 0.05 - so a band of [0.8*alpha, 1.25*alpha]
            # captures "could land either side depending on whose code ran it".
            # A value of 0.0758 is 1.5x alpha and is NOT borderline; it is simply
            # not significant. Using a wider band would have let PEX10 keep a
            # borderline label it does not earn under this scope.
            if pz < ALPHA * 0.8:
                cap = "no lethal signal, and enough measurements for that to mean something"
            elif pz <= ALPHA * 1.25:
                cap = "BORDERLINE - p-value near alpha, verdict flips on implementation choices"
            else:
                cap = "not yet measured enough to say"
        relv = rv.get("verdict") or "not rated"
        rec = {
            "gene": g,
            "protein_length": refseqs.get(g, {}).get("length"),
            "replicated_changes_missense": n,
            "fatal_in_at_least_one_line_missense": nf,
            "replicated_changes_all": ALL["by_gene"].get(g, {"n": 0})["n"],
            "fatal_in_at_least_one_line_all": ALL["by_gene"].get(g, {"fatal": 0})["fatal"],
            "p_zero_if_none_fatal": (None if nf > 0 or not n
                                     else round((1 - p) ** n, 4)),
            "task1_capability": cap,
            "reliability_verdict": relv,
            "reliability_point_estimate": rv.get("best_powered_reliability"),
            "reliability_ci95": (rv.get("ci95") or [None, None]),
            "what_this_permits": (
                "task 1 (binary) and task 2 (continuous) scoring"
                if nf > 0 and relv == "confidently above floor" else
                "task 1 and task 2, with reliability undetermined" if nf > 0 else
                "task 2 only; task 1 undetermined"),
        }
        out["per_gene"][g] = rec
        rows.append(rec)

    cap = [r["gene"] for r in rows if r["task1_capability"] == "shown capable"]
    nmeas = [r["gene"] for r in rows
             if r["task1_capability"] == "not yet measured enough to say"]
    hard = [r["gene"] for r in rows
            if r["task1_capability"].startswith("no lethal signal, and enough")]
    border = [r["gene"] for r in rows if r["task1_capability"].startswith("BORDERLINE")]
    never = [r["gene"] for r in rows if r["task1_capability"].startswith("NEVER MEASURED")]
    both = [r["gene"] for r in rows if r["task1_capability"] == "shown capable"
            and r["reliability_verdict"] == "confidently above floor"]
    out["_summary"] = {
        "shown_capable": cap, "n_shown_capable": len(cap),
        "not_yet_measured_enough": nmeas, "n_not_yet_measured_enough": len(nmeas),
        "no_signal_with_adequate_measurement": hard, "n_with_adequate_null": len(hard),
        "borderline_verdict_flips_on_implementation": border,
        "never_measured_no_replicated_change_exists": never,
        "n_never_measured": len(never),
        "positively_qualified_on_both_capability_and_reliability": both,
        "genes_excluded": [],
        "note": "the excluded list is empty and that is the result, not an omission",
    }
    with open(os.path.join(HERE, "measurement_adequacy.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    with open(os.path.join(HERE, "measurement_adequacy.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in sorted(rows, key=lambda r: (-r["fatal_in_at_least_one_line_missense"],
                                             -r["replicated_changes_missense"])):
            w.writerow(r)

    s = out["_summary"]
    L = ["# Measurement-adequacy map for the 47 screen genes", "",
         "**This replaces every gene list and every exclusion list in this project.** Both streams spent the",
         "day building gates to decide which genes were good enough to score, and *every exclusion either of",
         "us proposed was withdrawn*. The exercise was never \"finding the good genes\" — it was",
         "**discovering which genes we have enough measurements for**.", "",
         "A gene list implies a judgement about biology. A map states a fact about the data. So **no gene",
         "here is described as unable to support a task.** The two honest labels are *shown capable* and",
         "*not yet measured enough to say*.", "",
         "## The unit, which took three attempts between two sessions", "",
         "The question is whether a gene shows any lethal signal, so the independent unit is **one distinct",
         "replicated change** (at least two distinct guides within one editor, cell line, screen and",
         "library), counted once, scored fatal if fatal in **at least one** cell line.", "",
         "Two units we each tried first, and why both are wrong:", "",
         "- **Each gene's best-*sampled* cell line** (my first attempt). A gene essential in one line is",
         "  tolerated in another (D-016), so the line with most measurements is not where lethality shows.",
         "  Worse — ffff-cases found it can **invent a categorical zero that does not exist**: CUL3's",
         "  best-sampled line has 0 fatal pairs while its HA1E line has 2. We were excluding genes on zeros",
         "  the aggregation itself had created.",
         "- **All lines pooled as independent trials** (their first attempt). That treats one change",
         "  measured in 6 lines as 6 trials, inflating n sixfold — D-309's error in a new place.", "",
         "## Why a zero needs power", "",
         "With *n* replicated changes in a gene and a panel-wide probability *p* that such a change is fatal",
         "somewhere, the chance of observing zero is **(1−p)ⁿ**. A gene showing no lethal signal is",
         "informative only if *n* was large enough that a signal would probably have appeared. Otherwise",
         "\"no signal\" and \"no measurement\" are indistinguishable, and only the first could justify",
         "exclusion.", "",
         "**And \"never measured\" is a third thing again**, categorically different from both: if no change",
         "in a gene was targeted by two or more distinct guides in any single screen, there is no replicate",
         "to compare and the question cannot be asked of this screen. Not *no signal* — *no measurement",
         "capable of showing one*. This is the only distinction in the map that is a fact about the data",
         "rather than about either stream's method.", "",
         f"- Panel replicated changes: **{n_changes}**",
         f"- Fatal in at least one line: **{n_fatal}**",
         f"- So **p = {p:.4f}**",
         f"- **A zero needs n ≥ {n_needed} replicated changes to be informative at {ALPHA}.**", "",
         "## Result", "",
         f"- **Shown capable** (a fatal signal was observed): **{s['n_shown_capable']}**",
         f"- **Not yet measured enough to say**: **{s['n_not_yet_measured_enough']}** — "
         f"{', '.join(s['not_yet_measured_enough'])}",
         f"- No signal *with* adequate measurement — the only category that could justify exclusion: "
         f"**{s['n_with_adequate_null']}** — {', '.join(s['no_signal_with_adequate_measurement']) or 'NONE'}",
         f"- **Borderline**, p-value near alpha so the verdict flips on implementation choices: "
         f"**{', '.join(s['borderline_verdict_flips_on_implementation']) or 'NONE'}**",
         f"- **NEVER MEASURED** — no change in the gene was targeted by two or more distinct guides in any "
         f"single screen, so the question cannot be asked of this screen at all: "
         f"**{s['n_never_measured']}** — {', '.join(s['never_measured_no_replicated_change_exists']) or 'NONE'}",
         f"- **Genes excluded: 0.** The empty list is the result, not an omission.", "",
         f"- Positively qualified on both capability *and* label reliability: "
         f"**{', '.join(s['positively_qualified_on_both_capability_and_reliability'])}**", "",
         "## Declare this bias when drawing a held-out set", "",
         "The replicated-change count correlates **+0.844** with protein length, so any set chosen by",
         "measurement adequacy is chosen largely **by protein length** and will over-represent long",
         "multi-domain genes. That is a bias to declare, not a quality criterion. If length balance matters,",
         "draw within length strata — and state plainly that short genes cannot currently be assessed.", "",
         "## Per gene", "",
         "| gene | length | missense replicated | missense fatal | all replicated | P(zero) | task 1 | reliability |",
         "|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (-r["fatal_in_at_least_one_line_missense"],
                                         -r["replicated_changes_missense"])):
        pz = "-" if r["p_zero_if_none_fatal"] is None else f"{r['p_zero_if_none_fatal']:.4f}"
        L.append(f"| {r['gene']} | {r['protein_length']} | "
                 f"{r['replicated_changes_missense']} | "
                 f"{r['fatal_in_at_least_one_line_missense']} | "
                 f"{r['replicated_changes_all']} | {pz} | {r['task1_capability']} | "
                 f"{r['reliability_verdict']} |")
    L.append("")
    with open(os.path.join(HERE, "measurement_adequacy.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print(json.dumps({k: v for k, v in out["_meta"].items()
                      if k.startswith("panel") or k.startswith("changes")}, indent=1))
    print(json.dumps({k: v for k, v in s.items() if k.startswith("n_")
                      or k == "positively_qualified_on_both_capability_and_reliability"
                      or k == "not_yet_measured_enough"}, indent=1))


if __name__ == "__main__":
    main()
