#!/usr/bin/env python
"""The baseline an agent has to beat: physics and annotation rules, no literature,
no fitted model, no learning. Evaluated the way the box evaluates (D-017).

WHY THIS EXISTS. D-014 point 2, in Amit's framing: if a language-model agent cannot
beat physical rules computed in a few lines, it is adding nothing. So this file is
deliberately dumb. There is no training step, no parameter fitted to the labels,
and nothing read from a paper. It is a weighted sum of properties that follow from
the structure and the chemistry, with the weights written down by hand from the
mechanisms in D-014 and never tuned against the answers. If an agent loses to this,
the agent is not reasoning; if the box cannot even be scored against this, the box
is not measuring anything.

HOW IT IS SCORED, and why each choice is forced.

**Matthews correlation coefficient (MCC) as the headline, not accuracy.** Fatal
changes are a 12-15% minority (D-017). An agent that answers "nothing is fatal"
scores 85-88% accuracy while discovering precisely nothing, so accuracy is not a
measure of anything here, it is a measure of the class balance. MCC is a
correlation between two binary vectors: it uses all four cells of the confusion
matrix, so it is near 0 for any constant answer no matter which class dominates,
+1 for perfect agreement and -1 for perfect disagreement. The all-zeros and
all-ones scores are printed beside every result so the gaming floor is visible
rather than assumed.

**Per protein, and per cell line.** Per protein because that is the unit of the
task (D-013, D-017). Per cell line because essentiality is a property of the cell,
not of the protein (D-016): a gene is only lethal to break if the cell has no other
route around it, and which genes those are differs between a near-haploid leukaemia
line and a melanoma line. Pooling lines averages a real effect with a null one.

**The threshold comes from the non-targeting controls, per cell line.** A guide that
targets nothing still produces a log fold change, because of sampling noise in the
screen. The 5th percentile of those control guides is the depletion that 5% of
guides reach by noise alone, so calling anything below it "fatal" carries a 5%
empirical false-positive rate by construction, rather than a number picked by hand
(D-017). It is recomputed here per (editor, cell line), because each line's screen
has its own noise.

**Power is reported before score.** This is the lesson ffff-cases and I arrived at
from opposite directions on the same day: a rate computed over cases the measure
could not possibly answer is diluted to meaninglessness. For a gene that is simply
not essential in a line, NO change of any kind can deplete cells, so there is no
signal for any method to find and an MCC near 0 says nothing about the method. So
every gene x cell-line pair reports its fatal count first, and the headline is
restricted to pairs that have enough fatal changes to be scorable. The unrestricted
number is printed too, so the dilution is visible rather than hidden.

Usage:  python features/baseline.py
Reads:  features/residue_features.csv, C:\\Temp\\ffff\\curated\\guide_lfc.csv
Writes: features/baseline_results.json, features/baseline_results.md
"""
import csv
import json
import math
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chemistry import RSA_BURIED_THRESHOLD  # noqa: E402

SCREEN = r"C:\Temp\ffff\curated\guide_lfc.csv"
CONTROL_PERCENTILE = 5.0
MIN_FATAL_TO_SCORE = 5      # a pair with fewer fatal changes cannot be scored meaningfully
MIN_TOTAL_TO_SCORE = 20
PLDDT_MIN = 70.0            # below this the model's local geometry is not reliable


# ---------------------------------------------------------------- the predictors

def f(r, k):
    v = r.get(k)
    if v in (None, "", "None"):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def b(r, k):
    return r.get(k) == "True"


def score_physics(r):
    """Chemistry + burial only. No annotation, no literature.
    Returns (score, usable). usable is False when there is no trustworthy
    structure AND no chemistry, i.e. the rules have nothing to work with."""
    s = 0.0
    if b(r, "is_stop_gain"):
        # A stop codon truncates the protein. This is not chemistry; it is the
        # removal of everything downstream, and it is the single most reliable
        # physical predictor of loss of function there is.
        return 3.0, True
    rsa, pl = f(r, "rsa"), f(r, "plddt")
    buried = (rsa is not None and pl is not None and pl >= PLDDT_MIN
              and rsa < RSA_BURIED_THRESHOLD)
    exposed = (rsa is not None and pl is not None and pl >= PLDDT_MIN
               and rsa >= RSA_BURIED_THRESHOLD)
    have_struct = buried or exposed
    dv, dh = f(r, "volume_increase_A3"), f(r, "hydropathy_delta")
    if dv is None:
        return 0.0, have_struct
    # 1. Bulk in a packed core. No room to put it, so the backbone must move.
    if buried:
        s += dv / 60.0                       # per ~60 A^3 of added bulk
        if f(r, "volume_delta_A3") is not None and f(r, "volume_delta_A3") < -40:
            s += 0.5                         # a cavity left behind also destabilises
    # 2. Charge. A flip reverses an attraction into a repulsion; losing a charge
    #    only removes the attraction. A buried charge is unusual and load-bearing.
    if b(r, "charge_flip"):
        s += 1.5 if buried else 1.0
    elif b(r, "charge_lost"):
        s += 0.8 if buried else 0.3
    elif b(r, "charge_gained"):
        s += 1.0 if buried else 0.2          # burying a new charge is expensive
    # 3. A greasy patch on a polar surface: a sticky spot that binds the wrong thing.
    if exposed and b(r, "to_hydrophobic_from_polar_or_charged"):
        s += 0.6
    if buried and dh is not None and dh < -3:
        s += 0.4                             # polar group forced into the greasy core
    # 4. Backbone effects, which do not depend on burial.
    if b(r, "proline_introduced"):
        ss = r.get("approx_secondary_structure") or ""
        s += 1.2 if ss in ("approx_helix", "approx_strand") else 0.5
    if b(r, "glycine_lost") and buried:
        s += 0.4
    return s, (have_struct or dv is not None)


def score_annotation(r):
    """Curated functional annotation only. No structure, no chemistry."""
    t = r.get("uniprot_feature_types") or ""
    d = (r.get("uniprot_feature_descriptions") or "").lower()
    s = 0.0
    if b(r, "is_stop_gain"):
        s += 3.0
    if "Active site" in t:
        s += 2.0
    if "Binding site" in t:
        s += 1.5
    if "Metal binding" in t or "metal" in d:
        s += 1.5
    if "Motif" in t:
        s += 1.0
    if "Zinc finger" in t:
        s += 1.0
    if "Domain" in t:
        s += 0.6
    if "Mutagenesis" in t:
        s += 0.8
    if "Natural variant" in t:
        s += 0.3
    if "Modified residue" in t:
        s += 0.3
    return s, bool(t) or b(r, "is_stop_gain")


def score_stopgain_only(r):
    """The trivial shortcut. The trial agent in D-013 scored exactly this, which is
    why it is here: any method that does not beat it has learned nothing."""
    return (1.0 if b(r, "is_stop_gain") else 0.0), True


def score_interface(r):
    """Contacts observed in EXPERIMENTAL structures of complexes.

    This is the feature class a monomer model cannot supply (D-304). An interface
    residue is exposed when the protein sits alone and becomes buried only once the
    partner arrives, so burial computed on an AlphaFold model reads it as tolerant.
    Here the evidence is a measured contact, so the blindness does not apply.

    A self-interface (the protein against another copy of itself) is weighted below
    a heterodimeric one, not because it is less real - death-domain oligomerisation
    is how FAS signals at all - but because a crystal contact between two copies in
    the lattice is harder to distinguish from a functional oligomer. Contacts made
    only with an antibody or other crystallisation tool score ZERO: that partnership
    is a laboratory artefact, and such a residue is usually just exposed."""
    s = 0.0
    if b(r, "is_stop_gain"):
        s += 3.0
    if b(r, "at_biological_interface"):
        s += 1.4
    elif b(r, "at_self_interface"):
        s += 0.8
    if b(r, "at_ligand_site"):
        s += 1.0
    if b(r, "at_metal_or_ion_site"):
        s += 1.4          # a lost metal ion usually costs the fold or the catalysis
    usable = any(r.get(k) not in (None, "", "None") for k in
                 ("at_biological_interface", "at_self_interface", "at_ligand_site"))
    return s, bool(usable or b(r, "is_stop_gain"))


PREDICTORS = {
    "physics_only": score_physics,
    "annotation_only": score_annotation,
    "interface_only": score_interface,
    "physics_plus_annotation": lambda r: (
        (score_physics(r)[0] + score_annotation(r)[0]),
        (score_physics(r)[1] or score_annotation(r)[1])),
    "physics_plus_interface": lambda r: (
        (score_physics(r)[0] + score_interface(r)[0]),
        (score_physics(r)[1] or score_interface(r)[1])),
    "all_three": lambda r: (
        (score_physics(r)[0] + score_annotation(r)[0] + score_interface(r)[0]),
        (score_physics(r)[1] or score_annotation(r)[1] or score_interface(r)[1])),
    "stop_gain_only": score_stopgain_only,
}


# ---------------------------------------------------------------- the metric

def mcc(tp, tn, fp, fn):
    """Matthews correlation coefficient. Returns None when it is undefined, which
    happens exactly when a predictor is CONSTANT (all one class) or the truth is.
    Returning None rather than 0.0 is deliberate: 'undefined' and 'no correlation'
    are different facts and the all-zeros baseline should show which one it is."""
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if den == 0:
        return None
    return (tp * tn - fp * fn) / den


def confusion(pred, truth):
    tp = sum(1 for p, t in zip(pred, truth) if p and t)
    tn = sum(1 for p, t in zip(pred, truth) if not p and not t)
    fp = sum(1 for p, t in zip(pred, truth) if p and not t)
    fn = sum(1 for p, t in zip(pred, truth) if not p and t)
    return tp, tn, fp, fn


def evaluate(scores, truth):
    """Threshold the continuous score so that the number of positives predicted
    equals the number of actual positives. This is the fairest single operating
    point for comparing a score against a binary label without fitting anything:
    it gives every predictor the same budget of positive calls, so no predictor
    wins by being more or less trigger-happy than another."""
    n_pos = sum(truth)
    if n_pos == 0 or n_pos == len(truth):
        return None
    # A CONSTANT predictor carries no information, and must not be allowed to earn
    # a score from the order the rows happen to sit in. Ranking ties are broken by
    # position, so without this guard "stop-gain only" scored +0.21 on a subset
    # with no stop-gains in it at all - pure tie-breaking artefact. An all-equal
    # score is reported as undefined, which is what it is.
    if len(set(scores)) <= 1:
        return {"mcc": None, "precision": None, "recall": None,
                "tp": None, "tn": None, "fp": None, "fn": None,
                "n": len(truth), "n_fatal": n_pos, "n_predicted_positive": None,
                "constant_predictor": True}
    order = sorted(range(len(scores)), key=lambda i: -scores[i])
    pred = [False] * len(scores)
    for i in order[:n_pos]:
        pred[i] = True
    tp, tn, fp, fn = confusion(pred, truth)
    m = mcc(tp, tn, fp, fn)
    return {"mcc": None if m is None else round(m, 4),
            "precision": round(tp / (tp + fp), 4) if tp + fp else None,
            "recall": round(tp / (tp + fn), 4) if tp + fn else None,
            "tp": tp, "tn": tn, "fp": fp, "fn": fn,
            "n": len(truth), "n_fatal": n_pos,
            "n_predicted_positive": n_pos}


# ---------------------------------------------------------------- data

def control_thresholds():
    """The 5th percentile of non-targeting control guides, per (editor, cell line)."""
    ctl = defaultdict(list)
    with open(SCREEN, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["category"] != "No Mutation":
                continue
            try:
                ctl[(r["editor"], r["cell_line"])].append(float(r["LFC"]))
            except ValueError:
                continue
    out = {}
    for k, v in ctl.items():
        v.sort()
        idx = max(0, min(len(v) - 1, int(round(CONTROL_PERCENTILE / 100.0 * len(v))) - 1))
        out[k] = {"threshold_lfc": round(v[idx], 5), "n_control_guides": len(v),
                  "control_mean": round(statistics.fmean(v), 5),
                  "control_sd": round(statistics.stdev(v), 5)}
    return out


def main():
    thr = control_thresholds()
    rows = list(csv.DictReader(open(os.path.join(HERE, "residue_features.csv"), newline="")))

    groups = defaultdict(list)                      # (gene, editor, cell_line) -> rows
    for r in rows:
        groups[(r["gene"], r["editor"], r["cell_line"])].append(r)

    results = {"_meta": {
        "control_percentile": CONTROL_PERCENTILE,
        "thresholds_per_editor_cell_line": {f"{e}/{c}": v for (e, c), v in sorted(thr.items())},
        "rsa_buried_threshold": RSA_BURIED_THRESHOLD,
        "plddt_min_for_structural_features": PLDDT_MIN,
        "min_fatal_to_score": MIN_FATAL_TO_SCORE,
        "min_total_to_score": MIN_TOTAL_TO_SCORE,
        "operating_point": "score thresholded so predicted-positive count == actual "
                           "fatal count, giving every predictor the same budget",
        "note": "no parameter in any predictor was fitted to the labels",
    }, "per_group": {}, "headline": {}, "feature_enrichment": {}}

    scorable = []
    for (gene, ed, cl), grp in sorted(groups.items()):
        t = thr.get((ed, cl))
        if not t:
            continue
        cut = t["threshold_lfc"]
        truth = [f(r, "lfc_mean") is not None and f(r, "lfc_mean") < cut for r in grp]
        n_fatal = sum(truth)
        entry = {"n_changes": len(grp), "n_fatal": n_fatal,
                 "fatal_rate": round(n_fatal / len(grp), 4) if grp else None,
                 "threshold_lfc": cut,
                 "scorable": bool(n_fatal >= MIN_FATAL_TO_SCORE
                                  and len(grp) >= MIN_TOTAL_TO_SCORE
                                  and n_fatal < len(grp))}
        for name, fn_ in PREDICTORS.items():
            sc, usable = zip(*[fn_(r) for r in grp])
            entry[name] = evaluate(list(sc), truth)
            entry[f"{name}_n_usable"] = sum(usable)
        # the gaming floor
        tp, tn, fp, fn = confusion([False] * len(grp), truth)
        entry["all_zeros"] = {"mcc": mcc(tp, tn, fp, fn),
                              "accuracy": round(tn / len(grp), 4)}
        tp, tn, fp, fn = confusion([True] * len(grp), truth)
        entry["all_ones"] = {"mcc": mcc(tp, tn, fp, fn),
                             "accuracy": round(tp / len(grp), 4)}
        results["per_group"][f"{gene}|{ed}|{cl}"] = entry
        if entry["scorable"]:
            scorable.append((gene, ed, cl, entry))

    # headline: mean MCC over scorable groups, per cell line and overall
    def mean_mcc(entries, name):
        v = [e[name]["mcc"] for e in entries if e.get(name) and e[name]["mcc"] is not None]
        return {"mean_mcc": round(statistics.fmean(v), 4) if v else None,
                "n_groups": len(v),
                "median_mcc": round(statistics.median(v), 4) if v else None,
                "min": round(min(v), 4) if v else None,
                "max": round(max(v), 4) if v else None}

    for name in PREDICTORS:
        results["headline"][name] = {
            "scorable_groups_only": mean_mcc([e for *_x, e in scorable], name),
            "all_groups_including_unpowered": mean_mcc(
                [e for e in results["per_group"].values()], name),
            "per_cell_line": {
                f"{ed}/{cl}": mean_mcc([e for g, e_, c_, e in scorable
                                        if (e_, c_) == (ed, cl)], name)
                for (ed, cl) in sorted(thr)
            },
        }
    results["headline"]["_gaming_floor"] = {
        "all_zeros_mcc": "undefined (a constant predictor has no correlation); "
                         "its ACCURACY is high only because fatal is the minority class",
        "all_ones_mcc": "undefined, same reason",
        "mean_all_zeros_accuracy": round(statistics.fmean(
            [e["all_zeros"]["accuracy"] for *_x, e in scorable]), 4) if scorable else None,
        "mean_all_ones_accuracy": round(statistics.fmean(
            [e["all_ones"]["accuracy"] for *_x, e in scorable]), 4) if scorable else None,
    }

    # feature enrichment among fatal changes, measure stated, one cell line at a time
    FEATS = [("is_stop_gain", lambda r: b(r, "is_stop_gain")),
             ("charge_flip", lambda r: b(r, "charge_flip")),
             ("charge_lost", lambda r: b(r, "charge_lost")),
             ("buried_rsa_lt_0.25_confident", lambda r: (
                 f(r, "rsa") is not None and f(r, "plddt") is not None
                 and f(r, "plddt") >= PLDDT_MIN and f(r, "rsa") < RSA_BURIED_THRESHOLD)),
             ("volume_increase_ge_60A3", lambda r: (
                 f(r, "volume_increase_A3") or 0) >= 60),
             ("proline_introduced", lambda r: b(r, "proline_introduced")),
             ("in_annotated_domain", lambda r: "Domain" in (r.get("uniprot_feature_types") or "")),
             ("has_mutagenesis_annotation", lambda r: "Mutagenesis" in (r.get("uniprot_feature_types") or "")),
             ("to_hydrophobic_from_polar_or_charged",
              lambda r: b(r, "to_hydrophobic_from_polar_or_charged"))]
    for (ed, cl), t in sorted(thr.items()):
        cut = t["threshold_lfc"]
        sub = [r for r in rows if r["editor"] == ed and r["cell_line"] == cl]
        # restrict to genes that are scorable in THIS line, per the power lesson
        ok_genes = {g for g, e_, c_, _e in scorable if (e_, c_) == (ed, cl)}
        sub = [r for r in sub if r["gene"] in ok_genes]
        fatal = [r for r in sub if (f(r, "lfc_mean") or 0) < cut]
        d = {"n_changes": len(sub), "n_fatal": len(fatal),
             "genes_included": sorted(ok_genes),
             "measure": "fraction of changes carrying the feature, among fatal vs "
                        "non-fatal, restricted to genes scorable in this cell line"}
        for fname, pred in FEATS:
            nf = sum(1 for r in fatal if pred(r))
            nn = sum(1 for r in sub if pred(r)) - nf
            n_non = len(sub) - len(fatal)
            d[fname] = {
                "fatal_with": nf, "fatal_total": len(fatal),
                "fatal_frac": round(nf / len(fatal), 4) if fatal else None,
                "nonfatal_with": nn, "nonfatal_total": n_non,
                "nonfatal_frac": round(nn / n_non, 4) if n_non else None,
                "enrichment": (round((nf / len(fatal)) / (nn / n_non), 3)
                               if fatal and n_non and nn else None),
            }
        results["feature_enrichment"][f"{ed}/{cl}"] = d

    with open(os.path.join(HERE, "baseline_results.json"), "w") as fh:
        json.dump(results, fh, indent=1)

    # -------- report
    L = ["# The baseline that has to be beaten", "",
         "Physical and annotation rules, no literature, no fitted model, nothing learned from the labels.",
         "If an agent cannot beat this, it is not reasoning (D-014 point 2).", "",
         "## How it is scored", "",
         "**Matthews correlation coefficient (MCC)**, not accuracy. Fatal changes are a minority, so an",
         "agent answering \"nothing is fatal\" scores high accuracy while discovering nothing. MCC uses all",
         "four cells of the confusion matrix and sits near zero for any constant answer.", "",
         "**Per protein and per cell line.** Essentiality is a property of the cell, not the protein (D-016).", "",
         "**Threshold from the non-targeting controls, per cell line** (the "
         f"{CONTROL_PERCENTILE:.0f}th percentile, a 5% empirical false-positive rate by construction):", ""]
    L.append("| editor / cell line | threshold LFC | control guides | control mean | control SD |")
    L.append("|---|---|---|---|---|")
    for (ed, cl), t in sorted(thr.items()):
        L.append(f"| {ed} / {cl} | {t['threshold_lfc']} | {t['n_control_guides']} | "
                 f"{t['control_mean']} | {t['control_sd']} |")
    L += ["", "**Same budget for every predictor**: each score is cut so that the number of changes it calls",
          "fatal equals the number actually fatal, so nothing wins by being more trigger-happy.", "",
          "**Power before score.** For a gene that is not essential in a line, no change of any kind can",
          "deplete cells, so there is no signal for any method to find and an MCC near zero says nothing",
          f"about the method. A gene x cell-line pair is scored only with at least {MIN_FATAL_TO_SCORE} fatal",
          f"changes and {MIN_TOTAL_TO_SCORE} changes total. The diluted all-pairs number is shown too.", "",
          "## Headline", "",
          "| predictor | mean MCC (scorable pairs) | pairs | median | min | max | mean MCC (all pairs, diluted) |",
          "|---|---|---|---|---|---|---|"]
    for name in PREDICTORS:
        h = results["headline"][name]
        s, a = h["scorable_groups_only"], h["all_groups_including_unpowered"]
        L.append(f"| `{name}` | **{s['mean_mcc']}** | {s['n_groups']} | {s['median_mcc']} | "
                 f"{s['min']} | {s['max']} | {a['mean_mcc']} |")
    gf = results["headline"]["_gaming_floor"]
    L += ["", "### The gaming floor", "",
          f"- **all-zeros** (call nothing fatal): MCC **undefined** - a constant predictor has no "
          f"correlation - but accuracy **{gf['mean_all_zeros_accuracy']}**. This is the number an agent "
          f"can score while discovering nothing, and it is why accuracy is not used.",
          f"- **all-ones** (call everything fatal): MCC undefined, accuracy "
          f"**{gf['mean_all_ones_accuracy']}**.", "",
          "## Per cell line", "",
          "| predictor | " + " | ".join(f"{e}/{c}" for e, c in sorted(thr)) + " |",
          "|---" * (len(thr) + 1) + "|"]
    for name in PREDICTORS:
        pc = results["headline"][name]["per_cell_line"]
        L.append(f"| `{name}` | " + " | ".join(
            f"{pc[f'{e}/{c}']['mean_mcc']} (n={pc[f'{e}/{c}']['n_groups']})"
            for e, c in sorted(thr)) + " |")
    L += ["", "## Scorable gene x cell-line pairs", "",
          "| gene | editor | line | changes | fatal | rate | physics | annotation | both | stop-gain only |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for gene, ed, cl, e in sorted(scorable, key=lambda x: -(x[3]["physics_plus_annotation"]
                                                            or {"mcc": -9})["mcc"] or 0):
        def g(n):
            v = e.get(n)
            return "-" if not v or v["mcc"] is None else f"{v['mcc']:+.3f}"
        L.append(f"| {gene} | {ed} | {cl} | {e['n_changes']} | {e['n_fatal']} | "
                 f"{e['fatal_rate']:.1%} | {g('physics_only')} | {g('annotation_only')} | "
                 f"{g('physics_plus_annotation')} | {g('stop_gain_only')} |")
    L += ["", "## Feature enrichment among fatal changes", "",
          "Measure: the fraction of changes carrying the feature among fatal versus non-fatal changes,",
          "restricted to the genes scorable in that cell line. Enrichment is the ratio of those fractions.",
          "A ratio near 1 means the feature does not separate the classes.", ""]
    for key, d in results["feature_enrichment"].items():
        L += [f"### {key} - {d['n_fatal']} fatal of {d['n_changes']} changes, "
              f"{len(d['genes_included'])} genes", "",
              "| feature | fatal with | fatal % | non-fatal with | non-fatal % | enrichment |",
              "|---|---|---|---|---|---|"]
        def pct(x):
            return "-" if x is None else f"{x:.1%}"

        def mult(x):
            return "-" if x is None else f"{x:.2f}x"

        for fname, _ in FEATS:
            v = d[fname]
            L.append(f"| `{fname}` | {v['fatal_with']}/{v['fatal_total']} | "
                     f"{pct(v['fatal_frac'])} | "
                     f"{v['nonfatal_with']}/{v['nonfatal_total']} | "
                     f"{pct(v['nonfatal_frac'])} | {mult(v['enrichment'])} |")
        L.append("")
    with open(os.path.join(HERE, "baseline_results.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print(json.dumps({"headline": results["headline"],
                      "n_scorable_pairs": len(scorable),
                      "n_pairs_total": len(results["per_group"])}, indent=1))


if __name__ == "__main__":
    main()
