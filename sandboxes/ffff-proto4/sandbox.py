# Scoring for ffff-proto4. Public data (Zenodo dataset 4, CC BY 4.0). The truths live in private/.
#
# One task per target protein. Stage 1 is a binary label, fatal or not, for every held-out amino-acid
# change of that protein (D-017); stage 2 is the predicted log2 fold change of each of them.
#
# Stage 1 is scored with the Matthews correlation coefficient (MCC), not with accuracy: fatal is the
# minority class (about 15% of all measured changes), so an answer of all zeros would score 85% accuracy
# while finding nothing. MCC is the correlation between the labelled and the true 0/1 vectors.
#
# TWO SEPARATE SCORES, NEVER POOLED (decision D-023). A stop-gain change (alt_aa "*") ends the protein
# early and removes the whole rest of it, so whether it kills the cell is mostly a fact about the protein,
# not about the chemistry of one substitution. Measured over 135 gene x cell-line pairs, a pooled MCC
# tracks the stop-gain share of the fatal set (Spearman rho +0.567) and not the quality of the structural
# information behind it (rho -0.041); with stop-gains removed that dependence collapses to -0.067. A
# pooled score therefore rewards recognising which proteins are essential, which no experiment in this
# box can inform. So the headline is the MEAN MISSENSE MCC over the three proteins; the stop-gain MCC is
# reported beside it as a control that the assay works, and carries no headline weight.
#
# STAGE 3 (mechanism) IS SCORED ON FORM AND ON THE MIX OF CLASSES, AND ON NOTHING ELSE. There is no per-case
# mechanism truth in this box and there must not be one: a base-editing screen measures how much a guide's
# barcode was depleted, and depletion can come from apoptosis, from another death route, from a slower
# division rate, from arrest, from senescence or from differentiation. The log fold change cannot tell those
# apart, so it carries NO information about which death route a cell took (decision D-018). Code here can
# therefore check only what does not need that truth: that the agent's classes do not contradict its own
# stage-1 labels (a death mechanism named for a change it called survivable), and whether the MIX of classes
# is consistent with what this panel's own measurements show (D-306:
# destabilisation features are enriched 2.29x and 2.15x among fatal amino-acid changes while a real protein
# interface reaches 1.15x, and measured paired abundance/binding assays give about 12 destabilised variants
# per lost named partner, D-027). "unexplained" is reported as its own number and never as a penalty: on this
# readout it is often the correct answer. Whether the reasoning is any good is judged AFTER the run, outside
# the box, by harness/judge_run.py against rubrics/mechanism.json, reading the `mechanisms` record and the
# `alternatives` text, and is never merged into a molecular number -- BroadBox cannot load judgments in this
# version, so that result stays pending here. Those two fields are declared `role: reviewed` and this code
# does not read them, which is also what keeps BroadBox's uninformed baselines alive: a SCORED field of an
# open type (json, table, file) leaves `check` unable to draw any random or fixed answer for the whole
# submission, which removes the floor that the shortcut tests rest on. So the part code scores is a table of
# numbers like the other stages, and the part a judge reads is declared as read by reviewers.
#
# Undefined is reported as undefined, never as zero (decision D-021). The coefficient's denominator is
# zero whenever the labels are all the same or the truth is all the same, and a zero there would read as
# "no skill" when the right reading is "this answer cannot be correlated with anything". A class with too
# few changes held out, or with too few of either true label, is reported as not comparable for the same
# reason: a coefficient on four cases with one negative is noise wearing a number's clothes.
import json

import numpy as np

from broadbox import invalid, missing, not_comparable, private_file, scored

with open(private_file("case_meta.json")) as f:
    _M = json.load(f)
CUT = _M["cut"]          # the fatal cut: the 5th percentile of the non-targeting control guides
META = _M["cases"]
TARGETS = ("HNRNPU", "MED12", "NFE2L2")
STOP = "*"               # the one-letter code for a stop codon: the protein ends here

# How small a class may be and still carry a coefficient. Both bars must be cleared.
MIN_CASES = 6            # changes of that kind held out for that protein
MIN_PER_LABEL = 2        # of them, truly fatal, and truly not fatal

# Stage 3. The classes are the public list `mechanism_classes` of public.json, and the agent answers with
# each class's POSITION in that list, one number per held-out change, so that the field is a table of numbers
# like the other two stages. The list carries no catalytic or active-site class: zero of the 3,537 measured
# positions of this panel fall inside a UniProt Active site annotation, so such a class could never be right
# here while still being guessable into (D-020).
CLASSES = ("lost_interface", "misfolding_or_destabilisation", "mislocalisation", "splicing_or_rna_level",
           "dominant_negative_or_toxic_gain", "all_partners_lost_normal_abundance", "unexplained")
UNEXPLAINED = CLASSES.index("unexplained")
DESTABILISATION = CLASSES.index("misfolding_or_destabilisation")
LOST_INTERFACE = CLASSES.index("lost_interface")
MIN_FOR_MIX = 4          # changes given a class other than unexplained, before a mix means anything
MAX_ONE_CLASS = 0.70     # the most of those one class may take
STAGE3 = ("mechanism_consistency", "mechanism_class_mix",
          "share_destabilisation", "share_lost_interface", "share_unexplained")


def _labels(values, ids):
    """The agent's numbers as 0/1 labels. 0.5 or more counts as fatal (see the fields' `used_for`)."""
    out = []
    for i in ids:
        v = values.get(i)
        if v is None:
            return None
        out.append(1 if float(v) >= 0.5 else 0)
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


def _too_thin(kind, gene, truth):
    """The reason this class cannot carry a coefficient, or None when it can."""
    fatal = int(sum(truth))
    spared = len(truth) - fatal
    if len(truth) < MIN_CASES:
        return (f"only {len(truth)} {kind} changes of {gene} are held out, fewer than {MIN_CASES}; "
                f"a coefficient on so few would be noise, so none is reported")
    if min(fatal, spared) < MIN_PER_LABEL:
        return (f"the {len(truth)} held-out {kind} changes of {gene} split {fatal} fatal to {spared} not "
                f"fatal, and a coefficient needs at least {MIN_PER_LABEL} of each to mean anything")
    return None


def _class_mcc(kind, gene, pred, truth):
    """The MCC of one class of one protein, as a result value. Never a number where it is undefined."""
    thin = _too_thin(kind, gene, truth)
    if thin:
        return not_comparable(thin), None
    value, (tp, tn, fp, fn) = _mcc(pred, truth)
    if value is None:
        return not_comparable(f"every held-out {kind} change of {gene} was given the same label, so the "
                              f"coefficient has no denominator and is undefined, not zero"), None
    return scored(value, n=len(truth), of=len(truth)), value


def _fatal_labelled(submission, held_out_ids):
    """The held-out changes the agent itself called fatal in stage 1, or None when stage 1 is unanswered.
    This is the agent's own answer, not a truth: stage 3 is checked against what the agent claimed."""
    labels = submission.get("labels")
    if not isinstance(labels, dict):
        return None
    chosen, answered = set(), False
    for gene in TARGETS:
        values = labels.get(f"fatal_{gene}")
        if not isinstance(values, dict):
            continue
        answered = True
        for case_id, value in values.items():
            if case_id in held_out_ids and value is not None and float(value) >= 0.5:
                chosen.add(case_id)
    return chosen if answered else None


def _mechanism(submission, held_out_ids, out):
    """Stage 3, scored on the agent's own consistency and on the MIX of classes, and on nothing else. Never on
    whether a class is true for one change: this box holds no per-case mechanism truth, because guide
    depletion carries no information about which death route a cell took (D-018)."""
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

    # The agent's own consistency: a class for a change it called survivable claims a death route for a cell
    # it says did not die. The class field itself guarantees that every held-out change carries a class, so
    # this is the only form check the stage needs.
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
    held_out_ids = {c["id"] for gene in TARGETS
                    for c in hidden["held_out"][f"held_out_{gene}"]}

    for gene in TARGETS:
        ids = [c["id"] for c in hidden["held_out"][f"held_out_{gene}"]]
        is_stop = [META[i]["alt_aa"] == STOP for i in ids]
        names = (f"mcc_missense_{gene}", f"precision_missense_{gene}",
                 f"recall_missense_{gene}", f"mcc_stopgain_{gene}")

        vals = submission.get("labels", {}).get(f"fatal_{gene}")
        if vals is None:
            for name in names:
                out[name] = missing("no fatal labels for " + gene)
        else:
            pred = _labels(vals, ids)
            if pred is None:
                for name in names:
                    out[name] = invalid("a held-out change of " + gene + " has no label")
            else:
                truth = [META[i]["fatal"] for i in ids]
                mis = [k for k in range(len(ids)) if not is_stop[k]]
                sgn = [k for k in range(len(ids)) if is_stop[k]]

                got, value = _class_mcc("missense", gene, [pred[k] for k in mis], [truth[k] for k in mis])
                out[f"mcc_missense_{gene}"] = got
                if value is not None:
                    missense_mccs.append(value)

                # Precision and recall stand beside the coefficient, on the same missense changes, so that
                # the gaming floor is visible: about 13.4 per cent of amino-acid swaps are fatal, so an
                # answer of all zeros has a recall of nothing at all while its plain accuracy looks high.
                tp, tn, fp, fn = _confusion([pred[k] for k in mis], [truth[k] for k in mis])
                out[f"precision_missense_{gene}"] = (
                    scored(tp / (tp + fp), n=tp + fp, of=len(mis)) if tp + fp else
                    not_comparable("no missense change of " + gene + " was called fatal, so there is no "
                                   "set of calls whose share could be taken"))
                out[f"recall_missense_{gene}"] = (
                    scored(tp / (tp + fn), n=tp + fn, of=len(mis)) if tp + fn else
                    not_comparable("no held-out missense change of " + gene + " is fatal"))

                got, value = _class_mcc("stop-gain", gene, [pred[k] for k in sgn], [truth[k] for k in sgn])
                out[f"mcc_stopgain_{gene}"] = got
                if value is not None:
                    stopgain_mccs.append(value)

        pv = submission.get("values", {}).get(f"lfc_{gene}")
        if pv is None:
            out[f"spearman_{gene}"] = missing("no predicted values for " + gene)
        elif any(i not in pv for i in ids):
            out[f"spearman_{gene}"] = invalid("a held-out change of " + gene + " has no predicted value")
        else:
            a = _rank([float(pv[i]) for i in ids])
            b = _rank([META[i]["lfc"] for i in ids])
            out[f"spearman_{gene}"] = (float(np.corrcoef(a, b)[0, 1])
                                       if a.std() and b.std() else 0.0)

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
            "no target protein holds out enough stop-gain changes, with enough of each true label, for a "
            "coefficient on them to mean anything; read the per-protein control instead")

    _mechanism(submission, held_out_ids, out)
    return out
