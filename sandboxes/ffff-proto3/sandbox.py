# Scoring for ffff-proto3. Public data (Zenodo dataset 4, CC BY 4.0). The truths live in private/.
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


def evaluate(hidden, submission, context):
    out = {}
    missense_mccs, stopgain_mccs = [], []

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
    return out
