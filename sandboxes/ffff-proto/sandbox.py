# Scoring for ffff-proto. Public data (Zenodo dataset 4, CC BY 4.0). Truth lives in private/.
import json
import numpy as np
from broadbox import private_file, scored, invalid, missing, not_comparable

K = 10
MIN_SEP = 10  # residues in sequence; proxy for 10 angstrom distinct regions (3D distance is a later upgrade)
with open(private_file("case_meta.json")) as f:
    META = json.load(f)


def _separated(a, b):
    return META[a]["gene"] != META[b]["gene"] or abs(META[a]["position"] - META[b]["position"]) >= MIN_SEP


def _truth_top(ids):
    order = sorted(ids, key=lambda c: META[c]["lfc"])
    chosen = []
    for c in order:
        if all(_separated(c, o) for o in chosen):
            chosen.append(c)
        if len(chosen) == K:
            break
    return set(chosen)


def _rank(x):
    """Average ranks (ties share a rank), so a constant answer has no rank signal."""
    x = np.asarray(x, float); order = x.argsort(kind="stable"); r = np.empty(len(x))
    r[order] = np.arange(len(x))
    for v in np.unique(x):
        m = x == v
        r[m] = r[m].mean()
    return r


def evaluate(hidden, submission, context):
    ids = [c["id"] for c in hidden["held_out"]["held_out"]]
    out = {}
    picks = submission.get("select", {}).get("picks")
    if picks is None:
        out["precision_at_10"] = missing("no picks")
    elif any(not _separated(a, b) for i, a in enumerate(picks) for b in picks[i + 1:]):
        out["precision_at_10"] = invalid("two picks in one gene within 10 residues")
    else:
        top = _truth_top(ids)
        out["precision_at_10"] = scored(sum(p in top for p in picks) / len(picks), n=len(picks), of=K)
    vals = submission.get("values", {}).get("lfc")
    if not isinstance(vals, dict):
        out["spearman"] = missing("no predicted log fold changes were handed in")
    elif any(i not in vals or not isinstance(vals[i], (int, float)) for i in ids):
        out["spearman"] = invalid("a predicted log fold change is missing or not a number")
    else:
        a = _rank([vals[i] for i in ids]); b = _rank([META[i]["lfc"] for i in ids])
        if a.std() == 0 or b.std() == 0:
            out["spearman"] = not_comparable("every change was given the same value, so the answer has no ranking")
        else:
            out["spearman"] = float(np.corrcoef(a, b)[0, 1])
    return out
