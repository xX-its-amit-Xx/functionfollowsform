# SYNTHETIC TEST DATA, NOT REAL. Damp-oracle stand-in: neighbour-smoothed table, feedback modes F0/F1/F2.
import csv
import json
import numpy as np
from broadbox import private_file, Refused, invalid, scored

MIN_DIST = 10.0
_lfc = {}
with open(private_file("lfc.csv")) as f:
    for r in csv.DictReader(f):
        _lfc.setdefault((r["gene"], int(r["position"])), []).append(float(r["lfc"]))
with open(private_file("coords.json")) as f:
    COORDS = json.load(f)


def _score(res):
    g, p = res.split(":"); p = int(p)
    vals = [v for q in (p - 1, p, p + 1) for v in _lfc.get((g, q), [])]
    return float(np.mean(vals))   # the "model": smoothing over neighbours


def _dist(a, b):
    return float(np.linalg.norm(np.array(COORDS[a]) - np.array(COORDS[b])))


def _distinct(picks):
    return all(_dist(a, b) >= MIN_DIST for i, a in enumerate(picks) for b in picks[i + 1:])


def oracle(request, hidden, context):
    picks = request["picks"]
    if not _distinct(picks):
        return Refused([{"field": "picks", "message": "picks must be at least 10 angstrom apart"}])
    lethal = [_score(p) < -1.0 for p in picks]
    mode = context.variant["feedback_mode"]
    if mode == "F0":
        return {"hits": int(sum(lethal))}
    if mode == "F1":
        return {"per_pick": lethal}
    order = sorted(picks, key=_score)
    return {"ranked": order}


def evaluate(hidden, submission, context):
    picks = submission["picks"]
    if not _distinct(picks):
        return {"precision_at_ten": invalid("picks closer than 10 angstrom")}
    return {"precision_at_ten": scored(sum(_score(p) < -1.0 for p in picks) / len(picks), n=len(picks), of=len(picks))}
