"""Does the helix-interior geometry add anything the substitution-type indicator does not?
Usage: python -P q3_discriminate.py <rowcsv> <outjson>
"""
import csv, json, sys
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import matthews_corrcoef

rows = list(csv.DictReader(open(sys.argv[1], newline="", encoding="utf-8")))
tf = lambda v: v == "True"


def fl(v, d=None):
    try:
        return float(v)
    except Exception:
        return d


def mcc_cv(sub, cols):
    y = np.array([1 if tf(r["fatal"]) else 0 for r in sub])
    g = np.array([r["gene"] for r in sub])
    X = np.array([[c(r) for c in cols] for r in sub], dtype=float)
    pred = np.zeros(len(sub))
    for tr, te in GroupKFold(n_splits=5).split(X, y, g):
        if y[tr].sum() in (0, len(tr)):
            continue
        m = LogisticRegression(max_iter=2000).fit(X[tr], y[tr])
        pred[te] = m.predict_proba(X[te])[:, 1]
    k = int(y.sum()); call = np.zeros(len(sub), int)
    call[np.argsort(-pred)[:k]] = 1
    return round(float(matthews_corrcoef(y, call)), 4)


BB = lambda r: fl(r["buried_bulk_baseline"], 0.0)
RSA = lambda r: fl(r["rsa"], 0.5)
VD = lambda r: fl(r["volume_delta_A3"], 0.0)
IS_M = lambda r: 1.0 if r["ref_aa"] == "M" else 0.0
INTRO = lambda r: 1.0 if tf(r["beta_branch_introduced"]) else 0.0
RULE = lambda r: 1.0 if (tf(r["beta_branch_introduced"]) and tf(r["exp_helix_element"])
                         and (fl(r["exp_helix_min_end_distance"], -1) or -1) >= 2
                         and (fl(r["exp_helix_length"], 0) or 0) >= 6) else 0.0
HELIXINT = lambda r: 1.0 if (tf(r["exp_helix_element"])
                             and (fl(r["exp_helix_min_end_distance"], -1) or -1) >= 2) else 0.0

out = {}
for popname, sel in (("all missense", lambda r: True),
                     ("alt=I rows", lambda r: r["alt_aa"] == "I")):
    sub = [r for r in rows if sel(r)]
    base = [BB, RSA, VD]
    out[popname] = {
        "n": len(sub), "n_fatal": sum(1 for r in sub if tf(r["fatal"])),
        "base (buried_bulk+rsa+dvol)": mcc_cv(sub, base),
        "base + ref_is_M indicator (NO geometry)": mcc_cv(sub, base + [IS_M]),
        "base + branch_introduced indicator (NO geometry)": mcc_cv(sub, base + [INTRO]),
        "base + exp_helix_interior indicator alone": mcc_cv(sub, base + [HELIXINT]),
        "base + FULL branch rule (geometry gated)": mcc_cv(sub, base + [RULE]),
        "base + ref_is_M + exp_helix_interior (both, no interaction)":
            mcc_cv(sub, base + [IS_M, HELIXINT]),
    }
json.dump(out, open(sys.argv[2], "w"), indent=1)
print(json.dumps(out, indent=1))
