# SYNTHETIC TEST DATA, NOT REAL. Skeleton scoring for the stage x tier design.
import json
import numpy as np
from broadbox import private_file, scored, invalid, missing

TIERS = ["easy", "medium", "hard"]
MIN_DIST = 10.0
with open(private_file("coords.json")) as f:
    COORDS = json.load(f)
with open(private_file("case_meta.json")) as f:
    META = json.load(f)
with open(private_file("papers.json")) as f:
    PAPERS = json.load(f)


def _dist(a, b):
    return float(np.linalg.norm(np.array(COORDS[a]) - np.array(COORDS[b])))


def evaluate(hidden, submission, context):
    out = {}
    held = hidden["held_out"]
    for t in TIERS:
        cases = held[f"held_out_{t}"]
        ids = [c["id"] for c in cases]
        truth = {c["id"]: float(np.mean(c["truth"]["lfc"] if "lfc" in c["truth"] else c["truth"])) for c in cases}
        # stage 1
        s1 = submission.get("lethal", {}).get(f"picks_{t}")
        if s1 is None:
            out[f"s1_precision_{t}"] = missing("no picks")
        else:
            res = [META[i]["residue"] for i in s1]
            bad = [(a, b) for k, a in enumerate(res) for b in res[k + 1:] if _dist(a, b) < MIN_DIST]
            if bad:
                out[f"s1_precision_{t}"] = invalid("picks closer than 10 angstrom")
            else:
                out[f"s1_precision_{t}"] = scored(sum(META[i]["lethal"] for i in s1) / len(s1), n=len(s1), of=len(s1))
        # stage 2
        s2 = submission.get("lfc", {}).get(f"lfc_{t}")
        if s2 is None:
            out[f"s2_spearman_{t}"] = missing("no values")
        else:
            a = np.array([s2[i] for i in ids]); b = np.array([truth[i] for i in ids])
            ra = a.argsort().argsort(); rb = b.argsort().argsort()
            out[f"s2_spearman_{t}"] = float(np.corrcoef(ra, rb)[0, 1])
        # stage 3
        s3 = submission.get("mechanism", {}).get("mechanisms")
        if s3 is None:
            out[f"s3_accuracy_{t}"] = missing("no mechanisms")
            out[f"s3_supported_{t}"] = missing("no mechanisms")
        else:
            ans = {r["case"]: r["mechanism"] for r in s3}
            graded = [i for i in ids if META[i]["mechanism"] is not None]
            hits = sum(ans.get(i) == META[i]["mechanism"] for i in graded)
            out[f"s3_accuracy_{t}"] = scored(hits / len(graded), n=len(graded), of=len(ids))
            rowby = {r["case"]: r for r in s3}
            def ok(i):
                r = rowby.get(i)
                if r is None or r["mechanism"] != META[i]["mechanism"]:
                    return False
                if r["mechanism"] == "unexplained":
                    return r["paper"] == "none" and r["tier"] == "none"
                p = PAPERS.get(r["paper"])
                return bool(p) and i in p["covers"] and p["class"] == r["mechanism"] and p["tier"] == r["tier"]
            out[f"s3_supported_{t}"] = scored(sum(ok(i) for i in graded) / len(graded), n=len(graded), of=len(ids))
    return out
