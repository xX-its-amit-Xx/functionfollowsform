"""Read the per-contender serve logs left by harness/compare_tasks.py and build the task table.

BroadBox prints its results as `name with spaces: value` - "spearman HNRNPU: 0.3184" - and an earlier
parser demanded underscores, so it found nothing while the numbers were sitting in the log. Separated
from the runner so the table can be rebuilt without re-submitting anything.

"no score (not comparable: ...)" is kept as a reason, not discarded and not read as zero. A refusal to
score is information: it is the box saying the question cannot be answered on this answer.
"""
import glob
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# The gene names in a result are UPPERCASE - "mcc missense MED12" - so a lowercase-only name pattern
# silently dropped every per-protein result while the pooled ones parsed fine.
LINE = re.compile(r"^\s{1,4}([a-z][A-Za-z0-9 ]+?):\s+(.+?)\s*$", re.M)


def parse(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    out = {}
    for m in LINE.finditer(txt):
        name = m.group(1).strip().replace(" ", "_")
        val = m.group(2).strip()
        if val.startswith("no score"):
            why = re.search(r"\((?:not comparable: )?(.*)\)\s*$", val)
            out[name] = {"score": None, "why": (why.group(1) if why else val)[:160]}
        else:
            try:
                out[name] = {"score": float(val), "why": None}
            except ValueError:
                continue
    return out


def main():
    rows = {}
    for f in sorted(glob.glob(os.path.join(ROOT, "harness", "_serve_*.log"))):
        name = os.path.basename(f)[len("_serve_"):-len(".log")]
        got = parse(f)
        if got:
            rows[name] = got
    if not rows:
        raise SystemExit("no serve logs with results found")
    order = ["all_undetermined", "random_base_rate", "stopgain_rule", "physics_verdict",
             "vep_polyphen"]
    names = [c for c in order if c in rows] + [c for c in rows if c not in order]
    print("TASK 1 - is each held-out change fatal, tolerated or undetermined")
    print("  (the box ranks by mean_missense_mcc; a Matthews correlation of 0 is no better than "
          "chance)\n")
    t1 = ["mean_missense_mcc", "mcc_missense_BRCA1", "mcc_missense_HNRNPU", "mcc_missense_MED12",
          "precision_missense_BRCA1", "recall_missense_BRCA1", "decided_missense_BRCA1"]
    t2 = ["spearman_BRCA1", "spearman_HNRNPU", "spearman_MED12"]
    t3 = ["mechanism_consistency", "mechanism_class_mix", "share_unexplained",
          "mechanism_reasoning"]

    def show(keys, title, note=""):
        print(title)
        if note:
            print("  " + note)
        w = max(len(k) for k in keys) + 1
        hdr = f"  {'result':<{w}}" + "".join(f"{n[:17]:>19}" for n in names)
        print(hdr)
        print("  " + "-" * (len(hdr) - 2))
        for k in keys:
            cells = []
            for n in names:
                v = rows[n].get(k)
                if v is None:
                    cells.append(f"{'-':>19}")
                elif v["score"] is None:
                    cells.append(f"{'not comparable':>19}")
                else:
                    cells.append(f"{v['score']:>+19.4f}")
            print(f"  {k:<{w}}" + "".join(cells))
        print()

    show(t1, "")
    show(t2, "TASK 2 - predict the log2 fold change (rank correlation with the measured value)")
    show(t3, "TASK 3 - why is it fatal",
         "every contender answered `unexplained` throughout: no skill this project built emits a "
         "mechanism class")
    first = names[0]
    for k in t1 + t2 + t3:
        v = rows[first].get(k)
        if v and v["score"] is None and v["why"]:
            print(f"  why '{k}' is not comparable: {v['why']}")
            break
    json.dump(rows, open(os.path.join(ROOT, "harness", "compare_tasks_scores.json"), "w",
                         encoding="utf-8"), indent=1)
    print(f"\nwrote harness/compare_tasks_scores.json ({len(rows)} contenders)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
