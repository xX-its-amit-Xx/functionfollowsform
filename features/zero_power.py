#!/usr/bin/env python
"""A categorical zero only excludes a gene if there were enough measurements to have
seen a non-zero. Most of ours were not.

ffff-cases's refinement (their D-212) is a real improvement on both our gates: only
a CATEGORICAL ZERO of fatal replicate pairs can exclude a gene, because no setting
of an arbitrary constant rescues a zero, whereas a count of 1-3 is at the mercy of
whatever threshold someone picked. That survives the two-senses-of-decidable test
where our gates did not.

BUT A ZERO NEEDS POWER TOO, and this is quantifiable rather than a judgement call.
Zero fatal pairs arises two ways:

  (a) MANY replicate pairs, none fatal - genuine evidence of no lethality signal;
  (b) two or three replicate pairs, none fatal - evidence of nothing, because with
      a per-pair fatal rate near 12% you would see zero by chance most of the time.

Those are "measured, no signal" and "not measured". Only (a) excludes. With n pairs
and per-pair fatal probability p, the chance of observing zero is (1-p)^n, so every
zero carries a p-value and the ones indistinguishable from chance are not
exclusions.

AND THE AGGREGATION MATTERS, which I got wrong first. Taking each gene's
best-SAMPLED cell line (most pairs) is wrong for a lethality question: a gene can be
essential in one line and tolerated in another (D-016), so the line with the most
measurements is not the line where lethality would show. MED12 has 52 pairs and only
3 fatal in its best-sampled line, yet 10 fatal in another. The correct rule for "can
this gene support task 1 at all" is therefore: it can, if ANY line shows fatal
pairs; and it is excludable only if EVERY adequately-sampled line shows zero.

Usage:  python features/zero_power.py
Writes: features/zero_power.json, features/zero_power.md
"""
import csv
import json
import math
import os
import random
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

    per_gl = defaultdict(lambda: [0, 0])     # (gene, editor, line) -> [pairs, fatal]
    for k, v in obs.items():
        ids = [g for g, _ in v]
        if len(v) < 2 or len(set(ids)) < len(ids):
            continue
        cut = thr.get((k[4], k[5]), {}).get("threshold_lfc")
        if cut is None:
            continue
        g1, g2 = rng.sample(v, 2)
        e = per_gl[(k[0], k[4], k[5])]
        e[0] += 1
        if g1[1] < cut or g2[1] < cut:
            e[1] += 1

    tot_n = sum(n for n, _f in per_gl.values())
    tot_f = sum(f for _n, f in per_gl.values())
    p = tot_f / tot_n
    n_needed = math.ceil(math.log(ALPHA) / math.log(1 - p))

    by_gene = defaultdict(list)
    for (g, ed, cl), (n, nf) in per_gl.items():
        by_gene[g].append({"line": f"{ed}/{cl}", "pairs": n, "fatal": nf,
                           "p_zero_given_n": round((1 - p) ** n, 4) if nf == 0 else None})

    out = {"_meta": {
        "per_pair_fatal_rate": round(p, 4),
        "pairs_needed_for_a_zero_to_be_significant": n_needed,
        "alpha": ALPHA,
        "rule": "a gene can support task 1 if ANY cell line shows fatal replicate "
                "pairs; it is excludable only if EVERY line shows zero AND at least "
                "one line has enough pairs for a zero to be significant",
        "aggregation_note": "taking the best-SAMPLED line is wrong for a lethality "
                            "question - a gene essential in one line is tolerated in "
                            "another (D-016). MED12 has 52 pairs and 3 fatal in its "
                            "best-sampled line but 10 fatal in another.",
        "seed": SEED,
    }, "per_gene": {}}

    capable, excludable, undetermined = [], [], []
    for g, lines in sorted(by_gene.items()):
        max_fatal = max(l["fatal"] for l in lines)
        max_pairs = max(l["pairs"] for l in lines)
        all_zero = max_fatal == 0
        powered = max_pairs >= n_needed
        if max_fatal > 0:
            verdict = "task-1-capable in at least one line"
            capable.append(g)
        elif all_zero and powered:
            verdict = "EXCLUDABLE - measured enough, no signal in any line"
            excludable.append(g)
        else:
            verdict = "undetermined - not measured enough for a zero to mean anything"
            undetermined.append(g)
        out["per_gene"][g] = {
            "max_fatal_pairs_any_line": max_fatal,
            "max_pairs_any_line": max_pairs,
            "p_zero_if_all_zero": (round((1 - p) ** max_pairs, 4) if all_zero else None),
            "verdict": verdict, "lines": sorted(lines, key=lambda l: -l["pairs"]),
        }

    out["_summary"] = {
        "task_1_capable_any_line": capable,
        "defensibly_excludable": excludable,
        "undetermined": undetermined,
        "n_capable": len(capable), "n_excludable": len(excludable),
        "n_undetermined": len(undetermined),
    }
    with open(os.path.join(HERE, "zero_power.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    s = out["_summary"]
    L = ["# A categorical zero only excludes if there were enough measurements to see a non-zero", "",
         "ffff-cases's refinement (their D-212) improves on both our gates: **only a categorical zero of",
         "fatal replicate pairs can exclude a gene**, because no setting of an arbitrary constant rescues a",
         "zero, whereas a count of 1-3 is at the mercy of whatever threshold someone picked. That survives",
         "the two-senses-of-decidable test where our gates did not.", "",
         "**But a zero needs power too, and that is quantifiable.** Zero fatal pairs arises two ways:", "",
         "- **many** replicate pairs, none fatal → genuine evidence of no lethality signal;",
         "- **two or three** pairs, none fatal → evidence of nothing, since with a per-pair fatal rate of",
         f"  **{p:.1%}** you would see zero by chance most of the time.", "",
         "Those are *measured, no signal* and *not measured*. Only the first excludes. With n pairs and",
         "per-pair fatal probability p the chance of seeing zero is (1−p)ⁿ, so every zero carries a p-value:",
         "", f"**A zero needs n ≥ {n_needed} replicate pairs to be significant at {ALPHA}.**", "",
         "## And the aggregation matters — I got this wrong first", "",
         "Taking each gene's best-*sampled* line (most pairs) is wrong for a lethality question. A gene can",
         "be essential in one cell line and tolerated in another (D-016), so the line with the most",
         "measurements is not where lethality would show. **MED12 has 52 pairs and only 3 fatal in its",
         "best-sampled line, but 10 fatal in another.** The correct rule: a gene can support task 1 if **any**",
         "line shows fatal pairs, and is excludable only if **every** line shows zero and at least one is",
         "adequately sampled.", "",
         "## Result", "",
         f"- **Task-1-capable in at least one line: {s['n_capable']}** — {', '.join(s['task_1_capable_any_line'])}",
         f"- **Defensibly excludable: {s['n_excludable']}** — {', '.join(s['defensibly_excludable']) or 'NONE'}",
         f"- **Undetermined: {s['n_undetermined']}** — {', '.join(s['undetermined'])}", "",
         "## Genes with zero fatal pairs in every line", "",
         "| gene | max pairs in any line | P(zero \\| n, p) | verdict |", "|---|---|---|---|"]
    for g, v in sorted(out["per_gene"].items(), key=lambda kv: -(kv[1]["max_pairs_any_line"])):
        if v["max_fatal_pairs_any_line"] == 0:
            L.append(f"| {g} | {v['max_pairs_any_line']} | {v['p_zero_if_all_zero']} | "
                     f"{v['verdict']} |")
    L.append("")
    with open(os.path.join(HERE, "zero_power.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print(json.dumps(s, indent=1))
    print(f"\nper-pair fatal rate {p:.4f}; a zero needs n >= {n_needed}")


if __name__ == "__main__":
    main()
