"""Score the same skill three ways, because an abstention has to be counted somehow.

    python -P harness/abstention_conventions.py

WHY. physics_verdict DECLINES to call exactly half of the 760 labelled measurable changes - 380 of
760, measured. Every binary number this project has reported for it was computed on the changes it
DID call, which is one of three defensible conventions and the most flattering of them. The choice
governs half the data and has never been stated, let alone justified.

  drop      score only the changes the skill called. The CEILING: it asks "when it speaks, is it
            right", and an abstention costs nothing. This is what DECISIONS.md D-065 reported.
  forfeit   an abstention counts as a wrong answer. The FLOOR: it asks "did you answer the question",
            and a skill that declines everything scores as badly as one that is always wrong.
  fill      the abstained rows stay in the denominator and are filled with the zero-cost fallback the
            box actually offers - the majority label, which needs no experiment and no credit. The
            REALISTIC number, because an agent must hand in an answer for every held-out change: the
            box's stage 1 has no abstention from answering, only `undetermined` as a third label.

The emperor's report ranked choosing and freezing one of these third of five priorities, with a
reason worth repeating: the test box is touched once, and afterwards the convention cannot be
re-chosen without burning the box. So it is better settled now, on the validation side, than argued
about after a scored run.

Labels are the measurable ones an agent can buy; both boxes' held-out sets are excluded upstream.
"""
import collections
import importlib.util
import json
import math
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def mcc(tp, tn, fp, fn):
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / d if d > 0 else float("nan")


def score(pairs):
    tp = sum(1 for p, y in pairs if p == 1 and y)
    fp = sum(1 for p, y in pairs if p == 1 and not y)
    fn = sum(1 for p, y in pairs if p == 0 and y)
    tn = sum(1 for p, y in pairs if p == 0 and not y)
    return mcc(tp, tn, fp, fn), tp, fp, fn, tn


def boot(pairs, n=10000, seed=61):
    # resamples raised to 10,000 on 2026-12-03 (D-161/D-163): measured on 146 points, the 95%
    # interval's LOWER endpoint moves 0.0278 between seeds at 300 and 0.0036 at 10,000, so the
    # three decimals these scripts printed were noise. Costs about two seconds per interval.
    r = random.Random(seed)
    out = []
    for _ in range(n):
        s = [pairs[r.randrange(len(pairs))] for _ in range(len(pairs))]
        v = score(s)[0]
        if v == v:
            out.append(v)
    out.sort()
    return (out[int(0.025 * len(out))], out[int(0.975 * len(out)) - 1]) if out else (float("nan"),) * 2


def main():
    s = importlib.util.spec_from_file_location("sc", os.path.join(ROOT, "harness",
                                                                  "score_skills_on_val.py"))
    sc = importlib.util.module_from_spec(s)
    s.loader.exec_module(sc)
    s2 = importlib.util.spec_from_file_location("pt", os.path.join(ROOT, "harness",
                                                                   "power_test_skills.py"))
    pt = importlib.util.module_from_spec(s2)
    s2.loader.exec_module(pt)
    cases = pt.measurable_truth(all_genes=True)
    ids = list(cases)
    changes = [{"gene": cases[i]["gene"], "position": cases[i]["position"],
                "ref_aa": cases[i]["ref_aa"], "alt_aa": cases[i]["alt_aa"]} for i in ids]
    mod = sc.load(os.path.join(sc.SKILLS, sc.ADAPTERS["physics_verdict"]))
    got = None
    for _label, fn in sc.as_call(mod):
        r = fn(changes)
        if isinstance(r, list) and len(r) == len(changes) and not all(sc.is_error(x) for x in r):
            got = r
            break
    if got is None:
        raise SystemExit("physics_verdict answered nothing")
    called, truth = {}, {i: cases[i]["outcome"] == 1 for i in ids}
    for i, res in zip(ids, got):
        v = sc.verdict_of(res)
        if v is not None:
            called[i] = v
    nf = sum(1 for i in ids if truth[i])
    majority = 0 if (len(ids) - nf) >= nf else 1
    print(f"{len(ids)} labelled measurable changes: {nf} fatal, {len(ids) - nf} tolerated")
    print(f"physics_verdict commits on {len(called)} ({100 * len(called) / len(ids):.1f}%) and "
          f"declines on {len(ids) - len(called)}")
    print(f"the zero-cost fallback is the majority label, which here is "
          f"{'tolerated' if majority == 0 else 'fatal'}\n")

    arms = {
        "drop (only what it called)": [(called[i], truth[i]) for i in called],
        "forfeit (abstention = wrong)": [(called.get(i, 1 - int(truth[i])), truth[i]) for i in ids],
        "fill (abstention = majority)": [(called.get(i, majority), truth[i]) for i in ids],
    }
    hdr = f"{'convention':<32} {'n':>5} {'MCC':>8}  {'95% interval':>18}   tp/fp/fn/tn"
    print(hdr)
    print("-" * (len(hdr) + 4))
    res = {}
    for name, pairs in arms.items():
        m, tp, fp, fn, tn = score(pairs)
        lo, hi = boot(pairs)
        res[name] = m
        ms = f"{m:>+8.4f}" if m == m else f"{'undefined':>8}"
        print(f"{name:<32} {len(pairs):>5} {ms}  [{lo:+.4f}, {hi:+.4f}]   {tp}/{fp}/{fn}/{tn}")
    print("-" * (len(hdr) + 4))
    d = res["drop (only what it called)"]
    f = res["fill (abstention = majority)"]
    if d == d and f == f:
        print(f"\ndrop minus fill = {d - f:+.4f}. That gap is the price of counting the half it")
        print("declined, and it is the number nobody had computed.")
    print("\nWHICH TO FREEZE: `fill`. The box's stage 1 does not let an agent decline - it must hand in")
    print("a label for every held-out change, with `undetermined` available as a third LABEL rather")
    print("than as a refusal to answer. So `fill` is the only convention that scores what the box")
    print("actually asks for. `drop` measures a different and easier question, and `forfeit` punishes")
    print("an abstention more harshly than the box does.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
