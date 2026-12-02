"""Does physics_verdict's effect survive removing the test box's own target proteins?

    python -P harness/test_gene_leakage.py

THE QUESTION, and why it is not already answered. `harness/continuous_target.py` produced the figure
this project reports - Spearman +0.076 for physics_verdict over 2,885 measurable missense changes - and
it excludes both boxes' HELD-OUT CHANGES in code. That closes the obvious leak: no answer the box is
scoring was used to measure the skill.

It does not close a second one. Those 2,885 changes still include every MEASURABLE change in BRCA1,
HNRNPU and MED12 - the three proteins the test box holds its answers in. Those changes are public and
an agent may buy them, so using them is not reading the answer key. But the loop's standing instruction
is "never tune a skill against the test box", and a skill kept because it scored well on BRCA1's
measurable residues is a skill selected on BRCA1's fold, its burial pattern and its domain structure -
the very things that will decide its held-out residues. The leak is at the level of the GENE, and a
change-level exclusion cannot see it.

THE TEST. Compute the same correlation twice: over everything, and over everything with the three
target proteins dropped. If the effect holds, the reported number is clean and this entry says so. If it
collapses, the number was partly reading proteins the box will score us on, and it has to be restated.

Reported with the denominator both times, because an effect measured on a smaller set has a wider
interval and that is not the same as an effect that disappeared.
"""
import importlib.util
import math
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEST_TARGETS = ("BRCA1", "HNRNPU", "MED12")


def spearman(xs, ys):
    n = len(xs)
    if n < 8:
        return None
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    sy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if sx == 0 or sy == 0:
        return 0.0
    return sum((a - mx) * (b - my) for a, b in zip(rx, ry)) / (sx * sy)


def boot(pairs, n=400, seed=5):
    r = random.Random(seed)
    out = []
    for _ in range(n):
        s = [pairs[r.randrange(len(pairs))] for _ in range(len(pairs))]
        v = spearman([a for a, _ in s], [b for _, b in s])
        if v is not None and v == v:
            out.append(v)
    out.sort()
    return (out[int(0.025 * len(out))], out[int(0.975 * len(out)) - 1]) if out else (float("nan"),) * 2


def main():
    spec = importlib.util.spec_from_file_location(
        "ct", os.path.join(ROOT, "harness", "continuous_target.py"))
    ct = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ct)

    cases = ct.universe()      # its own name for the measurable set, both boxes' held-out excluded
    if not cases:
        raise SystemExit("could not obtain the change set from continuous_target.py; "
                         "inspect its public functions and pass the right one.")

    sc_spec = importlib.util.spec_from_file_location(
        "sc", os.path.join(ROOT, "harness", "score_skills_on_val.py"))
    sc = importlib.util.module_from_spec(sc_spec)
    sc_spec.loader.exec_module(sc)

    ids = list(cases)
    changes = [{"gene": cases[i]["gene"], "position": cases[i]["position"],
                "ref_aa": cases[i].get("ref_aa"), "alt_aa": cases[i]["alt_aa"]} for i in ids]
    mod = sc.load(os.path.join(sc.SKILLS, sc.ADAPTERS["physics_verdict"]))
    got = None
    for _label, fn in sc.as_call(mod):
        r = fn(changes)
        if isinstance(r, list) and len(r) == len(changes) and not all(sc.is_error(x) for x in r):
            got = r
            break
    if got is None:
        raise SystemExit("physics_verdict returned nothing usable")

    rows = []
    for cid, res in zip(ids, got):
        sev = sc.number_of(res)
        y = cases[cid].get("target")   # negated lfc: higher = more damaging, same sense as severity
        if sev is None or y is None:
            continue
        rows.append((cases[cid]["gene"], float(sev), float(y)))

    allr = [(s, y) for _, s, y in rows]
    outr = [(s, y) for g, s, y in rows if g not in TEST_TARGETS]
    inr = [(s, y) for g, s, y in rows if g in TEST_TARGETS]

    print(f"usable changes with a severity and a measured value: {len(rows)}")
    print(f"  in the test box's target proteins (BRCA1, HNRNPU, MED12): {len(inr)}")
    print(f"  everywhere else:                                          {len(outr)}\n")

    hdr = f"{'set':<42}{'n':>7}{'Spearman':>11}   95% interval"
    print(hdr)
    print("-" * (len(hdr) + 6))
    for name, pairs in (("all measurable changes (as reported)", allr),
                        ("TEST TARGET PROTEINS ONLY", inr),
                        ("test target proteins REMOVED", outr)):
        if len(pairs) < 8:
            print(f"{name:<42}{len(pairs):>7}   too few")
            continue
        v = spearman([a for a, _ in pairs], [b for _, b in pairs])
        lo, hi = boot(pairs)
        print(f"{name:<42}{len(pairs):>7}{v:>+11.4f}   [{lo:+.4f}, {hi:+.4f}]")
    print("-" * (len(hdr) + 6))
    print("\nRead the intervals, not just the point estimates: a smaller set widens the interval, which")
    print("is not the same thing as an effect disappearing. The question is whether the interval with")
    print("the target proteins removed still excludes zero.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
