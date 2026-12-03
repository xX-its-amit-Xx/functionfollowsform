"""Should physics_verdict refuse to answer where AlphaFold is not confident? Measured on ffff-val only.

    python -P harness/plddt_gate.py

THE PROPOSAL, from D-118. physics_verdict is a structure-based method: it reasons about packing,
burial and backbone geometry. Across the three proteins the test box scores, the mean AlphaFold pLDDT
of the measurable positions is 42 to 60 - all below the 70 rule of thumb for usable structure, and
BRCA1 below the 50 that usually marks "very low". A base-editing screen tiles the WHOLE protein,
disordered linkers included, while a structure-based method only has purchase where structure is
confident. So the skill is answering in places it has no business answering.

A gate would make that explicit: abstain below some pLDDT, speak above it. The question this program
asks is whether that actually buys anything, and at what cost in coverage.

MEASURED ON THE VALIDATION BOX'S GENES ONLY - EEF2, NF1 and FBXO42, 346 measurable changes with both
boxes' held-out excluded. This is the loop's standing rule and it is not a formality here: a gate is a
tuning decision, a threshold chosen by looking at results, and choosing it on BRCA1, HNRNPU or MED12
would be fitting a parameter on the proteins we are graded on. The per-gene pLDDT figures in D-118 were
characterisation of the box and are not a threshold; this is.

HOW IT IS REPORTED, per D-093. A gate trades coverage for accuracy, so a correlation over the kept
changes alone is the flattering number and never the whole one. Every row gives what is kept, and the
sweep shows whether correlation rises faster than coverage falls - which is the only thing that would
justify the gate.
"""
import importlib.util
import json
import math
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VAL_GENES = ("EEF2", "NF1", "FBXO42")


def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def spearman(xs, ys):
    n = len(xs)
    if n < 8:
        return None
    def rank(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            a = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[o[k]] = a
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    sy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return 0.0 if sx == 0 or sy == 0 else sum((a - mx) * (b - my) for a, b in zip(rx, ry)) / (sx * sy)


def boot(pairs, n=10000, seed=17):
    # resamples raised to 10,000 on 2026-12-03 (D-161/D-163): measured on 146 points, the 95%
    # interval's LOWER endpoint moves 0.0278 between seeds at 300 and 0.0036 at 10,000, so the
    # three decimals these scripts printed were noise. Costs about two seconds per interval.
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
    ct = load("ct", "harness/continuous_target.py")
    sc = load("sc", "harness/score_skills_on_val.py")
    cases = ct.universe()
    ids = [i for i in cases if cases[i]["gene"] in VAL_GENES]
    changes = [{"gene": cases[i]["gene"], "position": cases[i]["position"],
                "ref_aa": cases[i].get("ref_aa"), "alt_aa": cases[i]["alt_aa"]} for i in ids]
    print(f"VALIDATION BOX GENES ONLY: {', '.join(VAL_GENES)} - {len(ids)} measurable changes, "
          f"both boxes' held-out excluded\n")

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
        y = cases[cid].get("target")
        flat = dict(sc.flat_numbers(res))
        pl = flat.get("inputs_used.plddt")
        if sev is None or y is None:
            continue
        rows.append((float(sev), float(y), (float(pl) if pl is not None else None),
                     cases[cid]["gene"]))
    have = [r for r in rows if r[2] is not None]
    print(f"{len(rows)} scored; {len(have)} carry a pLDDT "
          f"({100 * len(have) / max(1, len(rows)):.0f}%)")
    if have:
        pls = sorted(r[2] for r in have)
        print(f"pLDDT on these genes: min {pls[0]:.1f}, median {pls[len(pls) // 2]:.1f}, "
              f"max {pls[-1]:.1f}, mean {sum(pls) / len(pls):.1f}\n")

    base = [(a, b) for a, b, _, _ in rows]
    bv = spearman([a for a, _ in base], [b for _, b in base])
    blo, bhi = boot(base)
    hdr = f"{'gate':<24}{'kept':>7}{'coverage':>10}{'Spearman':>11}   95% interval"
    print(hdr)
    print("-" * (len(hdr) + 6))
    print(f"{'none (answer always)':<24}{len(base):>7}{'100%':>10}{bv:>+11.4f}   [{blo:+.4f}, {bhi:+.4f}]")
    best = None
    for thr in (30, 40, 50, 60, 70, 80, 90):
        kept = [(a, b) for a, b, p, _ in have if p >= thr]
        if len(kept) < 20:
            print(f"{'pLDDT >= ' + str(thr):<24}{len(kept):>7}"
                  f"{100 * len(kept) / len(rows):>9.0f}%   too few to report")
            continue
        v = spearman([a for a, _ in kept], [b for _, b in kept])
        lo, hi = boot(kept)
        flag = ""
        if v is not None and bv is not None and v > bv and lo > 0:
            flag = "  <-- better and clear of zero"
            if best is None or v > best[1]:
                best = (thr, v, len(kept))
        print(f"{'pLDDT >= ' + str(thr):<24}{len(kept):>7}{100 * len(kept) / len(rows):>9.0f}%"
              f"{v:>+11.4f}   [{lo:+.4f}, {hi:+.4f}]{flag}")
    print("-" * (len(hdr) + 6))
    if best:
        thr, v, n = best
        print(f"\nBest gate on this box: pLDDT >= {thr}, which keeps {n} of {len(rows)} changes "
              f"({100 * n / len(rows):.0f}%)")
        print(f"and lifts the correlation from {bv:+.4f} to {v:+.4f}.")
        print("That is a threshold chosen by looking at THIS table, so it is a fitted parameter and")
        print("must be declared as one. It has not been applied to the test box and should not be")
        print("until it has been checked on a set that did not choose it.")
    else:
        print("\nNO GATE BEAT ANSWERING ALWAYS on this box. The proposal from D-118 is not supported:")
        print("restricting to confident structure does not improve the ordering here, so the skill's")
        print("weakness is not simply that it speaks where structure is poor. Recorded as a negative.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
