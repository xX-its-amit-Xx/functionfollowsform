"""Is the box telling its agent the truth about the two non-label cell lines?

proto6's price list says of `be_screen:<CELL LINE>`: "Two of those five lines, A375 and HA1E, are NOT
part of the label: buying them tells you about generality and nothing about the answer."

That is a claim about this data, and it is checkable. The label is defined on HAP1, MELJUSO and
OVCAR8. If a change's value in A375 or HA1E orders fatal above tolerated well, then buying a non-label
line tells an agent a great deal about the answer, the sentence above is false, and the box is
misleading the agent it is scoring.

It also matters for D-077, which closed the ensemble line and asked for a signal genuinely NEW -
uncorrelated with residue chemistry and evolutionary conservation. A cross-line value is exactly that:
it knows nothing about chemistry, it is purchasable, and no skill we have uses it.

Labels are the measurable ones an agent can buy. Both boxes' held-out changes are excluded upstream.
"""
import collections, importlib.util, json, math, os, random, statistics as st, sys, csv

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6")
LABEL_LINES = ("HAP1", "MELJUSO", "OVCAR8")
NON_LABEL = ("A375", "HA1E")

spec = importlib.util.spec_from_file_location("pt", os.path.join(ROOT, "harness",
                                                                 "power_test_skills.py"))
pt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pt)


def auroc(pairs):
    pos = [s for s, y in pairs if y]
    neg = [s for s, y in pairs if not y]
    if not pos or not neg:
        return float("nan")
    w = t = 0
    for a in pos:
        for b in neg:
            if a > b:
                w += 1
            elif a == b:
                t += 1
    return (w + 0.5 * t) / (len(pos) * len(neg))


def boot(pairs, n=10000, seed=31):
    # resamples raised to 10,000 on 2026-12-03 (D-161/D-163): measured on 146 points, the 95%
    # interval's LOWER endpoint moves 0.0278 between seeds at 300 and 0.0036 at 10,000, so the
    # three decimals these scripts printed were noise. Costs about two seconds per interval.
    r = random.Random(seed)
    out = []
    for _ in range(n):
        s = [pairs[r.randrange(len(pairs))] for _ in range(len(pairs))]
        a = auroc(s)
        if a == a:
            out.append(a)
    out.sort()
    return (out[int(0.025 * len(out))], out[int(0.975 * len(out)) - 1]) if out else (float("nan"),) * 2


def main():
    cases = pt.measurable_truth(all_genes=True)
    byline = collections.defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(BOX, "private", "lfc_by_line.csv"), encoding="utf-8")):
        byline[(r["gene"], int(r["position"]), r["alt_aa"])][r["cell_line"]] = float(r["lfc"])
    print(f"{len(cases)} measurable labelled missense changes; per-line values for "
          f"{len(byline)} changes\n")
    genes = sorted({c['gene'] for c in cases.values()})
    hdr = f"{'purchasable signal':<34} {'n':>5} {'AUROC':>7}  {'95% interval':>18}  within-gene median"
    print(hdr)
    print("-" * (len(hdr) + 8))
    arms = []
    for line in NON_LABEL:
        arms.append((f"be_screen:{line}  (NOT in the label)",
                     lambda c, line=line: -byline.get(c, {}).get(line)
                     if byline.get(c, {}).get(line) is not None else None))
    arms.append(("mean of A375 and HA1E",
                 lambda c: -st.fmean([v for v in (byline.get(c, {}).get(l) for l in NON_LABEL)
                                      if v is not None])
                 if any(byline.get(c, {}).get(l) is not None for l in NON_LABEL) else None))
    for line in LABEL_LINES:
        arms.append((f"be_screen:{line}  (IS in the label)",
                     lambda c, line=line: -byline.get(c, {}).get(line)
                     if byline.get(c, {}).get(line) is not None else None))
    for name, fn in arms:
        pairs, per = [], collections.defaultdict(list)
        for cid, c in cases.items():
            k = (c["gene"], c["position"], c["alt_aa"])
            v = fn(k)
            if v is None:
                continue
            y = c["outcome"] == 1
            pairs.append((v, y))
            per[c["gene"]].append((v, y))
        if len(pairs) < 40:
            print(f"{name:<34} {len(pairs):>5}   too few")
            continue
        a = auroc(pairs)
        lo, hi = boot(pairs)
        gs = sorted(x for x in (auroc(v) for g, v in per.items() if len(v) >= 20) if x == x)
        med = f"{gs[len(gs) // 2]:+.3f} over {len(gs)} genes" if gs else "-"
        print(f"{name:<34} {len(pairs):>5} {a:>+7.3f}  [{lo:+.3f}, {hi:+.3f}]  {med}")
    print("-" * (len(hdr) + 8))
    print("Severity is the NEGATED log fold change: more depletion means more damaging. Direction fixed")
    print("before measuring. For scale: physics_verdict reaches +0.572 and VEP PolyPhen +0.560, and")
    print("both of those are the best this project has. 0.500 is chance.")
    print("\nA label line scoring high is expected and proves nothing - it is part of the answer. The")
    print("question is ONLY what the two NON-label lines do, because the box tells the agent they say")
    print("nothing about the answer.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
