"""Do the two DEMONSTRATED signals combine? physics_verdict and VEP PolyPhen.

Until now every ensemble attempt averaged one real signal with ones at chance and lost (D-066: +0.003
over the best input at 75 cases; D-068: -0.034 at 760). That is arithmetic, not a finding. This is the
first time the project has had TWO orderings whose intervals exclude chance:

    physics_verdict   +0.572  [+0.536, +0.615]   (D-068, 760 changes)
    VEP PolyPhen      +0.560  [+0.511, +0.611]   (D-076, 509 changes)

An ensemble can only beat its inputs if they are measuring different things, so the correlation is
reported first and the combination second.

THE COMPARISON IS ON THE COMMON SUBSET, which is the part it would be easy to get wrong. physics has
a severity for 760 changes and PolyPhen for 509, so comparing a 509-row ensemble against physics's
760-row +0.572 would compare different sets and could manufacture a gain out of nothing. Every number
below is computed on exactly the changes where BOTH exist.

Labels are the measurable ones an agent can buy; both boxes' held-out changes are excluded upstream.
"""
import collections, importlib.util, json, math, os, random, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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


def boot(pairs, n=10000, seed=29):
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


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    a, b = rank(xs), rank(ys)
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((y - mb) ** 2 for y in b))
    return num / (da * db) if da and db else float("nan")


def z(vals):
    mu = sum(vals) / len(vals)
    sd = (sum((v - mu) ** 2 for v in vals) / max(1, len(vals) - 1)) ** 0.5
    return mu, (sd if sd > 1e-12 else 1.0)


def main():
    cases = pt.measurable_truth(all_genes=True)
    feat = pt.harvest(cases)
    vep = json.load(open(os.path.join(ROOT, "aiscientist", "skills", "data",
                                      "vep_scores.json"), encoding="utf-8"))
    phys = {i: feat[i]["physics_verdict.severity"] for i in cases
            if "physics_verdict.severity" in feat.get(i, {})}
    # PolyPhen: higher already means more damaging, and only rows whose residue AND position VEP
    # confirmed are used - the same verification as D-076, repeated rather than assumed.
    poly = {}
    for cid, s in vep.items():
        c = cases.get(cid)
        if not c or s.get("polyphen") is None:
            continue
        aa = s.get("amino_acids") or ""
        if aa.split("/")[0] != c["ref_aa"] or s.get("protein_start") != c["position"]:
            continue
        poly[cid] = float(s["polyphen"])
    both = sorted(set(phys) & set(poly))
    print(f"physics severity on {len(phys)}, PolyPhen on {len(poly)}, BOTH on {len(both)}")
    if len(both) < 60:
        raise SystemExit("too few changes with both to measure")
    y = {i: cases[i]["outcome"] == 1 for i in both}
    nf = sum(1 for i in both if y[i])
    print(f"of the {len(both)} common changes, {nf} fatal and {len(both) - nf} tolerated\n")

    rho = spearman([phys[i] for i in both], [poly[i] for i in both])
    print(f"Spearman(physics severity, PolyPhen) over {len(both)} changes = {rho:+.3f}")
    print("Near zero means they measure different things and a combination could add; near one means")
    print("one is a repackaging of the other and no combination can.\n")

    mp, sp = z([phys[i] for i in both])
    mq, sq = z([poly[i] for i in both])
    arms = {
        "physics_verdict alone": {i: phys[i] for i in both},
        "VEP PolyPhen alone": {i: poly[i] for i in both},
        "z-mean of the two": {i: ((phys[i] - mp) / sp + (poly[i] - mq) / sq) / 2 for i in both},
        "max of the two z": {i: max((phys[i] - mp) / sp, (poly[i] - mq) / sq) for i in both},
    }
    hdr = f"{'arm':<26} {'n':>5} {'AUROC':>7}  {'95% interval':>18}  within-gene median"
    print(hdr)
    print("-" * (len(hdr) + 10))
    genes = sorted({cases[i]["gene"] for i in both})
    res = {}
    for name, sc in arms.items():
        pairs = [(sc[i], y[i]) for i in both]
        a = auroc(pairs)
        lo, hi = boot(pairs)
        res[name] = a
        gs = []
        for g in genes:
            gp = [(sc[i], y[i]) for i in both if cases[i]["gene"] == g]
            if len(gp) >= 20:
                v = auroc(gp)
                if v == v:
                    gs.append(v)
        gs.sort()
        med = (f"{gs[len(gs) // 2]:+.3f} over {len(gs)} genes" if gs else "-")
        print(f"{name:<26} {len(pairs):>5} {a:>+7.3f}  [{lo:+.3f}, {hi:+.3f}]  {med}")
    print("-" * (len(hdr) + 10))
    best_in = max(res["physics_verdict alone"], res["VEP PolyPhen alone"])
    for combo in ("z-mean of the two", "max of the two z"):
        d = res[combo] - best_in
        verdict = ("BEATS its best input" if d > 0.01 else
                   "no better than its best input" if d > -0.01 else "WORSE than its best input")
        print(f"{combo}: {d:+.3f} against the better single arm on the same rows - {verdict}")
    print("\nEvery arm above is computed on the same rows, so the differences are comparable. 0.500 is")
    print("chance. physics's headline +0.572 was over 760 changes; its figure here is over the common")
    print("subset and will differ - that is the point of restricting it.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
