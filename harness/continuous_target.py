"""Re-measure every signal against a target with NO constructed gap.

WHY. D-078 found that the labelled set used throughout this project holds its two classes apart by
construction: `fatal` needs pooled log fold change below -0.8547, `tolerated` needs it at or above
-0.31 AND at least two guides, so the classes are separated by 0.5457 log units with nothing in
between, and 18.4% of measurable changes sit in the excluded middle. Any readout correlated with
pooled depletion separates two groups half a log unit apart almost perfectly - which is why a cell
line outside the label scored AUROC +0.989 while the best thing we built scored +0.572. Those two
numbers are not on the same task.

So this drops the labels entirely and correlates each signal with the CONTINUOUS pooled value over
every measurable missense change: 2,885 instead of 760, no threshold, no gap, nothing excluded for
being ambiguous. Spearman rather than AUROC, because the target is now a number.

It is also the box's stage-2 task (predict the log fold change), so it is a fairer picture of what a
signal would be worth inside the box than any figure in this project so far.

WITHIN-GENE IS REPORTED BESIDE POOLED, because a signal can correlate with the pooled value purely by
knowing which proteins deplete - the gene effect D-038 warned about. A signal whose within-gene
correlation collapses towards zero is reading the gene, not the residue.

Direction is fixed in advance: severity means "more damaging", depletion is negative, so the target is
the NEGATED log fold change and a positive correlation is the expected sign for a working signal.
Both boxes' held-out changes are excluded.
"""
import collections, csv, importlib.util, json, math, os, random, statistics as st, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6", "private")
CACHE = os.path.join(ROOT, "aiscientist", "skills", "data", "continuous_features.json")

spec = importlib.util.spec_from_file_location("sc", os.path.join(ROOT, "harness",
                                                                 "score_skills_on_val.py"))
sc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sc)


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


def boot_sp(xs, ys, n=10000, seed=37):
    r = random.Random(seed)
    out = []
    for _ in range(n):
        idx = [r.randrange(len(xs)) for _ in range(len(xs))]
        v = spearman([xs[i] for i in idx], [ys[i] for i in idx])
        if v == v:
            out.append(v)
    out.sort()
    return (out[int(0.025 * len(out))], out[int(0.975 * len(out)) - 1]) if out else (float("nan"),) * 2


def universe():
    held = set()
    for b in ("ffff-proto6", "ffff-val"):
        p = os.path.join(ROOT, "starter", "sandboxes", b, "private", "case_meta.json")
        if os.path.isfile(p):
            m = json.load(open(p, encoding="utf-8"))
            held |= {(c["gene"], str(c["position"]), c["alt_aa"]) for c in m["cases"].values()}
    out = {}
    for r in csv.DictReader(open(os.path.join(BOX, "lfc.csv"), encoding="utf-8")):
        if r["alt_aa"] == "*" or (r["gene"], r["position"], r["alt_aa"]) in held:
            continue
        out[f'{r["gene"]}_{r["ref_aa"]}{r["position"]}{r["alt_aa"]}'] = {
            "gene": r["gene"], "position": int(r["position"]), "ref_aa": r["ref_aa"],
            "alt_aa": r["alt_aa"], "target": -float(r["lfc"])}   # negated: higher = more damaging
    return out


def harvest(cases):
    if os.path.isfile(CACHE):
        got = json.load(open(CACHE, encoding="utf-8"))
        if set(got.get("ids") or ()) == set(cases):
            print(f"features: reusing {CACHE}")
            return got["feat"]
    ids = list(cases)
    changes = [{"gene": cases[i]["gene"], "position": cases[i]["position"],
                "ref_aa": cases[i]["ref_aa"], "alt_aa": cases[i]["alt_aa"]} for i in ids]
    feat = {i: {} for i in ids}
    for name in ("physics_verdict", "evo_substitution_prior", "evo_witness"):
        rel = sc.ADAPTERS[name]
        path = os.path.join(sc.SKILLS, rel)
        if not os.path.isfile(path):
            path = os.path.join(sc.SKILLS, "adapters", os.path.basename(rel))
        try:
            mod = sc.load(path)
        except Exception as e:
            print(f"  {name}: import failed ({type(e).__name__})")
            continue
        best = None
        for label, fn in sc.as_call(mod):
            got = fn(changes)
            if not isinstance(got, list) or len(got) != len(changes):
                continue
            if all(sc.is_error(r) for r in got):
                continue
            n = sum(1 for r in got if sc.number_of(r) is not None)
            if best is None or n > best[0]:
                best = (n, got, label)
            if n == len(changes):
                break
        if not best:
            print(f"  {name}: no convention answered")
            continue
        # HONOUR THE SKILL'S OWN ABSTENTION (D-119). `number_of` returns a severity for a result
        # whose verdict is UNDETERMINED just as readily as for one the skill committed to, and every
        # continuous number this project reported before 2026-12-02 correlated the two together -
        # scoring a skill's declining as though it were a prediction. `committed_number_of` is
        # `number_of` with that check in front of it. The declined count is printed because a
        # correlation over the changes a skill chose to answer is a different quantity from one over
        # every change it was shown, and D-093 settled that both get stated, never one silently.
        # Keep BOTH readings, because declining a verdict is not declining a ranking and the two
        # skills that abstain most do it for opposite reasons - see committed_number_of's docstring.
        # `<name>` is every number the skill produced; `<name> [committed]` is only where it stood
        # behind the answer. Reporting one without the other misstates one skill or the other.
        declined = 0
        for i, res in zip(ids, best[1]):
            raw = sc.number_of(res)
            if raw is not None:
                feat[i][name] = raw
            com = sc.committed_number_of(res)
            if com is not None:
                feat[i][name + " [committed]"] = com
            elif raw is not None:
                declined += 1
        kept = sum(1 for i in ids if name in feat.get(i, {}))
        print(f"  {name}: a number on {kept}/{len(ids)} via {best[2]}"
              f"{f'; declined the verdict on {declined} of them' if declined else ''}")
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    json.dump({"ids": ids, "feat": feat}, open(CACHE, "w", encoding="utf-8"))
    return feat


def main():
    cases = universe()
    print(f"{len(cases)} measurable missense changes, no label filtering, no excluded middle")
    print("target: the NEGATED pooled log fold change, so a positive correlation is the working sign\n")
    feat = harvest(cases)
    # the two cell lines outside the label, as the reference point that shows what the gap was doing
    byline = collections.defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(BOX, "lfc_by_line.csv"), encoding="utf-8")):
        byline[(r["gene"], int(r["position"]), r["alt_aa"])][r["cell_line"]] = float(r["lfc"])
    for i, c in cases.items():
        k = (c["gene"], c["position"], c["alt_aa"])
        for line in ("A375", "HA1E"):
            v = byline.get(k, {}).get(line)
            if v is not None:
                feat.setdefault(i, {})[f"be_screen:{line}"] = -v
    # VEP, where it was verified in D-076
    vp = os.path.join(ROOT, "aiscientist", "skills", "data", "vep_scores.json")
    if os.path.isfile(vp):
        vep = json.load(open(vp, encoding="utf-8"))
        for i, s in vep.items():
            c = cases.get(i)
            if not c or s.get("polyphen") is None:
                continue
            aa = s.get("amino_acids") or ""
            if aa.split("/")[0] != c["ref_aa"] or s.get("protein_start") != c["position"]:
                continue
            feat.setdefault(i, {})["VEP PolyPhen"] = float(s["polyphen"])
    names = ["physics_verdict", "physics_verdict [committed]",
             "evo_substitution_prior", "evo_substitution_prior [committed]",
             "evo_witness", "evo_witness [committed]", "VEP PolyPhen",
             "be_screen:A375", "be_screen:HA1E"]
    genes = sorted({c["gene"] for c in cases.values()})
    total = len(cases)
    hdr = (f"{'signal':<26} {'n':>5} {'cover':>7} {'Spearman':>9}  {'95% interval':>18}  "
           f"within-gene median")
    print(hdr)
    print("-" * (len(hdr) + 8))
    for nm in names:
        xs = [feat[i][nm] for i in cases if nm in feat.get(i, {})]
        ys = [cases[i]["target"] for i in cases if nm in feat.get(i, {})]
        if len(xs) < 40:
            print(f"{nm:<26} {len(xs):>5} {100 * len(xs) / total:>6.0f}%   too few")
            continue
        r = spearman(xs, ys)
        lo, hi = boot_sp(xs, ys)
        gs = []
        for g in genes:
            gx = [feat[i][nm] for i in cases if cases[i]["gene"] == g and nm in feat.get(i, {})]
            gy = [cases[i]["target"] for i in cases if cases[i]["gene"] == g and nm in feat.get(i, {})]
            if len(gx) >= 30:
                v = spearman(gx, gy)
                if v == v:
                    gs.append(v)
        gs.sort()
        med = f"{gs[len(gs) // 2]:+.3f} over {len(gs)} genes" if gs else "-"
        print(f"{nm:<26} {len(xs):>5} {100 * len(xs) / total:>6.0f}% {r:>+9.3f}  "
              f"[{lo:+.3f}, {hi:+.3f}]  {med}")
    print("-" * (len(hdr) + 8))
    print("The two be_screen lines are NOT predictors - they are measurements of the same quantity in")
    print("other cells, included to show the scale a correlated measurement reaches on an honest target.")
    print("A Spearman near 0 means no monotone relation with depletion at all.")
    print()
    print("COVER is the share of the " + str(total) + " measurable changes on which the signal COMMITTED")
    print("to an answer. A skill that declines is not failing, and its correlation is computed only")
    print("over what it answered - so a high correlation at low coverage is a narrower claim than the")
    print("same number at high coverage, and the two columns have to be read together (D-093, D-119).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
