"""Choose, per protein, whichever predictor works THERE - selecting on measurable changes only.

    python -P harness/per_gene_selector.py

D-087's strongest finding was not that one method beats another. It was that **the spread WITHIN a
method across proteins exceeds the spread BETWEEN methods on a protein**: PolyPhen runs +0.0783 to
+0.6115 on task 2, physics_verdict +0.2178 to +0.3103, and the two swap places depending on the gene.
If that is real rather than noise, then picking per protein should beat either alone.

WHY THIS IS NOT TUNING ON THE TEST BOX, which is the only thing that would make it worthless. The
choice is made on MEASURABLE changes - the ones the box sells to any agent for one credit - and then
applied unchanged to the held-out ones. No held-out value is read at any point. An agent with 60
credits could buy a protein's measurable values, see which of its tools tracks them, and use that one;
that is the intended behaviour of a box that sells evidence, not a loophole in it.

WHAT WOULD MAKE IT FAIL, stated before running it: the selection sets are small (89, 49 and 210
measurable changes with a PolyPhen score), so a per-protein choice made on them can be noise. If the
winner chosen on measurable changes is not the winner on held-out ones, the selector will do WORSE
than either method alone, and that is the honest result rather than a bug.
"""
import collections
import csv
import importlib.util
import json
import math
import os
import random
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto5")
CASE = re.compile(r"^([A-Za-z0-9]+)_([A-Z])(\d+)([A-Z*])$")


def spearman(xs, ys):
    def rank(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            a = (i + j) / 2 + 1
            for t in range(i, j + 1):
                r[o[t]] = a
            i = j + 1
        return r
    a, b = rank(xs), rank(ys)
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((y - mb) ** 2 for y in b))
    return num / (da * db) if da and db else float("nan")


def boot(xs, ys, n=10000, seed=43):
    # resamples raised to 10,000 on 2026-12-03 (D-161/D-163): measured on 146 points, the 95%
    # interval's LOWER endpoint moves 0.0278 between seeds at 300 and 0.0036 at 10,000, so the
    # three decimals these scripts printed were noise. Costs about two seconds per interval.
    r = random.Random(seed)
    out = []
    for _ in range(n):
        idx = [r.randrange(len(xs)) for _ in range(len(xs))]
        v = spearman([xs[i] for i in idx], [ys[i] for i in idx])
        if v == v:
            out.append(v)
    out.sort()
    return (out[int(0.025 * len(out))], out[int(0.975 * len(out)) - 1]) if out else (float("nan"),) * 2


def physics(changes):
    s = importlib.util.spec_from_file_location("sc", os.path.join(ROOT, "harness",
                                                                  "score_skills_on_val.py"))
    sc = importlib.util.module_from_spec(s)
    s.loader.exec_module(sc)
    mod = sc.load(os.path.join(sc.SKILLS, sc.ADAPTERS["physics_verdict"]))
    rows = [{"gene": c["gene"], "position": c["position"], "ref_aa": c["ref_aa"],
             "alt_aa": c["alt_aa"]} for c in changes]
    for _label, fn in sc.as_call(mod):
        got = fn(rows)
        if isinstance(got, list) and len(got) == len(rows) and not all(sc.is_error(r) for r in got):
            out = {}
            for c, r in zip(changes, got):
                v = sc.number_of(r)
                if v is not None:
                    out[c["id"]] = v
            if out:
                return out
    return {}


def main():
    m = json.load(open(os.path.join(BOX, "private", "case_meta.json"), encoding="utf-8"))
    held_keys = {(c["gene"], int(c["position"]), c["alt_aa"]) for c in m["cases"].values()}
    meas, heldout = [], []
    for r in csv.DictReader(open(os.path.join(BOX, "private", "lfc.csv"), encoding="utf-8")):
        if r["gene"] not in ("BRCA1", "HNRNPU", "MED12") or r["alt_aa"] == "*":
            continue
        rec = {"id": f'{r["gene"]}_{r["ref_aa"]}{r["position"]}{r["alt_aa"]}', "gene": r["gene"],
               "ref_aa": r["ref_aa"], "position": int(r["position"]), "alt_aa": r["alt_aa"],
               "target": -float(r["lfc"])}
        (heldout if (r["gene"], int(r["position"]), r["alt_aa"]) in held_keys else meas).append(rec)
    print(f"measurable missense: {len(meas)}   held-out missense: {len(heldout)}")
    pv_m, pv_h = physics(meas), physics(heldout)
    pp_m = json.load(open(os.path.join(ROOT, "aiscientist", "skills", "data",
                                       "vep_proto5_measurable.json"), encoding="utf-8"))
    hp = os.path.join(ROOT, "aiscientist", "skills", "data", "vep_proto5.json")
    pp_h_raw = json.load(open(hp, encoding="utf-8")) if os.path.isfile(hp) else {}
    # the held-out PolyPhen cache is keyed by case id, which is the same GENE_REFPOSALT form
    pp_h = {k: v for k, v in pp_h_raw.items() if v is not None}
    print(f"physics severities: {len(pv_m)} measurable, {len(pv_h)} held-out")
    print(f"PolyPhen scores   : {len(pp_m)} measurable, {len(pp_h)} held-out\n")

    genes = ("BRCA1", "HNRNPU", "MED12")
    print("SELECTION, on measurable changes only - no held-out value is read here")
    print(f"{'gene':<9} {'n':>5} {'physics':>20} {'PolyPhen':>20}   chosen")
    chosen = {}
    for g in genes:
        rows = [r for r in meas if r["gene"] == g]
        both = [r for r in rows if r["id"] in pv_m and r["id"] in pp_m]
        if len(both) < 20:
            chosen[g] = "physics_verdict"
            print(f"{g:<9} {len(both):>5}   too few to choose on; defaulting to physics")
            continue
        sp_pv = spearman([pv_m[r["id"]] for r in both], [r["target"] for r in both])
        sp_pp = spearman([pp_m[r["id"]] for r in both], [r["target"] for r in both])
        chosen[g] = "physics_verdict" if sp_pv >= sp_pp else "vep_polyphen"
        print(f"{g:<9} {len(both):>5} {sp_pv:>+20.4f} {sp_pp:>+20.4f}   {chosen[g]}")

    print("\nAPPLIED to the held-out changes, which the selection never saw")
    print(f"{'arm':<26} {'n':>5} {'Spearman':>10}  {'95% interval':>18}")
    arms = {"physics_verdict everywhere": lambda r: pv_h.get(r["id"]),
            "PolyPhen everywhere": lambda r: pp_h.get(r["id"]),
            "per-gene selector": lambda r: (pv_h if chosen[r["gene"]] == "physics_verdict"
                                            else pp_h).get(r["id"])}
    res = {}
    for name, f in arms.items():
        pairs = [(f(r), r["target"]) for r in heldout if f(r) is not None]
        if len(pairs) < 20:
            print(f"{name:<26} {len(pairs):>5}   too few")
            continue
        xs = [p[0] for p in pairs]
        ys = [p[1] for p in pairs]
        sp = spearman(xs, ys)
        lo, hi = boot(xs, ys)
        res[name] = sp
        print(f"{name:<26} {len(pairs):>5} {sp:>+10.4f}  [{lo:+.4f}, {hi:+.4f}]")
    if len(res) == 3:
        best_single = max(res["physics_verdict everywhere"], res["PolyPhen everywhere"])
        d = res["per-gene selector"] - best_single
        verdict = ("BEATS the better single method" if d > 0.02 else
                   "no better than the better single method" if d > -0.02 else
                   "WORSE than the better single method - the choice did not transfer")
        print(f"\nselector minus the better single method: {d:+.4f}  -> {verdict}")
    print(f"\nchosen per gene: {chosen}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
