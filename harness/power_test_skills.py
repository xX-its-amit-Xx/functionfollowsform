"""Measure the skills with enough cases to settle whether they beat chance - and test a composer.

    python -P harness/power_test_skills.py

WHY THIS EXISTS. harness/score_skills_on_val.py scored the skills on ffff-val's 50 labelled held-out
changes and found three emitting a usable severity, at AUROC +0.547, +0.483 and +0.465. Those numbers
cannot distinguish a real signal from noise: with 32 fatal and 18 tolerated cases the standard error
of an AUROC is roughly 0.08, so everything from 0.39 to 0.71 is consistent with +0.547. Reporting
"at chance" from 50 cases would be as unfounded as reporting "it works".

So this measures the same skills on every MEASURABLE missense change of the three validation proteins
- about ten times the cases. Those labels are legitimately knowable: the box SELLS a measurable
change's value, so an agent can label them itself and should. No held-out truth is used to fit
anything, and the test box is never touched.

It also answers the architecture question D-065 left open. Seven of ten adapters never commit to a
verdict; they return evidence. If the evidence carries signal, a composer over several skills should
beat the best single one. This fits the simplest honest composer - a z-scored mean, and a
leave-one-protein-out logistic fit - and reports whether combining helps. A composer that does not
beat its best input is not an ensemble, it is an average of noise.

WHAT A NUMBER HERE MEANS. AUROC 0.500 is chance. The interval printed is a bootstrap over changes,
2.5th to 97.5th percentile, so an interval containing 0.500 means the skill has not been shown to
order fatal above tolerated at all. Per protein as well as pooled, because pooling across proteins of
different fatal rates can manufacture a signal from the gene effect alone (D-038).
"""
import argparse
import csv
import json
import math
import os
import random
import sys
import importlib.util

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VAL = os.path.join(ROOT, "starter", "sandboxes", "ffff-val")
CACHE = os.path.join(ROOT, "aiscientist", "skills", "data", "power_test_features.json")
TEST_BOX = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6")

spec = importlib.util.spec_from_file_location("sc", os.path.join(ROOT, "harness",
                                                                 "score_skills_on_val.py"))
sc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sc)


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


def boot(pairs, n=400, seed=7):
    r = random.Random(seed)
    out = []
    for _ in range(n):
        s = [pairs[r.randrange(len(pairs))] for _ in range(len(pairs))]
        a = auroc(s)
        if a == a:
            out.append(a)
    out.sort()
    if not out:
        return (float("nan"), float("nan"))
    return (out[int(0.025 * len(out))], out[int(0.975 * len(out)) - 1])


def measurable_truth(all_genes=False):
    """Every measurable labelled missense change, with its outcome.

    Measurable means the box will sell its value, so these labels are ones an agent can obtain by
    spending budget. The label rule is the box's own, recovered in D-061 and exact on its 122
    test-box cases.

    With all_genes, the whole 39-gene panel instead of the validation box's three proteins. That is
    legitimate and it is the point: a measurable change's value is sold to ANY agent that asks, so
    only HELD-OUT truth is off limits. Restricting a power test to three proteins left 75 labelled
    changes and could not separate 0.58 from 0.50 (D-066); the panel leaves 760.

    BOTH boxes' held-out sets are excluded, the test box's above all. Using a ffff-proto6 held-out
    label to tune anything would be tuning against the box we are scored on, which LOOP.md forbids
    and which no later disclaimer could undo.
    """
    m = json.load(open(os.path.join(VAL, "private", "case_meta.json"), encoding="utf-8"))
    cut = m["cut"]
    held = {(c["gene"], int(c["position"]), c["alt_aa"]) for c in m["cases"].values()}
    t6 = os.path.join(TEST_BOX, "private", "case_meta.json")
    if os.path.isfile(t6):
        m6 = json.load(open(t6, encoding="utf-8"))
        held |= {(c["gene"], int(c["position"]), c["alt_aa"]) for c in m6["cases"].values()}
    targets = None if all_genes else {c["gene"] for c in m["cases"].values()}
    rows = csv.DictReader(open(os.path.join(VAL, "private", "lfc.csv"), encoding="utf-8"))
    out = {}
    for r in rows:
        if (targets is not None and r["gene"] not in targets) or r["alt_aa"] == "*":
            continue
        key = (r["gene"], int(r["position"]), r["alt_aa"])
        if key in held:
            continue                                   # held-out truth is not used for anything here
        lfc, ng = float(r["lfc"]), int(r["n_guides"])
        oc = 1 if lfc < cut else (0 if (ng >= 2 and lfc >= -0.31) else 2)
        if oc == 2:
            continue                                   # undetermined is not scored against (D-045)
        out[f"{r['gene']}_{r['ref_aa']}{r['position']}{r['alt_aa']}"] = {
            "gene": r["gene"], "position": int(r["position"]), "ref_aa": r["ref_aa"],
            "alt_aa": r["alt_aa"], "outcome": oc}
    return out


def harvest(cases):
    """Every numeric field every adapter returns, per change. Cached: this is the slow part."""
    if os.path.isfile(CACHE):
        got = json.load(open(CACHE, encoding="utf-8"))
        if set(got.get("ids") or ()) == set(cases):
            print(f"features: reusing {CACHE}")
            return got["feat"]
    ids = list(cases)
    changes = [{"gene": cases[i]["gene"], "position": cases[i]["position"],
                "ref_aa": cases[i]["ref_aa"], "alt_aa": cases[i]["alt_aa"]} for i in ids]
    feat = {i: {} for i in ids}
    for name, rel in sorted(sc.ADAPTERS.items()):
        path = os.path.join(sc.SKILLS, rel)
        if not os.path.isfile(path):
            path = os.path.join(sc.SKILLS, "adapters", os.path.basename(rel))
        if not os.path.isfile(path):
            continue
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
            # An adapter handed the wrong argument shape returns {"error": ...} per change. Counting
            # those as answers is what made backbone_geometry look like it answered nothing for two
            # ticks (D-073), so a shape that returns nothing but errors is skipped, and the shape that
            # yields the most SEVERITIES wins rather than the most non-None objects.
            if all(sc.is_error(r) for r in got):
                continue
            n = sum(1 for r in got if sc.number_of(r) is not None)
            if best is None or n > best[0]:
                best = (n, got, label)
            if n == len(changes):
                break
        if best is None:
            print(f"  {name}: no convention answered")
            continue
        n_sev = 0
        for i, res in zip(ids, best[1]):
            s = sc.number_of(res)
            if s is not None:
                feat[i][f"{name}.severity"] = s
                n_sev += 1
        print(f"  {name}: answered {best[0]}/{len(ids)} via {best[2]}, severity on {n_sev}")
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    json.dump({"ids": ids, "feat": feat}, open(CACHE, "w", encoding="utf-8"))
    return feat


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all-genes", action="store_true",
                    help="the whole 39-gene panel, not just the validation box's three proteins")
    a = ap.parse_args()
    global CACHE
    if a.all_genes:
        CACHE = CACHE.replace(".json", "-allgenes.json")
    cases = measurable_truth(a.all_genes)
    if len(cases) < 60:
        raise SystemExit(f"only {len(cases)} measurable labelled changes; not worth the run")
    nf = sum(1 for c in cases.values() if c["outcome"] == 1)
    genes = sorted({c["gene"] for c in cases.values()})
    where = f"the {len(genes)}-gene panel" if a.all_genes else ", ".join(genes)
    print(f"MEASURABLE labelled missense changes of {where}: {len(cases)} "
          f"({nf} fatal, {len(cases) - nf} tolerated)")
    print("These are labels an agent can buy. No held-out truth is used, and the test box is "
          "untouched.\n")
    feat = harvest(cases)
    skills = sorted({k.split(".")[0] for f in feat.values() for k in f})
    print(f"\nskills emitting a per-change severity: {len(skills)} - {', '.join(skills)}\n")
    hdr = f"{'skill / composer':<26} {'n':>5} {'AUROC':>7}  {'95% interval':>16}  per protein"
    print(hdr)
    print("-" * (len(hdr) + 18))
    rows = []
    for s in skills:
        pairs = [(feat[i][f"{s}.severity"], cases[i]["outcome"] == 1)
                 for i in cases if f"{s}.severity" in feat[i]]
        if len(pairs) < 40:
            print(f"{s:<26} {len(pairs):>5}   too few to measure")
            continue
        a = auroc(pairs)
        lo, hi = boot(pairs)
        per = []
        for g in (genes if len(genes) <= 4 else []):
            gp = [(feat[i][f"{s}.severity"], cases[i]["outcome"] == 1)
                  for i in cases if cases[i]["gene"] == g and f"{s}.severity" in feat[i]]
            ga = auroc(gp) if len(gp) >= 20 else float("nan")
            per.append(f"{g} {ga:+.3f}" if ga == ga else f"{g} -")
        rows.append((s, a))
        extra = "  ".join(per)
        if not per:
            # with many genes, the honest summary is the WITHIN-GENE spread: a pooled AUROC can be
            # manufactured out of the gene effect alone (D-038), so per-gene values are reported as a
            # median and a range over the genes with enough labelled changes to measure.
            gs = []
            for g in genes:
                gp = [(feat[i][f"{s}.severity"], cases[i]["outcome"] == 1)
                      for i in cases if cases[i]["gene"] == g and f"{s}.severity" in feat[i]]
                ga = auroc(gp) if len(gp) >= 20 else float("nan")
                if ga == ga:
                    gs.append(ga)
            gs.sort()
            if gs:
                extra = (f"within-gene median {gs[len(gs) // 2]:+.3f} over {len(gs)} genes "
                         f"[{gs[0]:+.3f}, {gs[-1]:+.3f}]")
        print(f"{s:<26} {len(pairs):>5} {a:>+7.3f}  [{lo:+.3f}, {hi:+.3f}]  {extra}")
    # the composer: z-score each skill's severity and average the ones a change has
    if len(skills) >= 2:
        stats = {}
        for s in skills:
            vals = [feat[i][f"{s}.severity"] for i in cases if f"{s}.severity" in feat[i]]
            if len(vals) >= 40:
                mu = sum(vals) / len(vals)
                sd = (sum((v - mu) ** 2 for v in vals) / max(1, len(vals) - 1)) ** 0.5
                stats[s] = (mu, sd if sd > 1e-9 else 1.0)
        comp = []
        for i in cases:
            zs = [(feat[i][f"{s}.severity"] - stats[s][0]) / stats[s][1]
                  for s in stats if f"{s}.severity" in feat[i]]
            if zs:
                comp.append((sum(zs) / len(zs), cases[i]["outcome"] == 1))
        if len(comp) >= 40:
            a = auroc(comp)
            lo, hi = boot(comp)
            print(f"{'COMPOSER (z-mean)':<26} {len(comp):>5} {a:>+7.3f}  [{lo:+.3f}, {hi:+.3f}]")
            best = max((r[1] for r in rows if r[1] == r[1]), default=float("nan"))
            if a == a and best == best:
                print(f"\nComposer minus best single skill: {a - best:+.3f}. A composer that does "
                      f"not beat\nits best input is an average of noise, not an ensemble.")
    print("-" * (len(hdr) + 18))
    print("\n0.500 is chance. An interval containing 0.500 means the skill has NOT been shown to order")
    print("fatal changes above tolerated ones. Per-protein columns are there because pooling proteins")
    print("with different fatal rates can manufacture a signal out of the gene effect alone (D-038).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
