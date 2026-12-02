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
    def severities(adapter_name):
        rel = sc.ADAPTERS.get(adapter_name)
        if not rel:
            return None
        path = os.path.join(sc.SKILLS, rel)
        if not os.path.isfile(path):
            path = os.path.join(sc.SKILLS, "adapters", os.path.basename(rel))
        try:
            mod = sc.load(path)
        except Exception:                                             # noqa: BLE001
            return None
        for _label, fn in sc.as_call(mod):
            try:
                r = fn(changes)
            except Exception:                                         # noqa: BLE001
                continue
            if isinstance(r, list) and len(r) == len(changes) and not all(sc.is_error(x) for x in r):
                return r
        return None

    def vep_severities():
        """PolyPhen from the cache. It is the control that matters: an external tool, built by people
        who never saw this project, so if IT is also weaker on our three target proteins then the
        proteins are harder and the weakness is not ours."""
        import json as _json
        cp = os.path.join(ROOT, "aiscientist", "skills", "data", "vep_scores.json")
        if not os.path.isfile(cp):
            return None
        cache = _json.load(open(cp, encoding="utf-8"))
        out = []
        for cid in ids:
            c = cases[cid]
            key = next((k for k in (cid, f'{c["gene"]}_{c["ref_aa"]}{c["position"]}{c["alt_aa"]}')
                        if k in cache), None)
            e = cache.get(key) if key else None
            pp = (e or {}).get("polyphen")
            # the numbering guard from score_vep_oracle: VEP's own reference residue must equal ours
            aa = (e or {}).get("amino_acids") or ""
            ref = aa.split("/")[0] if "/" in aa else None
            ok = e and pp is not None and ref == c.get("ref_aa") and e.get("protein_start") == c["position"]
            out.append({"severity": float(pp)} if ok else {"error": "no verified VEP score"})
        return out

    SIGNALS = [("physics_verdict", severities("physics_verdict")),
               ("evo_substitution_prior", severities("evo_substitution_prior")),
               ("evo_witness", severities("evo_witness")),
               ("VEP PolyPhen (external)", vep_severities())]

    hdr = (f"{'signal':<26}{'all':>9}{'n':>6}   {'TARGETS ONLY':>13}{'n':>5}   "
           f"{'targets removed':>16}{'n':>6}")
    print(hdr)
    print("-" * (len(hdr) + 2))
    for name, got in SIGNALS:
        if got is None:
            print(f"{name:<26}   unavailable")
            continue
        rows = []
        for cid, res in zip(ids, got):
            sev = sc.number_of(res)
            y = cases[cid].get("target")
            if sev is None or y is None:
                continue
            rows.append((cases[cid]["gene"], float(sev), float(y)))
        allr = [(s_, y) for _, s_, y in rows]
        inr = [(s_, y) for g, s_, y in rows if g in TEST_TARGETS]
        outr = [(s_, y) for g, s_, y in rows if g not in TEST_TARGETS]
        def fmt(pairs):
            if len(pairs) < 8:
                return "   too few", len(pairs)
            v = spearman([a for a, _ in pairs], [b for _, b in pairs])
            return f"{v:>+9.4f}", len(pairs)
        a_, na = fmt(allr); i_, ni = fmt(inr); o_, no = fmt(outr)
        print(f"{name:<26}{a_}{na:>6}   {i_:>13}{ni:>5}   {o_:>16}{no:>6}")
    print("-" * (len(hdr) + 2))
    print()
    print("TEST_TARGETS are BRCA1, HNRNPU and MED12 - the proteins the box scores.")
    print("VEP now covers all three: harness/vep_for_targets.py added BRCA1 and HNRNPU using the")
    print("verified piecewise numbering maps (D-085), with VEP's own reference residue confirming")
    print("every one of the 138 it returned and none discarded. Its TARGETS column was 44 changes of")
    print("MED12 alone when D-114 was written; it is now 182 across all three, and the conclusion")
    print("reversed when the sample stopped being one gene.")

    return 0


if __name__ == "__main__":
    sys.exit(main())
