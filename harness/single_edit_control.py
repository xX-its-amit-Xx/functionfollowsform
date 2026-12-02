"""Does the skills' signal survive when the bystander edits are removed?

    python -P harness/single_edit_control.py

THE QUESTION, and why it decides more than one skill's fate. D-068 measured physics_verdict ordering
fatal above tolerated at AUROC +0.572, interval [+0.536, +0.615] over 760 labelled changes - the first
result in this programme whose interval excluded chance. D-069 then reproduced the silent-guide
control and found that at TWO amino-acid edits a guide's fatal rate is 11.7 per cent when the protein
is unchanged and 11.8 per cent when it is changed. At two edits, changing the amino acid adds
essentially nothing to the chance of being called fatal.

A two-edit guide makes one amino-acid change AND a bystander - `T589I;F590F;` is a real row - so the
value attributed to T589I contains whatever the bystander did, plus whatever the extra editing itself
cost the cell. If the apparent signal lives mostly in those rows, it is editing burden wearing a
protein's name.

So this rebuilds the change-level table from GUIDES THAT MAKE EXACTLY ONE AMINO-ACID CHANGE, scores
the skills on it, and puts the two numbers side by side. Nothing else changes: same cell lines, same
label rule, same skills, same metric.

  signal holds on one-edit rows      -> it is protein signal, and D-068 stands
  signal collapses towards 0.500     -> it was editing burden, and so is much of task 1

A note on a gap of my own: the first run of this file passed ref_aa=None, because the guide table
names the reference residue in a column I had not carried through. The two evolutionary skills check
the reference residue against their own numbering witnesses and correctly refuse to answer without
it, so they returned a severity for 0 of 813 changes and looked broken when the fault was mine. The
reference residue is now carried from `first_edit_ref`.

THE AGGREGATION IS VERIFIED, not assumed. Pooling every missense guide over the three label cell lines
reproduces the box's own `private/lfc.csv`: of 3,087 shared changes, NONE differs by as much as 0.01
and 73 match to within 1e-6. So the single-edit table below is built by the same arithmetic that
builds the box's, with one filter added.

Held-out truth is never used. Both boxes' held-out changes are excluded, the test box's above all.
"""
import csv
import collections
import json
import os
import random
import statistics as st
import sys
import importlib.util

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GUIDES = "C:/Temp/ffff/curated/guide_lfc.csv"
LABEL_LINES = ("HAP1", "MELJUSO", "OVCAR8")
TOLERATED_BAND = -0.31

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


def boot(pairs, n=400, seed=11):
    r = random.Random(seed)
    out = []
    for _ in range(n):
        s = [pairs[r.randrange(len(pairs))] for _ in range(len(pairs))]
        a = auroc(s)
        if a == a:
            out.append(a)
    out.sort()
    return (out[int(0.025 * len(out))], out[int(0.975 * len(out)) - 1]) if out else (float("nan"),) * 2


def held_out_keys():
    keys = set()
    for box in ("ffff-proto6", "ffff-val"):
        p = os.path.join(ROOT, "starter", "sandboxes", box, "private", "case_meta.json")
        if os.path.isfile(p):
            m = json.load(open(p, encoding="utf-8"))
            keys |= {(c["gene"], str(c["position"]), c["alt_aa"]) for c in m["cases"].values()}
    return keys


def build(max_edits, cut, held):
    """Change-level labels from guides making at most `max_edits` amino-acid changes."""
    agg = collections.defaultdict(list)
    for r in csv.DictReader(open(GUIDES, encoding="utf-8")):
        if r["category"] != "Missense" or r["cell_line"] not in LABEL_LINES:
            continue
        try:
            if int(r["n_edits"]) > max_edits:
                continue
            lfc = float(r["LFC"])
        except Exception:
            continue
        agg[(r["gene"], r["first_edit_pos"], r["first_edit_alt"])].append(
            (lfc, r["guide_id"], r["first_edit_ref"]))
    out = {}
    for (g, pos, alt), vals in agg.items():
        if (g, pos, alt) in held:
            continue
        lfc = st.fmean(v for v, _g, _r in vals)
        ng = len({gid for _v, gid, _r in vals})
        ref = next((r for _v, _g, r in vals if r), None)
        oc = 1 if lfc < cut else (0 if (ng >= 2 and lfc >= TOLERATED_BAND) else 2)
        if oc == 2:
            continue
        out[f"{g}_{pos}{alt}"] = {"gene": g, "position": int(pos), "ref_aa": ref,
                                  "alt_aa": alt, "outcome": oc, "n_guides": ng}
    return out


def severities(cases):
    """Each skill's per-change severity, for the three that emit one."""
    ids = list(cases)
    changes = [{"gene": cases[i]["gene"], "position": cases[i]["position"],
                "ref_aa": cases[i]["ref_aa"], "alt_aa": cases[i]["alt_aa"]} for i in ids]
    feat = collections.defaultdict(dict)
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
            if isinstance(got, list) and len(got) == len(changes):
                n = sum(1 for r in got if sc.number_of(r) is not None)
                if best is None or n > best[0]:
                    best = (n, got)
                if n == len(changes):
                    break
        if not best:
            continue
        for i, res in zip(ids, best[1]):
            s = sc.number_of(res)
            if s is not None:
                feat[name][i] = s
        print(f"  {name}: severity on {len(feat[name])}/{len(ids)}")
    return feat


def main():
    if not os.path.isfile(GUIDES):
        raise SystemExit(f"{GUIDES} not found; it is the guide-level table the control needs.")
    cut = json.load(open(os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6", "private",
                                      "case_meta.json"), encoding="utf-8"))["cut"]
    held = held_out_keys()
    print(f"fatal cut {cut}; {len(held)} held-out changes excluded (both boxes)\n")
    arms = {}
    for tag, mx in (("all guides", 9), ("ONE edit only", 1)):
        cases = build(mx, cut, held)
        nf = sum(1 for c in cases.values() if c["outcome"] == 1)
        print(f"{tag}: {len(cases)} labelled changes ({nf} fatal, {len(cases) - nf} tolerated)")
        feat = severities(cases)
        arms[tag] = (cases, feat)
        print()
    hdr = f"{'skill':<24} {'arm':<14} {'n':>5} {'AUROC':>7}  {'95% interval':>18}"
    print(hdr)
    print("-" * len(hdr))
    for name in ("physics_verdict", "evo_substitution_prior", "evo_witness"):
        res = {}
        for tag, (cases, feat) in arms.items():
            pairs = [(feat[name][i], cases[i]["outcome"] == 1) for i in cases if i in feat.get(name, {})]
            if len(pairs) < 40:
                print(f"{name:<24} {tag:<14} {len(pairs):>5}   too few")
                continue
            a = auroc(pairs)
            lo, hi = boot(pairs)
            res[tag] = a
            print(f"{name:<24} {tag:<14} {len(pairs):>5} {a:>+7.3f}  [{lo:+.3f}, {hi:+.3f}]")
        if len(res) == 2:
            d = res["ONE edit only"] - res["all guides"]
            # A skill that was never above chance cannot "collapse": saying so would credit it with a
            # signal it never had, and the first version of this line did exactly that for the two
            # evolutionary skills, which sit at +0.492 and +0.479 on ALL guides.
            had = res["all guides"] > 0.53
            if not had:
                verdict = "was already at chance on all guides - nothing to lose"
            elif res["ONE edit only"] > 0.53:
                verdict = "HOLDS when every bystander edit is removed"
            elif res["ONE edit only"] < 0.52:
                verdict = "COLLAPSES towards chance - the signal was the editing, not the residue"
            else:
                verdict = "borderline"
            print(f"{'':<24} {'change':<14} {'':>5} {d:>+7.3f}  <- {verdict}")
        print()
    print("-" * len(hdr))
    print("A signal that holds when every bystander edit is removed is about the amino acid. One that")
    print("collapses was about how much editing the guide did. 0.500 is chance.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
