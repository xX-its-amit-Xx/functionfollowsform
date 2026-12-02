"""Learn the severity rule and the call fraction from measurable changes only, with nested selection.

`simulate_rule.py` scores a handful of hand-written rules on the measurable (never held-out) missense
changes of the three target proteins. Picking the best of those and quoting its score is optimistic,
because the same data chose it. This script does the selection inside a leave-one-protein-out loop:
for each target protein, the weights and the call fraction are chosen on the other two proteins only,
then read once on the held protein. The mean of those three reads is an honest estimate of what the
learned rule will do on a protein it never saw, and it is the number to compare against v3.

Severity is a weighted sum of per-protein z-scored features (high means predicted fatal):
    -w_rsa * z_rsa + w_plddt * z_plddt + w_gran * z_grantham + w_blos * z_blosum
The grid allows either sign on the chemistry terms, because on base-editor dropout data the
"drastic substitution is worse" reading has already been measured to run backwards (README,
engine section).

  python -I agent/learn_rule.py <targets.jsonl> agent/out/opening-message.txt [draws]
"""
import itertools
import json
import random
import statistics as st
import sys

sys.path.insert(0, "/Users/hoangdang/Documents/ai-coscientist/agent")
from analyse_probe import CUT, TARGETS, annotate, chem, mcc, structural  # noqa: E402
from simulate_rule import HELD_N, features  # noqa: E402

FRACS = (0.25, 0.30, 0.35, 0.40, 0.45)
W_RSA = (0.0, 0.5, 1.0)
W_PLDDT = (0.0, 0.5, 1.0)
W_CHEM = (-0.5, -0.25, 0.0, 0.25)
W_NB = (0.0, 0.5, 1.0, 2.0)
WINDOW = 25
BUDGET = 20  # experiments per protein: 60 over three proteins
V3 = (1.0, 1.0, 0.0, 0.0, 0.0)   # the rule the v3 preamble hands the agent: buried + ordered


def severity(r, w):
    return (-w[0] * r["z_rsa"] + w[1] * r["z_plddt"]
            + w[2] * r["z_grantham"] + w[3] * r["z_blosum"] - w[4] * r.get("_nbz", 0.0))


def neighbour_feature(sample, rest):
    """What the experiments buy: measure the BUDGET open changes nearest the held-out residues.

    `rest` is everything not in the simulated hold-out. The agent may measure BUDGET of them, so it
    picks the ones closest to any held-out position, and each held-out change gets the mean LFC of
    the measured ones within WINDOW residues, z-scored within the sample, 0 when none is in reach.
    """
    pos = [r["position"] for r in sample]
    near = sorted(rest, key=lambda o: min(abs(o["position"] - p) for p in pos))[:BUDGET]
    raw = []
    for r in sample:
        v = [o["lfc"] for o in near if abs(o["position"] - r["position"]) <= WINDOW]
        raw.append(st.mean(v) if v else None)
    got = [v for v in raw if v is not None]
    m, s = (st.mean(got), st.pstdev(got) or 1.0) if len(got) > 1 else (0.0, 1.0)
    for r, v in zip(sample, raw):
        r["_nbz"] = 0.0 if v is None else (v - m) / s


def protein_mcc(pool, w, frac, draws, seed):
    """Mean MCC over simulated held-out-sized draws of one protein's measurable missense changes."""
    rng = random.Random(seed)
    n = min(HELD_N[pool[0]["gene"]], len(pool))
    vals = []
    for _ in range(draws):
        sample = rng.sample(pool, n)
        if w[4]:
            ids = {id(r) for r in sample}
            neighbour_feature(sample, [o for o in pool if id(o) not in ids])
        sample = sorted(sample, key=lambda r: severity(r, w), reverse=True)
        k = max(1, min(n - 1, round(frac * n)))
        v, _ = mcc([i < k for i in range(n)], [r["fatal"] for r in sample])
        if v is not None:
            vals.append(v)
    return st.mean(vals) if vals else float("nan")


def main():
    rows = [json.loads(l) for l in open(sys.argv[1], encoding="utf-8")]
    rows = [r for r in rows if r["ok"] and r["lfc"] is not None and not r.get("stop")]
    draws = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    rsa, plddt, seq = structural()
    blosum, grantham, _ = chem()
    annotate(rows, rsa, plddt, seq, blosum, grantham)
    rows = [r for r in rows if not r["stop"]]
    for r in rows:
        r["fatal"] = r["lfc"] < CUT
    features(rows)
    pools = {g: [r for r in rows if r["gene"] == g] for g in TARGETS}

    grid = [w for w in itertools.product(W_RSA, W_PLDDT, W_CHEM, W_CHEM, W_NB)
            if w[0] or w[1] or w[4]]
    table = {}   # (w, frac, gene) -> simulated MCC
    for w in grid:
        for f in FRACS:
            for g in TARGETS:
                table[(w, f, g)] = protein_mcc(pools[g], w, f, draws, seed=7)

    print(f"{len(grid)} weight vectors x {len(FRACS)} fractions, {draws} draws each\n")
    print("Nested leave-one-protein-out: choose (weights, fraction) on two proteins, read on the third.")
    nested, v3_nested = [], []
    for held in TARGETS:
        train = [g for g in TARGETS if g != held]
        best = max(((w, f) for w in grid for f in FRACS),
                   key=lambda p: st.mean(table[(p[0], p[1], g)] for g in train))
        v3f = max(FRACS, key=lambda f: st.mean(table[(V3, f, g)] for g in train))
        nested.append(table[(best[0], best[1], held)])
        v3_nested.append(table[(V3, v3f, held)])
        print(f"  held {held:7s} chose w(rsa,plddt,gran,blos,nb)={best[0]} frac={best[1]:.2f}"
              f"  -> {nested[-1]:+.3f}   | v3 rule at frac {v3f:.2f} -> {v3_nested[-1]:+.3f}")
    print(f"  nested estimate: learned {st.mean(nested):+.3f}   v3 {st.mean(v3_nested):+.3f}\n")

    final = max(((w, f) for w in grid for f in FRACS),
                key=lambda p: st.mean(table[(p[0], p[1], g)] for g in TARGETS))
    print("Final rule, chosen on all three proteins (its in-sample score is optimistic; quote the")
    print("nested estimate above):")
    print(f"  w(rsa,plddt,gran,blos,nb)={final[0]} frac={final[1]:.2f}  in-sample "
          f"{st.mean(table[(final[0], final[1], g)] for g in TARGETS):+.3f}  per protein "
          + " ".join(f"{g} {table[(final[0], final[1], g)]:+.3f}" for g in TARGETS))
    print("\nTop 8 in-sample, for stability (a robust choice should look like its neighbours):")
    ranked = sorted(((st.mean(table[(w, f, g)] for g in TARGETS), w, f) for w in grid for f in FRACS),
                    reverse=True)[:8]
    for m, w, f in ranked:
        print(f"  {m:+.3f}  w={w} frac={f:.2f}")


if __name__ == "__main__":
    main()
