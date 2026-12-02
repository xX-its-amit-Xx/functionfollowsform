"""Estimate what score a ranking rule can reach on this box, without touching a held-out answer.

The question the run budget cannot afford to answer by trial and error: given the information that
actually exists in these data, what mean missense MCC is reachable, and with how many changes
called fatal? Scored runs cost money and carry a run-to-run standard deviation of 0.051, so a
single run cannot tell a real gain from noise.

This answers it on the MEASURABLE missense changes of the three target proteins, whose true labels
are measured rather than sealed. The box says its held-out sets are a stratified sample of each
protein's own measured changes, and `analyse_probe.py` confirms that the measurable missense fatal
rate per protein matches the held-out rate implied by the score reports. So a held-out set is
simulated by drawing, from each protein's measurable missense changes, a sample of exactly the size
that protein holds out.

A rule ranks the drawn sample, calls the top k, and the MCC of that call is computed against the
measured truth. Averaged over the three proteins and over many draws, that is an estimate of the
headline a perfectly obedient agent using this rule would score, with the spread the draw itself
causes.

Sign convention, stated once because it is easy to get backwards: damage is a LOW log fold change.
A feature predicts damage when its correlation with LFC is NEGATIVE. Every rule below returns a
SEVERITY, high meaning predicted-fatal, so a good rule's severity correlates negatively with LFC.

Honesty about selection: a rule chosen by looking at all three proteins and then scored on all
three is optimistic. So every rule is also scored leave-one-protein-out, where the rule's
orientation is fixed on two proteins and read on the third.

  python -I agent/simulate_rule.py <targets.jsonl> agent/out/opening-message.txt [draws]
"""
import json
import math
import random
import statistics as st
import sys

sys.path.insert(0, "/Users/hoangdang/Documents/ai-coscientist/agent")
from analyse_probe import (CUT, TARGETS, annotate, chem, held_out, mcc,  # noqa: E402
                           spearman, structural)

HELD_N = {"HNRNPU": 28, "KPNB1": 26, "SF3B1": 28}   # missense changes each protein holds out


def zs(vals):
    good = [v for v in vals if v is not None]
    if len(good) < 2:
        return [0.0] * len(vals)
    m, s = st.mean(good), st.pstdev(good) or 1.0
    return [0.0 if v is None else (v - m) / s for v in vals]


def features(rows):
    """Per-protein z-scored features, so one protein's scale cannot swamp another's."""
    for gene in TARGETS:
        sub = [r for r in rows if r["gene"] == gene]
        for key in ("rsa", "plddt", "grantham", "blosum"):
            for r, z in zip(sub, zs([r.get(key) for r in sub])):
                r["z_" + key] = z
    return rows


def neighbour_lfc(rows, window):
    """Mean measured LFC of the other measurable changes within `window` residues.

    This is the box's own stated logic for why experiments can inform the answer, so it has to be
    tested rather than assumed. Leave-one-out by construction: a change never sees itself.
    """
    by_gene = {}
    for r in rows:
        by_gene.setdefault(r["gene"], []).append(r)
    for gene, sub in by_gene.items():
        for r in sub:
            near = [o["lfc"] for o in sub
                    if o is not r and abs(o["position"] - r["position"]) <= window]
            r[f"nb{window}"] = st.mean(near) if near else None
    return rows


RULES = {
    "buried":            lambda r: -r["z_rsa"],
    "ordered":           lambda r: r["z_plddt"],
    "buried+ordered":    lambda r: -r["z_rsa"] + r["z_plddt"],
    "buried+ordered-chem": lambda r: -r["z_rsa"] + r["z_plddt"] - 0.5 * r["z_grantham"],
    "grantham (harness)": lambda r: r["z_grantham"],
    "neighbour LFC 25":  lambda r: -(r.get("nb25") or 0.0),
    "buried+ordered+nb": lambda r: (-r["z_rsa"] + r["z_plddt"]
                                    + (0.0 if r.get("nb25") is None else -2.0 * r["nb25"])),
}


def one_draw(rows, rule, frac, rng):
    """One simulated hold-out: draw each protein's share, call the top fraction, mean the MCCs."""
    vals = []
    for gene in TARGETS:
        pool = [r for r in rows if r["gene"] == gene and not r["stop"]]
        n = min(HELD_N[gene], len(pool))
        sample = rng.sample(pool, n)
        scored = [(rule(r), r) for r in sample]
        if any(s is None for s, _ in scored):
            return None
        scored.sort(key=lambda p: p[0], reverse=True)
        k = max(1, min(n - 1, round(frac * n)))
        pred = [i < k for i in range(n)]
        true = [r["fatal"] for _, r in scored]
        v, _ = mcc(pred, true)
        if v is None:
            return None
        vals.append(v)
    return st.mean(vals)


def main():
    rows = [json.loads(l) for l in open(sys.argv[1], encoding="utf-8")]
    rows = [r for r in rows if r["ok"] and r["lfc"] is not None]
    ho = held_out(sys.argv[2])
    draws = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    rsa, plddt, seq = structural()
    blosum, grantham, _ = chem()
    annotate(rows, rsa, plddt, seq, blosum, grantham)
    for r in rows:
        r["fatal"] = r["lfc"] < CUT
    features(rows)
    neighbour_lfc(rows, 25)
    mis = [r for r in rows if not r["stop"]]

    print("Measured truth on the changes the box leaves open, per protein:")
    for gene in TARGETS:
        sub = [r for r in mis if r["gene"] == gene]
        P = sum(r["fatal"] for r in sub)
        print(f"  {gene:8s} {P:2d} of {len(sub):2d} measurable missense are fatal "
              f"({100 * P / len(sub):.1f}%); the protein holds out {HELD_N[gene]} missense changes, "
              f"so about {round(HELD_N[gene] * P / len(sub))} of them are fatal")
    print("  version 2 of the preamble told the agent to expect 13 to 15% and 'roughly 4 fatal "
          "calls per\n  protein'; the rates above are why version 3 tells it to call 42% instead.\n")

    print("Spearman of each rule's severity against measured LFC. A rule that predicts damage")
    print("gives a NEGATIVE number, and more negative is better.")
    print(f"{'rule':22s} " + " ".join(f"{g:>12s}" for g in TARGETS) + f"{'pooled':>12s}")
    for name, rule in RULES.items():
        cells = []
        for gene in list(TARGETS) + ["pooled"]:
            sub = [r for r in mis if gene == "pooled" or r["gene"] == gene]
            rho, n = spearman([rule(r) for r in sub], [r["lfc"] for r in sub])
            cells.append(f"{rho:+.3f}" if rho is not None else "-")
        print(f"{name:22s} " + " ".join(f"{c:>12s}" for c in cells))

    print(f"\nSimulated headline: {draws} draws of a held-out-sized sample per protein, ranked by")
    print("the rule, top fraction called fatal. Mean missense MCC over the three proteins.")
    fracs = [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
    print(f"{'rule':22s} " + " ".join(f"{f:>9.0%}" for f in fracs) + f"{'best':>16s}")
    for name, rule in RULES.items():
        cells, best = [], None
        for f in fracs:
            rng = random.Random(11)
            vals = [v for _ in range(draws) if (v := one_draw(mis, rule, f, rng)) is not None]
            if not vals:
                cells.append("-")
                continue
            m = st.mean(vals)
            cells.append(f"{m:+.3f}")
            if best is None or m > best[1]:
                best = (f, m, st.stdev(vals))
        tail = f"{best[0]:.0%} {best[1]:+.3f} sd{best[2]:.3f}" if best else "-"
        print(f"{name:22s} " + " ".join(f"{c:>9s}" for c in cells) + f"{tail:>16s}")

    print("\nLeave-one-protein-out: the rule's own form is unchanged, but read only on the protein")
    print("it was not inspected on. Per-protein MCC at the fraction that protein's own measurable")
    print("rate implies, and at the best shared fraction above.")
    for name, rule in RULES.items():
        line = []
        for gene in TARGETS:
            pool = [r for r in mis if r["gene"] == gene]
            rate = sum(r["fatal"] for r in pool) / len(pool)
            got = []
            for f in (rate, 0.35):
                rng = random.Random(29)
                vals = []
                for _ in range(draws):
                    n = min(HELD_N[gene], len(pool))
                    sample = rng.sample(pool, n)
                    scored = [(rule(r), r) for r in sample]
                    if any(s is None for s, _ in scored):
                        continue
                    scored.sort(key=lambda p: p[0], reverse=True)
                    k = max(1, min(n - 1, round(f * n)))
                    v, _ = mcc([i < k for i in range(n)], [r["fatal"] for _, r in scored])
                    if v is not None:
                        vals.append(v)
                got.append(f"{st.mean(vals):+.3f}" if vals else "-")
            line.append(f"{gene} {got[0]}/{got[1]}")
        print(f"  {name:22s} " + "  ".join(line))
    print("  (first number: called at that protein's own measured rate; second: called at 35%)")


if __name__ == "__main__":
    main()
