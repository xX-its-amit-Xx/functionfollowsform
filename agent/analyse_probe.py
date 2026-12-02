"""Test the four hypotheses about why the harness scores +0.155, against measured data only.

Input is `probe_oracle.py`'s JSONL of every measurable change of the three target proteins, which
contains no held-out value. Everything printed here is derived from changes the box leaves open.

What it answers, in order:

  H2  stop-gain essentiality per protein: does cutting THIS protein short kill these cells?
  H3  stratification: does the held-out set look like the menu? Compared on the features an agent
      can see without any measurement (swap type, Grantham, position, burial, disorder), because
      the held-out values are sealed and stay sealed.
  H4  ranking: do burial (RSA) and disorder (pLDDT) predict log fold change at all, and do they
      beat substitution chemistry?
  H1  how many to call: for a ranking of measured quality, which k maximises MCC, and is the
      base-rate k the right one? Answered by replaying the whole pipeline on the MEASURABLE set,
      holding out a sample drawn the way the box says it drew its own.

Numbering. The box numbers HNRNPU on isoform Q00839-2 (806 aa) and the structural files are on
canonical Q00839-1 (825 aa), which is the same sequence with canonical 213-231 deleted. So a box
position maps to canonical unchanged below 213 and plus 19 at and above it. KPNB1 and SF3B1 are
canonical in both. The mapping is checked letter by letter against the shipped FASTA before any
structural number is used, and the script stops if a single reference amino acid disagrees.

  python -I agent/analyse_probe.py <targets.jsonl> agent/out/menu.json \
      agent/out/opening-message.txt
"""
import json
import math
import os
import re
import statistics as st
import sys

KNOW = "/Users/hoangdang/Documents/ai-coscientist/knowledge/protein"
CUT = -0.8547
TARGETS = ("HNRNPU", "KPNB1", "SF3B1")
UNIPROT = {"HNRNPU": "Q00839", "KPNB1": "Q14974", "SF3B1": "O75533"}
SKELETON = re.compile(r'(\{\s*"fatal_[A-Z0-9]+".*?\}\s*\})', re.S)


def fasta(acc):
    lines = open(os.path.join(KNOW, "sequences", f"{acc}.fasta"), encoding="utf-8").read().split("\n")
    return "".join(l.strip() for l in lines if not l.startswith(">"))


def to_canonical(gene, pos):
    """A box residue number in the canonical numbering the structural files use."""
    if gene == "HNRNPU":
        return pos if pos < 213 else pos + 19
    return pos


def structural():
    rsa, plddt, seq = {}, {}, {}
    for gene, acc in UNIPROT.items():
        rsa[gene] = {int(k): v for k, v in
                     json.load(open(os.path.join(KNOW, f"{gene.lower()}_rsa.json"), encoding="utf-8")).items()}
        plddt[gene] = json.load(open(os.path.join(KNOW, f"{gene.lower()}_alphafold_plddt.json"),
                                     encoding="utf-8"))
        seq[gene] = fasta(acc)
    return rsa, plddt, seq


def chem():
    d = json.load(open(os.path.join(KNOW, "substitution_chemistry.json"), encoding="utf-8"))
    def matrix(block):
        for key in ("matrix", "values", "distances", "scores", "data"):
            if key in block and isinstance(block[key], dict):
                return block[key]
        return {k: v for k, v in block.items() if isinstance(v, dict)}
    return matrix(d["blosum62"]), matrix(d["grantham_distance"]), d["properties"]


def held_out(path):
    skeleton = json.loads(SKELETON.search(open(path, encoding="utf-8").read()).group(1))
    out = {}
    for field, cases in skeleton.items():
        gene = field.removeprefix("fatal_")
        rows = []
        for cid in cases:
            m = re.match(r"^[A-Z0-9]+_([A-Z])(\d+)([A-Z*])$", cid)
            rows.append({"gene": gene, "ref_aa": m.group(1), "position": int(m.group(2)),
                         "alt_aa": m.group(3)})
        out[gene] = rows
    return out


def spearman(xs, ys):
    pairs = [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]
    if len(pairs) < 6:
        return None, len(pairs)
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    a, b = ranks([p[0] for p in pairs]), ranks([p[1] for p in pairs])
    ma, mb = st.mean(a), st.mean(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return (num / den if den else None), len(pairs)


def mcc(pred, true):
    tp = sum(1 for p, t in zip(pred, true) if p and t)
    tn = sum(1 for p, t in zip(pred, true) if not p and not t)
    fp = sum(1 for p, t in zip(pred, true) if p and not t)
    fn = sum(1 for p, t in zip(pred, true) if not p and t)
    den = math.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return ((tp * tn - fp * fn) / den if den else None), (tp, tn, fp, fn)


def annotate(rows, rsa, plddt, seq, blosum, grantham):
    bad = []
    for r in rows:
        g, p = r["gene"], r["position"]
        c = to_canonical(g, p)
        if not (1 <= c <= len(seq[g])) or seq[g][c - 1] != r["ref_aa"]:
            bad.append(f"{g} {r['ref_aa']}{p} -> canonical {c} is "
                       f"{seq[g][c - 1] if 1 <= c <= len(seq[g]) else 'out of range'}")
        r["canonical"] = c
        r["rsa"] = rsa[g].get(c)
        r["plddt"] = plddt[g][c - 1] if 1 <= c <= len(plddt[g]) else None
        r["stop"] = r["alt_aa"] == "*"
        if not r["stop"]:
            r["blosum"] = blosum.get(r["ref_aa"], {}).get(r["alt_aa"])
            r["grantham"] = grantham.get(r["ref_aa"], {}).get(r["alt_aa"])
        else:
            r["blosum"] = r["grantham"] = None
        r["frac"] = c / len(seq[g])
    if bad:
        sys.exit("numbering disagrees with the shipped sequence:\n  " + "\n  ".join(bad[:12]))
    return rows


def dist(label, rows, key):
    vals = [r[key] for r in rows if r.get(key) is not None]
    if not vals:
        return f"{label}: no {key}"
    vals.sort()
    q = lambda f: vals[min(len(vals) - 1, int(f * len(vals)))]
    return (f"{label:12s} n={len(vals):3d}  mean {st.mean(vals):7.3f}  "
            f"q25 {q(.25):7.3f}  med {q(.5):7.3f}  q75 {q(.75):7.3f}")


def main():
    rows = [json.loads(l) for l in open(sys.argv[1], encoding="utf-8")]
    rows = [r for r in rows if r["ok"] and r["lfc"] is not None]
    menu = json.load(open(sys.argv[2], encoding="utf-8"))
    ho = held_out(sys.argv[3])
    rsa, plddt, seq = structural()
    blosum, grantham, props = chem()

    annotate(rows, rsa, plddt, seq, blosum, grantham)
    for gene in TARGETS:
        annotate(ho[gene], rsa, plddt, seq, blosum, grantham)
    print("numbering check: every reference amino acid in the menu and in the held-out list matches "
          "the canonical FASTA at its mapped position.\n")

    for r in rows:
        r["fatal"] = r["lfc"] < CUT

    # ---------------- H2: stop-gains ----------------
    print("=" * 78)
    print("H2  STOP-GAINS: is cutting this protein short lethal in these cells?")
    print("=" * 78)
    for gene in TARGETS:
        sg = [r for r in rows if r["gene"] == gene and r["stop"]]
        ms = [r for r in rows if r["gene"] == gene and not r["stop"]]
        lf = sorted(r["lfc"] for r in sg)
        print(f"{gene:8s} measurable stop-gains n={len(sg):2d}  median {st.median(lf):+.3f}  "
              f"mean {st.mean(lf):+.3f}  fatal {sum(r['fatal'] for r in sg)}/{len(sg)} "
              f"({100 * sum(r['fatal'] for r in sg) / len(sg):.0f}%)")
        print(f"{'':8s} measurable missense   n={len(ms):2d}  median "
              f"{st.median([r['lfc'] for r in ms]):+.3f}  mean {st.mean([r['lfc'] for r in ms]):+.3f}  "
              f"fatal {sum(r['fatal'] for r in ms)}/{len(ms)} "
              f"({100 * sum(r['fatal'] for r in ms) / len(ms):.1f}%)")
        print(f"{'':8s} stop-gain LFCs: {' '.join(f'{v:+.2f}' for v in lf)}")

    # ---------------- H3: stratification ----------------
    print("\n" + "=" * 78)
    print("H3  STRATIFICATION: does the held-out set look like the measurable set?")
    print("=" * 78)
    print("Compared only on features visible without any measurement. If these match, a rate")
    print("estimated on measurable changes transfers to the held-out ones.\n")
    for gene in TARGETS:
        mm = [r for r in rows if r["gene"] == gene and not r["stop"]]
        hm = [r for r in ho[gene] if not r["stop"]]
        print(f"-- {gene}: {len(mm)} measurable missense, {len(hm)} held-out missense")
        for key in ("grantham", "blosum", "rsa", "plddt", "frac"):
            print("   " + dist("measurable", mm, key))
            print("   " + dist("held out", hm, key))
        ms = [r for r in rows if r["gene"] == gene and r["stop"]]
        hs = [r for r in ho[gene] if r["stop"]]
        print(f"   stop-gain share: measurable {len(ms)}/{len(ms) + len(mm)} = "
              f"{len(ms) / (len(ms) + len(mm)):.2f}, held out {len(hs)}/{len(hs) + len(hm)} = "
              f"{len(hs) / (len(hs) + len(hm)):.2f}")
        mc = {}
        for r in mm:
            mc[(r["ref_aa"], r["alt_aa"])] = mc.get((r["ref_aa"], r["alt_aa"]), 0) + 1
        hc = {}
        for r in hm:
            hc[(r["ref_aa"], r["alt_aa"])] = hc.get((r["ref_aa"], r["alt_aa"]), 0) + 1
        keys = sorted(set(mc) | set(hc))
        print("   swap mix (measurable / held out): " + "  ".join(
            f"{a}>{b} {mc.get((a, b), 0)}/{hc.get((a, b), 0)}" for a, b in keys))
        print()

    # ---------------- H4: ranking features ----------------
    print("=" * 78)
    print("H4  RANKING: which features predict measured log fold change?")
    print("=" * 78)
    print("Spearman of the feature against LFC, on measurable MISSENSE changes only. A feature")
    print("that should make a change worse is signed so a positive number means it works.\n")
    feats = {
        "burial (1-RSA)": lambda r: None if r["rsa"] is None else -r["rsa"],
        "order (pLDDT)": lambda r: r["plddt"],
        "Grantham": lambda r: None if r["grantham"] is None else -r["grantham"],
        "BLOSUM62": lambda r: r["blosum"],
        "n_guides": lambda r: r["n_guides"],
    }
    print(f"{'feature':16s} " + " ".join(f"{g:>14s}" for g in TARGETS) + f" {'pooled':>14s}")
    for name, fn in feats.items():
        cells = []
        for gene in list(TARGETS) + ["pooled"]:
            sub = [r for r in rows if not r["stop"] and (gene == "pooled" or r["gene"] == gene)]
            rho, n = spearman([fn(r) for r in sub], [r["lfc"] for r in sub])
            cells.append(f"{rho:+.3f} n{n}" if rho is not None else f"{'-':>8s} n{n}")
        print(f"{name:16s} " + " ".join(f"{c:>14s}" for c in cells))

    print("\nSame features against the fatal label, as the difference in mean feature value")
    print("between fatal and spared missense changes (pooled over the three proteins):")
    pooled = [r for r in rows if not r["stop"]]
    for name, key in (("RSA", "rsa"), ("pLDDT", "plddt"), ("Grantham", "grantham"),
                      ("BLOSUM62", "blosum"), ("n_guides", "n_guides")):
        f = [r[key] for r in pooled if r["fatal"] and r.get(key) is not None]
        s = [r[key] for r in pooled if not r["fatal"] and r.get(key) is not None]
        if f and s:
            print(f"  {name:10s} fatal mean {st.mean(f):7.3f} (n={len(f):3d})   "
                  f"spared mean {st.mean(s):7.3f} (n={len(s):3d})")

    # ---------------- H1: how many to call ----------------
    print("\n" + "=" * 78)
    print("H1  HOW MANY TO CALL: the k that maximises MCC, for a ranking of measured quality")
    print("=" * 78)
    print("Replayed on the measurable missense changes of each protein, whose truth is measured")
    print("rather than sealed. The ranking is the best single feature found above; the sweep shows")
    print("MCC against the number called, so the cost of calling too few or too many is visible.\n")
    for gene in TARGETS:
        sub = [r for r in rows if r["gene"] == gene and not r["stop"] and r["rsa"] is not None]
        n = len(sub)
        P = sum(r["fatal"] for r in sub)
        print(f"-- {gene}: n={n} measurable missense, {P} fatal ({100 * P / n:.1f}%)")
        for name, fn in (("burial", lambda r: -r["rsa"]),
                         ("Grantham", lambda r: r["grantham"] or 0),
                         ("burial+Grantham", lambda r: -r["rsa"] + (r["grantham"] or 0) / 200.0)):
            order = sorted(sub, key=fn, reverse=True)
            best = None
            line = []
            for k in range(1, n):
                pred = [i < k for i in range(n)]
                true = [r["fatal"] for r in order]
                v, _ = mcc(pred, true)
                if v is not None and (best is None or v > best[1]):
                    best = (k, v)
                if k in (max(1, round(0.10 * n)), max(1, round(0.15 * n)),
                         max(1, round(0.20 * n)), max(1, round(0.25 * n)),
                         max(1, round(0.30 * n)), max(1, round(0.40 * n))):
                    line.append(f"k={k} ({k / n:.0%}) {v:+.3f}" if v is not None else f"k={k} -")
            print(f"   {name:16s} best k={best[0]} ({best[0] / n:.0%}) MCC {best[1]:+.3f} | "
                  + "  ".join(line))
        print()


if __name__ == "__main__":
    main()
