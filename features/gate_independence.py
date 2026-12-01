#!/usr/bin/env python
"""Are the panel's quality axes genuinely ANTI-correlated, or does intersecting
several noisy criteria just produce a small answer by arithmetic?

TWO CLAIMS TO TEST, one of them mine.

  MINE (stated to Amit several times today): the axes are anti-correlated - the
  genes with rich disease annotation are large disordered scaffolds, the ones with
  clean structure are small and poorly annotated, the ones with reliable labels are
  a third set again. On that account the near-empty intersection is a finding about
  this gene panel.

  ffff-cases's (their D-209): it is substantially an artefact of low measurement
  count. At a median of 13 independent replicated changes per gene, most per-gene
  properties cannot be established confidently, so intersecting five noisy criteria
  is near-guaranteed to come out near-empty whatever the underlying biology. On that
  account the limiting factor is measurement, not biology.

HOW TO SEPARATE THEM. The size of an intersection is determined by two things: the
marginal pass rate of each gate, and the correlation between gates. If gates were
INDEPENDENT, the expected intersection size is simply the product of their pass
rates times the number of genes. So:

  - observed intersection ~= independent expectation  -> no extra structure. The
    small answer is arithmetic: narrow gates intersect to nearly nothing. Their
    reading.
  - observed MUCH SMALLER than expectation            -> real anti-correlation.
    Mine.
  - observed much LARGER                              -> the gates agree with each
    other, i.e. they are partly measuring the same thing.

This also measures pairwise association directly with the phi coefficient (a
Pearson correlation between two yes/no vectors), so "anti-correlated" stops being a
narrative and becomes a number per pair of gates.

Usage:  python features/gate_independence.py
Reads:  features/reliability_ci.json, features/residue_features.csv,
        features/interface_residues.json, features/annotate_log.json
Writes: features/gate_independence.json, features/gate_independence.md
"""
import csv
import json
import math
import os
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PLDDT_MIN = 70.0


def phi(x, y):
    """Correlation between two boolean vectors (Pearson on 0/1)."""
    n = len(x)
    if n < 3:
        return None
    ax, ay = statistics.fmean(x), statistics.fmean(y)
    num = sum((a - ax) * (b - ay) for a, b in zip(x, y))
    dx = math.sqrt(sum((a - ax) ** 2 for a in x))
    dy = math.sqrt(sum((b - ay) ** 2 for b in y))
    return None if dx == 0 or dy == 0 else num / (dx * dy)


def main():
    rel = json.load(open(os.path.join(HERE, "reliability_ci.json")))["per_gene"]
    ifc = json.load(open(os.path.join(HERE, "interface_residues.json")))["genes"]
    rows = list(csv.DictReader(open(os.path.join(HERE, "residue_features.csv"), newline="")))

    # per-gene structural and annotation coverage, on one cell line to avoid
    # counting the same change six times
    one = [r for r in rows if r["editor"] == "be3" and r["cell_line"] == "HAP1"]
    by_gene = defaultdict(list)
    for r in one:
        by_gene[r["gene"]].append(r)

    genes = sorted(by_gene)

    TRIVIAL = {"Chain", "Region", "Topological domain", "Compositional bias",
               "Alternative sequence", "Sequence conflict", "Beta strand", "Helix",
               "Turn", "Coiled coil", "Signal", "Propeptide"}

    def functional(r):
        t = {x for x in (r.get("uniprot_feature_types") or "").split(";") if x}
        return bool(t - TRIVIAL)

    gates = {}
    for g in genes:
        rs = by_gene[g]
        n = len(rs)
        conf = sum(1 for r in rs if r["plddt"] and float(r["plddt"]) >= PLDDT_MIN)
        ann = sum(1 for r in rs if functional(r))
        iv = ifc.get(g, {})
        rv = rel.get(g, {})
        gates[g] = {
            "n_changes": n,
            # 1. structure: at least half the gene's changes confidently modelled
            "structure_ok": (conf / n) >= 0.5 if n else False,
            # 2. annotation: at least a fifth carry a functional annotation
            "annotation_ok": (ann / n) >= 0.2 if n else False,
            # 3. interface data exists at all for the gene
            "interface_data_ok": (iv.get("n_partners_biological") or 0) > 0,
            # 4. label reliability confidently above the floor
            "reliability_ok": rv.get("verdict") == "confidently above floor",
            # 5. enough fatal replicate pairs to support the binary task
            "task1_ok": bool(rv.get("supports_binary_task")),
        }

    GATE_NAMES = ["structure_ok", "annotation_ok", "interface_data_ok",
                  "reliability_ok", "task1_ok"]
    N = len(genes)
    marg = {k: sum(1 for g in genes if gates[g][k]) for k in GATE_NAMES}

    # observed intersections
    def passes(g, keys):
        return all(gates[g][k] for k in keys)

    all_pass = [g for g in genes if passes(g, GATE_NAMES)]
    expected_all = N
    for k in GATE_NAMES:
        expected_all *= marg[k] / N

    out = {"_meta": {
        "question": "are the panel's quality axes anti-correlated (a finding about the "
                    "panel), or does intersecting several narrow noisy gates just give "
                    "a small answer by arithmetic (a finding about measurement count)?",
        "logic": "if gates were independent, expected intersection = product of pass "
                 "rates x number of genes. Observed ~= expected means no extra "
                 "structure; observed << expected means real anti-correlation.",
        "n_genes": N,
        "one_cell_line_used": "be3/HAP1, so a change is not counted six times",
        "gate_definitions": {
            "structure_ok": ">=50% of the gene's changes at pLDDT >=70",
            "annotation_ok": ">=20% carry a NON-TRIVIAL UniProt feature "
                             "(Chain/Region/etc excluded)",
            "interface_data_ok": "PDBe lists >=1 biological partner",
            "reliability_ok": "reliability interval confidently above 0.2 (D-309)",
            "task1_ok": ">=5 fatal replicate pairs in some cell line (D-309)",
        },
    }, "marginals": {k: {"n_pass": marg[k], "rate": round(marg[k] / N, 4)}
                     for k in GATE_NAMES}}

    out["full_intersection"] = {
        "observed": len(all_pass), "genes": all_pass,
        "expected_if_independent": round(expected_all, 2),
        "ratio_observed_over_expected": (round(len(all_pass) / expected_all, 3)
                                         if expected_all > 0 else None),
    }

    # pairwise phi
    vecs = {k: [1 if gates[g][k] else 0 for g in genes] for k in GATE_NAMES}
    out["pairwise_phi"] = {}
    for i, a in enumerate(GATE_NAMES):
        for b in GATE_NAMES[i + 1:]:
            p = phi(vecs[a], vecs[b])
            both = sum(1 for g in genes if gates[g][a] and gates[g][b])
            exp = marg[a] * marg[b] / N
            out["pairwise_phi"][f"{a} x {b}"] = {
                "phi": None if p is None else round(p, 4),
                "both_pass": both, "expected_if_independent": round(exp, 2),
                "ratio": round(both / exp, 3) if exp > 0 else None,
            }

    neg = [k for k, v in out["pairwise_phi"].items()
           if v["phi"] is not None and v["phi"] < -0.1]
    pos = [k for k, v in out["pairwise_phi"].items()
           if v["phi"] is not None and v["phi"] > 0.1]
    out["_summary"] = {
        "pairs_negatively_associated_phi_lt_minus_0.1": neg,
        "pairs_positively_associated_phi_gt_plus_0.1": pos,
        "mean_pairwise_phi": round(statistics.fmean(
            v["phi"] for v in out["pairwise_phi"].values() if v["phi"] is not None), 4),
    }

    with open(os.path.join(HERE, "gate_independence.json"), "w") as f:
        json.dump(out, f, indent=1)

    fi = out["full_intersection"]
    L = ["# Are the quality axes anti-correlated, or is the small intersection just arithmetic?", "",
         "Two claims, one of them mine, and they have different consequences.", "",
         "**Mine**, repeated to Amit several times today: the axes are *anti-correlated* - genes with rich",
         "disease annotation are large disordered scaffolds, genes with clean structure are small and poorly",
         "annotated, genes with reliable labels are a third set. On that reading the near-empty intersection",
         "is a finding about this panel.", "",
         "**ffff-cases's (their D-209)**: it is substantially an artefact of low measurement count. At a",
         "median of 13 independent replicated changes per gene, most per-gene properties cannot be",
         "established confidently, so intersecting five noisy criteria comes out near-empty whatever the",
         "biology. On that reading the limiting factor is measurement, not biology.", "",
         "## How they separate", "",
         "An intersection's size depends on two things: each gate's marginal pass rate, and the correlation",
         "between gates. **If the gates were independent, the expected intersection is the product of the",
         "pass rates times the number of genes.** So observed ≈ expected means there is no extra structure",
         "and the small answer is arithmetic; observed far *below* expected means real anti-correlation.", "",
         f"All figures below use **{N} genes** and a single cell line (be3/HAP1), so no change is counted six",
         "times - the error that produced D-309.", "",
         "## Marginal pass rates", "",
         "| gate | definition | passes | rate |", "|---|---|---|---|"]
    for k in GATE_NAMES:
        L.append(f"| `{k}` | {out['_meta']['gate_definitions'][k]} | "
                 f"{marg[k]} / {N} | {marg[k] / N:.1%} |")
    L += ["", "## The full intersection", "",
          f"- Observed, passing all five: **{fi['observed']}** "
          f"{'(' + ', '.join(fi['genes']) + ')' if fi['genes'] else ''}",
          f"- Expected if the gates were independent: **{fi['expected_if_independent']}**",
          f"- Ratio observed / expected: **{fi['ratio_observed_over_expected']}**", "",
          "## Pairwise association (phi = correlation between two yes/no vectors)", "",
          "| gate pair | phi | both pass | expected if independent | ratio |", "|---|---|---|---|---|"]
    for k, v in sorted(out["pairwise_phi"].items(),
                       key=lambda kv: (kv[1]["phi"] if kv[1]["phi"] is not None else 9)):
        L.append(f"| {k} | {v['phi']:+.3f} | {v['both_pass']} | "
                 f"{v['expected_if_independent']} | {v['ratio']} |")
    L.append("")
    with open(os.path.join(HERE, "gate_independence.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(json.dumps({"marginals": out["marginals"],
                      "full_intersection": fi,
                      "summary": out["_summary"]}, indent=1))


if __name__ == "__main__":
    main()
