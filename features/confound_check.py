#!/usr/bin/env python
"""Control any per-gene comparison for protein length before believing it.

WHY THIS EXISTS. Two streams published a spurious anti-correlation today and both
had the same cause. Protein length drives at least four per-gene properties at
once:

  - AlphaFold confidence DOWN - a long protein has more disordered stretches, and
    disorder is exactly what the model reports low confidence on.
  - targetable residues UP - more residues means more guides and more measured
    changes, simply because there is more protein to aim at.
  - therefore replicated changes UP, which is what decides whether a gene's label
    reliability can be ESTABLISHED at all (not whether it is high).
  - ClinVar richness UP - a longer gene accumulates more catalogued variants.

So length manufactures apparent trade-offs between structure quality, label
reliability and disease annotation that are not trade-offs at all: one common cause
producing several apparent inversions. The features stream read this as "the
panel's quality axes are anti-correlated" (D-310, withdrawn) and the cases stream
read a correlation of -0.881 between ClinVar richness and structural confidence as
a real inversion (their D-203, withdrawn; it fell to -0.594 and non-significance
once length was controlled).

WHAT A PARTIAL CORRELATION DOES. To ask whether x and y are related beyond what
length explains, remove from each the part that length predicts - regress x on
length and keep the residual, do the same for y - and correlate the residuals.
Equivalently, in one step:

    r(x,y | L) = (r_xy - r_xL * r_yL) / sqrt((1 - r_xL^2) * (1 - r_yL^2))

If a strong raw correlation collapses towards zero under that, length was the
explanation. This is the cheapest possible guard against the error, and it is
mechanical: it takes two per-gene columns and tells you whether to believe them.

Usage:  python features/confound_check.py
        (runs the checks this project actually needs; import `partial` to add more)
Reads:  features/residue_features.csv, features/reliability_ci.json,
        features/interface_residues.json
Writes: features/confound_check.json, features/confound_check.md
"""
import csv
import json
import math
import os
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PLDDT_MIN = 70.0
TRIVIAL = {"Chain", "Region", "Topological domain", "Compositional bias",
           "Alternative sequence", "Sequence conflict", "Beta strand", "Helix",
           "Turn", "Coiled coil", "Signal", "Propeptide"}


def pearson(xs, ys):
    if len(xs) < 3:
        return None
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    dy = math.sqrt(sum((b - my) ** 2 for b in ys))
    return None if dx == 0 or dy == 0 else num / (dx * dy)


def spearman(xs, ys):
    def rk(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    return pearson(rk(xs), rk(ys))


def partial(xs, ys, zs, rank=True):
    """Correlation of x and y controlling for z. Rank-based by default, since none
    of these relationships should be assumed linear."""
    f = spearman if rank else pearson
    rxy, rxz, ryz = f(xs, ys), f(xs, zs), f(ys, zs)
    if None in (rxy, rxz, ryz):
        return None
    den = math.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
    if den == 0:
        return None
    return {"raw": round(rxy, 4), "x_vs_length": round(rxz, 4),
            "y_vs_length": round(ryz, 4),
            "partial_controlling_length": round((rxy - rxz * ryz) / den, 4),
            "n": len(xs)}


def t_stat(r, n):
    if r is None or n < 4 or abs(r) >= 1:
        return None
    return round(r * math.sqrt((n - 3) / (1 - r ** 2)), 3)


def main():
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "residue_features.csv"),
                                           newline=""))
            if r["editor"] == "be3" and r["cell_line"] == "HAP1"]
    rel = json.load(open(os.path.join(HERE, "reliability_ci.json")))["per_gene"]
    ifc = json.load(open(os.path.join(HERE, "interface_residues.json")))["genes"]

    by = defaultdict(list)
    for r in rows:
        by[r["gene"]].append(r)

    def functional(r):
        t = {x for x in (r.get("uniprot_feature_types") or "").split(";") if x}
        return bool(t - TRIVIAL)

    genes, length, conf_frac, ann_frac, n_changes = [], [], [], [], []
    n_rep, rel_r, n_iface, iface_frac = [], [], [], []
    for g, rs in sorted(by.items()):
        n = len(rs)
        genes.append(g)
        length.append(float(rs[0]["protein_length"]))
        conf_frac.append(sum(1 for r in rs
                             if r["plddt"] and float(r["plddt"]) >= PLDDT_MIN) / n)
        ann_frac.append(sum(1 for r in rs if functional(r)) / n)
        n_changes.append(n)
        rv = rel.get(g, {})
        n_rep.append(float(rv.get("n_distinct_changes_with_2plus_guides") or 0))
        rel_r.append(float(rv.get("best_powered_reliability")
                           if rv.get("best_powered_reliability") is not None else 0.0))
        iv = ifc.get(g, {})
        n_iface.append(float(iv.get("n_partners_biological") or 0))
        iface_frac.append((iv.get("measured_position_hits", {}) or {})
                          .get("biological_interface", 0) / max(1, n))

    CHECKS = [
        ("confident structure fraction", conf_frac, "reliability (best-powered line)", rel_r),
        ("confident structure fraction", conf_frac, "replicated changes available", n_rep),
        ("confident structure fraction", conf_frac, "functional annotation fraction", ann_frac),
        ("biological partners known", n_iface, "reliability (best-powered line)", rel_r),
        ("biological partners known", n_iface, "confident structure fraction", conf_frac),
        ("interface fraction of measured positions", iface_frac,
         "confident structure fraction", conf_frac),
        ("replicated changes available", n_rep, "reliability (best-powered line)", rel_r),
    ]

    out = {"_meta": {
        "confound": "protein length",
        "why": "length drives AlphaFold confidence DOWN, targetable residues UP, "
               "therefore replicated changes UP (which decides whether reliability "
               "can be ESTABLISHED), and ClinVar richness UP - so it manufactures "
               "apparent trade-offs that are one common cause",
        "method": "Spearman partial correlation: r(x,y|L) = (rxy - rxL*ryL) / "
                  "sqrt((1-rxL^2)(1-ryL^2))",
        "n_genes": len(genes),
        "one_cell_line": "be3/HAP1",
        "caveat": "with ~47 genes these are descriptive; a partial correlation also "
                  "assumes length is measured without error, which it is",
    }, "length_vs_each_property": {}, "checks": {}}

    for name, v in [("confident structure fraction", conf_frac),
                    ("functional annotation fraction", ann_frac),
                    ("number of measured changes", [float(x) for x in n_changes]),
                    ("replicated changes available", n_rep),
                    ("reliability (best-powered line)", rel_r),
                    ("biological partners known", n_iface)]:
        r = spearman(length, v)
        out["length_vs_each_property"][name] = {
            "spearman_vs_length": None if r is None else round(r, 4),
            "t": t_stat(r, len(genes))}

    for xn, xv, yn, yv in CHECKS:
        p = partial(xv, yv, length)
        if p is None:
            continue
        p["t_raw"] = t_stat(p["raw"], p["n"])
        p["t_partial"] = t_stat(p["partial_controlling_length"], p["n"])
        p["verdict"] = ("length explains it" if abs(p["partial_controlling_length"])
                        < abs(p["raw"]) * 0.6 else "survives controlling for length")
        out["checks"][f"{xn} x {yn}"] = p

    with open(os.path.join(HERE, "confound_check.json"), "w") as f:
        json.dump(out, f, indent=1)

    L = ["# Protein length is a confound. Control for it before believing a per-gene comparison.", "",
         "Two streams published a spurious anti-correlation today and both had the same cause.",
         "**Protein length drives at least four per-gene properties at once:**", "",
         "- **AlphaFold confidence DOWN** — a long protein has more disordered stretches, and disorder is",
         "  exactly what the model reports low confidence on.",
         "- **targetable residues UP** — more protein means more guides and more measured changes.",
         "- therefore **replicated changes UP**, which decides whether a gene's label reliability can be",
         "  *established* at all (a different thing from whether it is high).",
         "- **ClinVar richness UP** — a longer gene accumulates more catalogued variants.", "",
         "So length manufactures apparent trade-offs between structure quality, label reliability and",
         "disease annotation that are not trade-offs at all: one common cause, several apparent inversions.",
         "This stream read it as \"the quality axes are anti-correlated\" (D-310, withdrawn); the cases",
         "stream read −0.881 between ClinVar richness and structural confidence as a real inversion (their",
         "D-203, withdrawn — it fell to −0.594 and non-significance once length was controlled).", "",
         "## What a partial correlation does", "",
         "To ask whether x and y are related *beyond* what length explains, remove from each the part length",
         "predicts — regress x on length and keep the residual, same for y — and correlate the residuals.",
         "In one step:", "",
         "```", "r(x,y | L) = (r_xy − r_xL · r_yL) / sqrt((1 − r_xL²)(1 − r_yL²))", "```", "",
         "If a strong raw correlation collapses towards zero under that, length was the explanation.", "",
         f"All figures below: **{len(genes)} genes**, one cell line (be3/HAP1), Spearman throughout since",
         "none of these relationships should be assumed linear.", "",
         "## How strongly length predicts each property", "",
         "| property | Spearman vs length | t |", "|---|---|---|"]
    for k, v in out["length_vs_each_property"].items():
        L.append(f"| {k} | {v['spearman_vs_length']:+.3f} | {v['t']} |")
    L += ["", "## Per-gene comparisons, raw and controlled", "",
          "| comparison | raw | x vs length | y vs length | **partial** | t raw | t partial | verdict |",
          "|---|---|---|---|---|---|---|---|"]
    for k, v in out["checks"].items():
        L.append(f"| {k} | {v['raw']:+.3f} | {v['x_vs_length']:+.3f} | "
                 f"{v['y_vs_length']:+.3f} | **{v['partial_controlling_length']:+.3f}** | "
                 f"{v['t_raw']} | {v['t_partial']} | {v['verdict']} |")
    L += ["", "## How to use this", "",
          "`residue_features.csv` now carries `protein_length` and `n_distinct_changes_in_gene` on every",
          "row, so any per-gene comparison can be controlled without recomputing anything. Import `partial`",
          "from this module and pass the two per-gene columns plus length. **A per-gene claim in this",
          "project should not be reported without it.**", ""]
    with open(os.path.join(HERE, "confound_check.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(json.dumps(out["length_vs_each_property"], indent=1))
    print(json.dumps(out["checks"], indent=1))


if __name__ == "__main__":
    main()
