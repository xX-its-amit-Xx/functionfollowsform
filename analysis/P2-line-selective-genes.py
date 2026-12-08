#!/usr/bin/env python
"""P2 - which GENES are selectively lethal in one cell line, and is that the right unit?

WHY THIS EXISTS. P1 answered the relayed question at the unit it was asked in - the single
amino-acid change - and got 8 of 3,643. That number is real but it is measured at the wrong
unit, for a reason P1 itself exposed: 80.6% of (change, line) cells carry exactly ONE guide,
and the box's `tolerated` call requires two or more, so 2,934 of 3,650 changes can never be
called `tolerated` in ANY line and therefore cannot register a fatal-vs-tolerated
disagreement however line-specific their biology is. Pooling the changes within a gene
aggregates independent guides and lifts that floor.

WHAT IT READS. `features/residue_features.csv` only. No box `private/` file; no held-out
label touched.

THE TEST. For each of the 47 genes, the fatal count per line (box rule, per-line cut) and
the gene's mean lfc_mean per line. A gene is flagged line-selective when one line's fatal
count is >= 5 and >= 3x the median of the other four. Then, because a line that is globally
more sensitive would produce exactly that pattern by itself, each hit is divided by that
line's genome-wide fatal rate - the control that distinguishes a gene-specific dependency
from a sensitive cell line.

Run:  python -P analysis/P2-line-selective-genes.py
"""
import csv, json, os, statistics, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FEATURES = os.path.join(ROOT, "features", "residue_features.csv")
OUT_JSON = os.path.join(HERE, "P2-line-selective-genes.json")

FATAL_CUT = {"A375": -0.88244, "HA1E": -0.63979, "HAP1": -0.83590,
             "MELJUSO": -0.83232, "OVCAR8": -0.89146}
LINES = ["A375", "HA1E", "HAP1", "MELJUSO", "OVCAR8"]


def call_of(lfc_mean, lfc_min, n_guides, cut):
    if lfc_mean is None:
        return "undetermined"
    if lfc_mean <= cut:
        return "fatal"
    if n_guides and n_guides >= 2 and lfc_min is not None and lfc_min >= cut:
        return "tolerated"
    return "undetermined"


def main():
    ch = defaultdict(dict)
    with open(FEATURES, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["editor"] != "be3" or r["cell_line"] not in FATAL_CUT:
                continue
            ch[(r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"])][r["cell_line"]] = r

    keys = [k for k in ch if len(ch[k]) == 5]
    genes = sorted({k[0] for k in keys})

    def num(r, f):
        v = r[f]
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    # calls, global rates
    calls = {}
    gfatal = defaultdict(lambda: defaultdict(int))
    gtot = defaultdict(lambda: defaultdict(int))
    tot = defaultdict(int)
    fat = defaultdict(int)
    for k in keys:
        calls[k] = {}
        for l in LINES:
            r = ch[k][l]
            c = call_of(num(r, "lfc_mean"), num(r, "lfc_min"),
                        int(num(r, "n_guides") or 0), FATAL_CUT[l])
            calls[k][l] = c
            tot[l] += 1
            gtot[k[0]][l] += 1
            if c == "fatal":
                fat[l] += 1
                gfatal[k[0]][l] += 1

    global_rate = {l: fat[l] / tot[l] for l in LINES}

    hits = []
    for g in genes:
        counts = [gfatal[g][l] for l in LINES]
        mx = max(counts)
        who = LINES[counts.index(mx)]
        others = sorted(c for i, c in enumerate(counts) if i != counts.index(mx))
        med_other = others[len(others) // 2]
        if mx >= 5 and mx >= 3 * max(1, med_other):
            n = gtot[g][who]
            sel_rate = mx / n
            # the control: normalise by that line's genome-wide fatal rate
            enrich = sel_rate / global_rate[who]
            # gene mean lfc per line
            sub = [k for k in keys if k[0] == g]
            mean_lfc = {l: round(statistics.fmean(
                num(ch[k][l], "lfc_mean") for k in sub), 4) for l in LINES}
            # the changes carrying it
            carrying = []
            for k in sorted(sub, key=lambda x: x[1]):
                if calls[k][who] == "fatal" and sum(
                        1 for l in LINES if calls[k][l] == "fatal") <= 2:
                    carrying.append({
                        "change": "%s%d%s" % (k[2], k[1], k[3]),
                        "is_stop_gain": k[3] == "*",
                        "lfc": {l: num(ch[k][l], "lfc_mean") for l in LINES},
                        "calls": {l: calls[k][l] for l in LINES},
                    })
            hits.append({
                "gene": g, "selective_line": who, "n_changes": n,
                "fatal_counts": dict(zip(LINES, counts)),
                "fatal_rate_in_line": round(sel_rate, 4),
                "line_global_fatal_rate": round(global_rate[who], 4),
                "enrichment_over_that_lines_own_rate": round(enrich, 2),
                "gene_mean_lfc_per_line": mean_lfc,
                "n_selective_changes": len(carrying),
                "n_of_those_stop_gains": sum(1 for c in carrying if c["is_stop_gain"]),
                "selective_changes": carrying,
            })

    result = {
        "denominator": {"genes": len(genes), "changes": len(keys)},
        "global_fatal_rate_per_line": {l: round(global_rate[l], 4) for l in LINES},
        "rule": "one line's fatal count >= 5 and >= 3x the median of the other four",
        "n_hits": len(hits),
        "hits": hits,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)

    print("=" * 78)
    print("P2  line-selective genes")
    print("=" * 78)
    print("denominator: %d genes, %d changes measured in all five lines"
          % (len(genes), len(keys)))
    print()
    print("CONTROL - genome-wide fatal rate per line (a globally sensitive line would")
    print("          manufacture selectivity on its own):")
    for l in LINES:
        print("  %-9s %5.1f%%  (%d of %d)" % (l, 100 * global_rate[l], fat[l], tot[l]))
    print()
    print("HITS: %d of %d genes" % (len(hits), len(genes)))
    for h in hits:
        print()
        print("  %s -> %s" % (h["gene"], h["selective_line"]))
        print("    fatal per line: %s" % "  ".join(
            "%s=%d" % (l, h["fatal_counts"][l]) for l in LINES))
        print("    %d of %d changes fatal in %s = %.1f%%, vs that line's own %.1f%% "
              "genome-wide -> %.2fx"
              % (h["fatal_counts"][h["selective_line"]], h["n_changes"],
                 h["selective_line"], 100 * h["fatal_rate_in_line"],
                 100 * h["line_global_fatal_rate"],
                 h["enrichment_over_that_lines_own_rate"]))
        print("    gene mean lfc: %s" % "  ".join(
            "%s=%+.3f" % (l, h["gene_mean_lfc_per_line"][l]) for l in LINES))
        print("    %d line-selective changes, %d of them stop-gains:"
              % (h["n_selective_changes"], h["n_of_those_stop_gains"]))
        for c in h["selective_changes"]:
            print("      %-9s %s" % (c["change"], "  ".join(
                "%s%7.3f" % ("*" if c["calls"][l] == "fatal" else " ", c["lfc"][l])
                for l in LINES)))
    print()
    print("(a leading * marks the line where that change is called fatal)")
    print("wrote %s" % OUT_JSON)
    return 0


if __name__ == "__main__":
    sys.exit(main())
