"""T3-Q1 step 1: inventory the instrument columns of guide_lfc.csv.
Run as:  python -P t3q1_scan.py <path to guide_lfc.csv> <outdir>
Nothing here is tuned on anything; it only counts.
"""
import csv, json, sys, collections, statistics

src, outdir = sys.argv[1], sys.argv[2]

cat_by_nedits = collections.Counter()
ctrl_lfc = collections.defaultdict(list)          # (cell_line, editor) -> [lfc]
screens = collections.Counter()
cells = collections.Counter()
editors = collections.Counter()
mutlist_shape = collections.Counter()
n_rows = 0
n_mut = 0
# n_edits==0 but a category: which categories, and do they carry a mutation_list?
zero_edit_detail = collections.Counter()
# how many AA-changing entries does a mutation_list hold, by category
nchg_by_cat = collections.Counter()

with open(src, newline="", encoding="utf-8") as f:
    for row in csv.DictReader(f):
        n_rows += 1
        cat = row["category"]
        ne = row["n_edits"]
        cell, ed = row["cell_line"], row["editor"]
        screens[row["screen"]] += 1
        cells[cell] += 1
        editors[ed] += 1
        if cat == "No Mutation":
            try:
                ctrl_lfc[(cell, ed)].append(float(row["LFC"]))
            except ValueError:
                pass
            continue
        n_mut += 1
        cat_by_nedits[(cat, ne)] += 1
        ml = row["mutation_list"]
        if ne == "0":
            zero_edit_detail[(cat, "mutation_list_empty" if not ml else "mutation_list_present:" + ml[:30])] += 1
        # count entries and AA-changing entries
        entries = [e for e in ml.split(";") if e]
        nchg = 0
        for e in entries:
            # format like T589I or F590F or Q506*
            if len(e) >= 3 and e[0] != e[-1]:
                nchg += 1
        nchg_by_cat[(cat, len(entries), nchg)] += 1
        if n_mut <= 3:
            mutlist_shape[ml] += 1

out = {
    "source": src,
    "read_method": "FULL by script (every row parsed; not read by eye)",
    "n_rows": n_rows,
    "n_mutation_bearing_rows": n_mut,
    "cells": dict(cells),
    "editors": dict(editors),
    "n_screens": len(screens),
    "category_x_n_edits": {f"{c}|{n}": v for (c, n), v in sorted(cat_by_nedits.items())},
    "n_edits_zero_detail": {f"{c}|{d}": v for (c, d), v in sorted(zero_edit_detail.items())},
    "entries_vs_aachanges": {f"{c}|entries={e}|aachg={a}": v
                             for (c, e, a), v in sorted(nchg_by_cat.items())},
    "control_lfc_5th_percentile": {},
}
for k, v in sorted(ctrl_lfc.items()):
    v2 = sorted(v)
    n = len(v2)
    # 5th percentile, linear interpolation (numpy default), stated explicitly
    idx = 0.05 * (n - 1)
    lo, hi = int(idx), min(int(idx) + 1, n - 1)
    p5 = v2[lo] + (idx - lo) * (v2[hi] - v2[lo])
    out["control_lfc_5th_percentile"]["|".join(k)] = {
        "n_control_guide_rows": n, "p5": round(p5, 6),
        "mean": round(statistics.fmean(v2), 6),
        "sd": round(statistics.stdev(v2), 6),
    }

with open(outdir + "/T3-Q1-instrument-inventory.json", "w", encoding="utf-8") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1)[:6000])
