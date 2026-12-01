"""Per-gene label reliability WITH confidence intervals, counting independent changes rather than pairs.
Usage: python -P disease/reliability_ci.py <guide_lfc.csv> <out_csv>

WHY THIS SUPERSEDES MY OWN D-207 PER-GENE TABLE. There I keyed replicate pairs on
(gene, editor, cell line, screen, library, change), which creates one pair PER CELL LINE for the same two
guides. Those pairs are not independent: a change measured with 2 guides in 6 editor-by-line combinations
contributed 6 "pairs" built from the same 2 sgRNAs. So my per-gene n was inflated roughly sixfold, and the
correlation also absorbed between-cell-line variance, which is biology rather than measurement error.

The honest unit is the DISTINCT AMINO-ACID CHANGE. This script estimates reliability within one
editor-by-cell-line stratum (so pairs are independent changes), averages the stratum estimates by Fisher z,
and reports a confidence interval from the number of independent changes. The point of the interval is to
show whether a per-gene reliability FLOOR - ffff-features proposed 0.2 - can be applied at all at these
counts, or whether the interval spans it and the decision would be made on noise.
"""
import csv, math, re, statistics, sys, collections

EDIT = re.compile(r"^([A-Z*])(\d+)([A-Z*])$")
guide_csv, outcsv = sys.argv[1], sys.argv[2]

groups = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open(guide_csv, encoding="utf-8")):
    if r["category"] not in ("Missense", "Nonsense"):
        continue
    eds = [EDIT.match(t.strip()) for t in r["mutation_list"].split(";")]
    eds = [(int(m.group(2)), m.group(1), m.group(3)) for m in eds if m and m.group(1) != m.group(3)]
    for e in eds:
        if e[2] == "*":
            continue
        groups[(r["gene"], r["editor"], r["cell_line"], r["screen"], r["library"], e)][r["guide_id"]].append(
            float(r["LFC"]))

# gene -> stratum -> list of (guideA, guideB) over DISTINCT changes
strata = collections.defaultdict(lambda: collections.defaultdict(list))
for k, gd in groups.items():
    gs = sorted(gd)
    if len(gs) < 2:
        continue
    strata[k[0]][(k[1], k[2], k[3], k[4])].append((statistics.mean(gd[gs[0]]), statistics.mean(gd[gs[1]])))


def pearson(xs, ys):
    n = len(xs)
    if n < 4:
        return None
    mx, my = statistics.mean(xs), statistics.mean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else None


def z(r):
    r = max(-0.999, min(0.999, r))
    return 0.5 * math.log((1 + r) / (1 - r))


def unz(v):
    return (math.exp(2 * v) - 1) / (math.exp(2 * v) + 1)


rows = []
for gene, st in sorted(strata.items()):
    ests, ns = [], []
    for key, ps in st.items():
        p = pearson([x[0] for x in ps], [x[1] for x in ps])
        if p is not None:
            ests.append(p)
            ns.append(len(ps))
    if not ests:
        continue
    n_indep = max(ns)                      # distinct changes available in one stratum
    zbar = statistics.mean(z(e) for e in ests)
    r_hat = unz(zbar)
    # CI from the number of INDEPENDENT changes, not from the number of strata-inflated pairs
    if n_indep > 3:
        se = 1 / math.sqrt(n_indep - 3)
        lo, hi = unz(zbar - 1.96 * se), unz(zbar + 1.96 * se)
    else:
        lo = hi = float("nan")
    rows.append({"gene": gene, "n_independent_changes": n_indep, "n_strata": len(ests),
                 "reliability": round(r_hat, 3), "ci_low": round(lo, 3), "ci_high": round(hi, 3),
                 "spans_0.2_floor": "YES" if (lo <= 0.2 <= hi) else "no",
                 "below_floor_confidently": "YES" if hi < 0.2 else "no",
                 "above_floor_confidently": "YES" if lo > 0.2 else "no"})

with open(outcsv, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

rows.sort(key=lambda r: r["reliability"])
print(f"{'gene':10s}{'n_chg':>6s}{'r':>8s}{'95% CI':>18s}   verdict vs a 0.2 floor")
for r in rows:
    ci = f"[{r['ci_low']:+.2f}, {r['ci_high']:+.2f}]"
    v = ("CONFIDENTLY BELOW" if r["below_floor_confidently"] == "YES" else
         "confidently above" if r["above_floor_confidently"] == "YES" else "CANNOT TELL (CI spans 0.2)")
    print(f"{r['gene']:10s}{r['n_independent_changes']:>6d}{r['reliability']:>8.3f}{ci:>18s}   {v}")
n_span = sum(1 for r in rows if r["spans_0.2_floor"] == "YES")
n_below = sum(1 for r in rows if r["below_floor_confidently"] == "YES")
n_above = sum(1 for r in rows if r["above_floor_confidently"] == "YES")
print(f"\n{len(rows)} genes: {n_above} confidently above a 0.2 floor, {n_below} confidently below, "
      f"{n_span} CANNOT BE DECIDED at these counts.")
print(f"median independent changes per gene: {statistics.median(r['n_independent_changes'] for r in rows)}")
print("wrote", outcsv)
