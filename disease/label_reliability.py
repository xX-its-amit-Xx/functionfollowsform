"""Split-half reliability of the screen's own labels, per gene, computed the way ffff-features established.
Usage: python -P disease/label_reliability.py <guide_lfc.csv> <out_csv>

WHY, and what was wrong before. In D-206 I estimated BRCA2 missense reliability at +0.328 from n=23 and then
generalised it to the panel, because the one-sgRNA-per-change structure is a property of the library. The
structure claim was right; the NUMBER did not generalise. ffff-features measured it at n=4,266 across all 47
genes and got 0.636 (D-307). This script recomputes it per gene so BRCA2's rank is established from our data
rather than taken on report.

THE GROUPING, which is the part that goes wrong silently. Two rows count as independent replicates of the
same amino-acid change only if they are DIFFERENT guide_ids within the SAME editor, cell line, screen and
library. My first attempt at this compared guide_id 670 against 672, which turned out to be the same sgRNA
sequence appearing in the be3 and be4 libraries under different ids - not a replicate, and sharing
measurements. The fix is to never compare across editor or screen.

Reported per gene: Pearson and Spearman split-half, the implied ceiling on a continuous correlation
(sqrt of the Pearson reliability), and the mean absolute difference between the two guides' values.
NOTE on ceilings, per ffff-features' correction: sqrt(r) bounds a CONTINUOUS correlation only. The ceiling
on a BINARY (fatal / not fatal) task is lower and is a different quantity, because thresholding discards
information near the cut; it must be measured directly as guide A's fatal call predicting guide B's, and the
two ceilings must never be set side by side. This script therefore reports both, separately labelled.
"""
import csv, math, re, statistics, sys, collections

EDIT = re.compile(r"^([A-Z*])(\d+)([A-Z*])$")
FATAL = -0.855  # D-017
guide_csv, outcsv = sys.argv[1], sys.argv[2]

# (gene, editor, cell_line, screen, library, change) -> {guide_id: [LFC]}
cells = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open(guide_csv, encoding="utf-8")):
    if r["category"] not in ("Missense", "Nonsense"):
        continue
    eds = [EDIT.match(t.strip()) for t in r["mutation_list"].split(";")]
    eds = [(int(m.group(2)), m.group(1), m.group(3)) for m in eds if m and m.group(1) != m.group(3)]
    for e in eds:
        k = (r["gene"], r["editor"], r["cell_line"], r["screen"], r["library"], e)
        cells[k][r["guide_id"]].append(float(r["LFC"]))

# build replicate pairs, strictly within one editor/cell line/screen/library
pairs = collections.defaultdict(list)   # gene -> [(a, b, is_missense)]
dupe_check = collections.Counter()
for k, gd in cells.items():
    gs = sorted(gd)
    if len(gs) < 2:
        continue
    dupe_check["groups_with_2plus_guides"] += 1
    a = statistics.mean(gd[gs[0]])
    b = statistics.mean(gd[gs[1]])
    pairs[k[0]].append((a, b, k[5][2] != "*"))


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = statistics.mean(xs), statistics.mean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else None


def spearman(xs, ys):
    def rank(v):
        s = sorted(range(len(v)), key=lambda i: v[i]); o = [0.0] * len(v); i = 0
        while i < len(s):
            j = i
            while j + 1 < len(s) and v[s[j + 1]] == v[s[i]]:
                j += 1
            for t in range(i, j + 1):
                o[s[t]] = (i + j) / 2 + 1
            i = j + 1
        return o
    return pearson(rank(xs), rank(ys))


def mcc(tp, fp, fn, tn):
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return ((tp * tn - fp * fn) / d) if d else 0.0


rows = []
allm = []
for gene, ps in sorted(pairs.items()):
    mis = [(a, b) for a, b, m in ps if m]
    allm.extend(mis)
    rec = {"gene": gene, "n_pairs_all": len(ps), "n_pairs_missense": len(mis)}
    if len(mis) >= 5:
        pr = pearson([x[0] for x in mis], [x[1] for x in mis])
        sr = spearman([x[0] for x in mis], [x[1] for x in mis])
        rec["pearson_missense"] = round(pr, 4) if pr is not None else ""
        rec["spearman_missense"] = round(sr, 4) if sr is not None else ""
        rec["ceiling_continuous"] = round(math.sqrt(pr), 4) if pr and pr > 0 else ""
        rec["mean_abs_diff"] = round(statistics.mean(abs(a - b) for a, b in mis), 4)
        tp = sum(1 for a, b in mis if a < FATAL and b < FATAL)
        fp = sum(1 for a, b in mis if a < FATAL <= b)
        fn = sum(1 for a, b in mis if b < FATAL <= a)
        tn = sum(1 for a, b in mis if a >= FATAL and b >= FATAL)
        rec["binary_disagreement"] = round((fp + fn) / len(mis), 4)
        rec["ceiling_binary_mcc"] = round(mcc(tp, fp, fn, tn), 4)
    else:
        for k in ("pearson_missense", "spearman_missense", "ceiling_continuous", "mean_abs_diff",
                  "binary_disagreement", "ceiling_binary_mcc"):
            rec[k] = ""
    rows.append(rec)

with open(outcsv, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print(f"replicate groups with >=2 distinct guide_ids inside ONE editor/cell line/screen/library: "
      f"{dupe_check['groups_with_2plus_guides']}")
print(f"missense replicate pairs, all genes pooled: {len(allm)}")
pr = pearson([x[0] for x in allm], [x[1] for x in allm])
sr = spearman([x[0] for x in allm], [x[1] for x in allm])
tp = sum(1 for a, b in allm if a < FATAL and b < FATAL)
fp = sum(1 for a, b in allm if a < FATAL <= b)
fn = sum(1 for a, b in allm if b < FATAL <= a)
tn = sum(1 for a, b in allm if a >= FATAL and b >= FATAL)
print(f"POOLED missense reliability: Pearson {pr:+.3f}, Spearman {sr:+.3f}; "
      f"ceiling on a CONTINUOUS correlation ~{math.sqrt(pr):.3f}")
print(f"POOLED binary (fatal/not) ceiling MCC {mcc(tp, fp, fn, tn):+.3f}; "
      f"guides disagree on the label {(fp+fn)/len(allm):.1%} of the time "
      f"(fatal base rate {(tp+fn)/len(allm):.1%})")
print("  NOTE: the continuous ceiling and the binary MCC ceiling are DIFFERENT quantities "
      "(ffff-features, D-307) and must not be compared with each other.")

ok = [r for r in rows if r["pearson_missense"] != ""]
ok.sort(key=lambda r: r["pearson_missense"])
print(f"\nper-gene missense reliability, {len(ok)} genes with >=5 replicate pairs (worst first):")
print(f"{'gene':10s}{'pairs':>6s}{'pearson':>9s}{'spearman':>9s}{'cont.ceil':>10s}{'binMCC':>8s}{'mean|diff|':>11s}")
for r in ok:
    print(f"{r['gene']:10s}{r['n_pairs_missense']:>6d}{r['pearson_missense']:>9.3f}"
          f"{r['spearman_missense']:>9.3f}{str(r['ceiling_continuous']):>10s}"
          f"{r['ceiling_binary_mcc']:>8.3f}{r['mean_abs_diff']:>11.3f}")
print("wrote", outcsv)
