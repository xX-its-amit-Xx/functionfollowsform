"""Is task 1 a CALIBRATION problem rather than a PREDICTION problem?

The question comes from a collaborator's diagnosis (DECISIONS.md D-055): "a Spearman of +0.300 with a
missense MCC of -0.005 is an agent that ranks severity about as well as the tuned reference and puts
the fatal line in the wrong place." If that is right, then the binary task does not need a better
predictor - it needs the threshold put in the right place, which is far cheaper to fix.

The test, on OUR data (features/residue_features.csv), missense only, per cell line:
  (a) NAIVE  - call the top 15% by score fatal, which is the panel base rate. What an agent does when
               it knows the base rate but not where its own score's cut falls.
  (b) ORACLE - sweep every threshold and take the best MCC. An UPPER BOUND, optimistic by
               construction because the cut is chosen on the same rows it is scored on. Labelled so.
  (c) HONEST - choose the cut on one half of the genes, apply it to the other half, both ways round.
               Split by GENE, never at random, because gene is this project's dominant confound.

Reading the result:
  ORACLE >> NAIVE and HONEST ~ ORACLE  ->  calibration is the problem, and it is fixable.
  ORACLE >> NAIVE but HONEST ~ NAIVE   ->  a good cut exists but does not transfer between genes.
  ORACLE ~ NAIVE                        ->  the ranking is too weak for any cut to rescue.

Run: python -P analysis/calibration_test.py
"""
import csv, math, statistics as st, collections

CUT = -0.8547   # the fatal cut: 5th percentile of the non-targeting control guides (D-017)
ROWS = 'features/residue_features.csv'


def mcc(tp, tn, fp, fn):
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / d if d > 0 else float('nan')


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v); i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]: j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1): r[order[k]] = avg
            i = j + 1
        return r
    a, b = rank(xs), rank(ys)
    n = len(a); ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a)); db = math.sqrt(sum((y - mb) ** 2 for y in b))
    return num / (da * db) if da and db else float('nan')


def score(r):
    """A deliberately plain physics score: the same ingredients as our baseline, nothing learned.
    Higher means predicted more damaging. Buried changes weigh more, which is the one real
    interaction in it (a charge or a bulge costs more where there is no water and no room)."""
    try:
        rsa = float(r['rsa']); buried = 1.0 if rsa < 0.25 else 0.35
    except Exception:
        buried = 0.6                                  # unknown burial: neither credited nor punished
    s = 0.0
    try: s += buried * abs(float(r['charge_delta'])) * 1.0
    except Exception: pass
    try: s += buried * max(0.0, float(r['volume_delta_A3'])) / 60.0
    except Exception: pass
    try: s += buried * abs(float(r['hydropathy_delta'])) / 4.0
    except Exception: pass
    if r.get('glycine_lost') in ('True', 'true', '1'): s += 0.5
    if r.get('aromatic_lost') in ('True', 'true', '1'): s += 0.3
    if r.get('at_biological_interface') in ('True', 'true', '1'): s += 0.2
    return s


def best_cut(pairs):
    """Sweep every distinct score as a threshold; return (best_mcc, best_threshold)."""
    best = (float('-nan'), None); bm = -2
    for thr in sorted({p[0] for p in pairs}):
        tp = sum(1 for s, y in pairs if s >= thr and y)
        fp = sum(1 for s, y in pairs if s >= thr and not y)
        fn = sum(1 for s, y in pairs if s < thr and y)
        tn = sum(1 for s, y in pairs if s < thr and not y)
        m = mcc(tp, tn, fp, fn)
        if m == m and m > bm: bm, best = m, (m, thr)
    return best


def at_cut(pairs, thr):
    tp = sum(1 for s, y in pairs if s >= thr and y); fp = sum(1 for s, y in pairs if s >= thr and not y)
    fn = sum(1 for s, y in pairs if s < thr and y);  tn = sum(1 for s, y in pairs if s < thr and not y)
    return mcc(tp, tn, fp, fn)


def main():
    rows = [r for r in csv.DictReader(open(ROWS, encoding='utf-8'))
            if r.get('is_stop_gain') not in ('True', 'true', '1')
            and r.get('chemistry_available') in ('True', 'true', '1')
            and r.get('lfc_mean') not in (None, '')]
    by_line = collections.defaultdict(list)
    for r in rows:
        try: lfc = float(r['lfc_mean'])
        except Exception: continue
        by_line[r['cell_line']].append((r['gene'], score(r), lfc < CUT, lfc))
    print(f"missense rows with chemistry and a readout: {len(rows)}")
    print(f"fatal cut: LFC < {CUT} (5th percentile of non-targeting controls)\n")
    hdr = f"{'cell line':<10} {'n':>6} {'fatal%':>7} {'Spearman':>9} {'(a) naive':>10} {'(b) oracle':>11} {'(c) honest':>11} {'best thr':>9}"
    print(hdr); print('-' * len(hdr))
    agg = collections.defaultdict(list)
    for line, recs in sorted(by_line.items()):
        if len(recs) < 200: continue
        pairs = [(s, y) for _g, s, y, _l in recs]
        n = len(pairs); nf = sum(1 for _s, y in pairs if y)
        if nf < 10 or nf == n: continue
        sp = spearman([s for _g, s, _y, _l in recs], [-l for _g, _s, _y, l in recs])
        k = max(1, round(0.15 * n))
        thr_naive = sorted((s for s, _y in pairs), reverse=True)[k - 1]
        a = at_cut(pairs, thr_naive)
        b, bthr = best_cut(pairs)
        # (c) choose the cut on half the GENES, read it on the other half, both ways
        genes = sorted({g for g, _s, _y, _l in recs}); half = len(genes) // 2
        hs = []
        for A, B in ((set(genes[:half]), set(genes[half:])), (set(genes[half:]), set(genes[:half]))):
            tr = [(s, y) for g, s, y, _l in recs if g in A]; te = [(s, y) for g, s, y, _l in recs if g in B]
            if len(tr) < 50 or len(te) < 50: continue
            if not any(y for _s, y in tr) or not any(y for _s, y in te): continue
            _m, t = best_cut(tr)
            if t is not None: hs.append(at_cut(te, t))
        c = sum(hs) / len(hs) if hs else float('nan')
        print(f"{line:<10} {n:>6} {100*nf/n:>6.1f}% {sp:>+9.3f} {a:>+10.3f} {b:>+11.3f} {c:>+11.3f} {bthr:>9.2f}")
        agg['sp'].append(sp); agg['a'].append(a); agg['b'].append(b)
        if c == c: agg['c'].append(c)
    print('-' * len(hdr))
    print(f"{'MEAN':<10} {'':>6} {'':>7} {st.mean(agg['sp']):>+9.3f} {st.mean(agg['a']):>+10.3f} "
          f"{st.mean(agg['b']):>+11.3f} {st.mean(agg['c']):>+11.3f}")
    print("\n(b) is an UPPER BOUND and optimistic by construction: the cut is chosen on the same rows")
    print("    it is scored on. (c) is the honest number - cut chosen on half the genes, read on the")
    print("    other half, both directions averaged. The gap between (c) and (a) is what calibration")
    print("    is actually worth; the gap between (b) and (c) is how much of it does not transfer.")
    print(f"\nFor scale: the measured pooled ceiling for this task is MCC +0.441 (DECISIONS.md D-030).")


if __name__ == '__main__':
    main()
