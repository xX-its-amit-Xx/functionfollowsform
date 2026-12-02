"""The tick-4 test again, with a STRONG ranking and the cut expressed the way it transfers.

Two changes from analysis/calibration_test.py, both taken from reading a collaborator's
agent/nested_eval.py (DECISIONS.md D-055, D-056):

1. THE RANKING. Their severity estimate is not chemistry, it is a NEIGHBOUR term: the
   guide-weighted mean log fold change of the measured changes within W residues, shrunk towards the
   gene's own mean, and used as a deviation from that mean (nb - M in their nb_term). The biology is
   that a residue sitting in a stretch where other changes deplete is itself likely to deplete -
   functional regions are contiguous along the chain because a binding surface, a catalytic pocket or
   a buried core is a patch of sequence, not a scattering of single residues. This is a ranking an
   agent can actually build inside the box by spending its budget, which is why it is the right one
   to test.

2. THE CUT. Their cfg["frac"] calls the top fraction of the ranking fatal (FRACS 0.20 to 0.45), a
   RANK fraction rather than an absolute threshold. Tick 4 found absolute best thresholds ranging
   1.04 to 2.34 across cell lines - which is exactly why an absolute cut cannot transfer and a rank
   fraction can. Testing it as a fraction is the honest form of the calibration question.

Self-exclusion is reported two ways, because the difference is the whole credibility of the number:
  SELF    - a change's own measurement is excluded, but OTHER substitutions at the SAME residue count.
            Legitimate (an agent can buy them) and highly informative.
  POSITION- the entire residue is excluded, so only genuinely neighbouring residues inform it.
The gap between them is how much of the signal is "the same residue, measured differently" rather
than "this region is sensitive".

Run: python -P analysis/neighbour_calibration.py
"""
import csv, math, statistics as st, collections

CUT = -0.8547
ROWS = 'features/residue_features.csv'
WINDOWS = (5, 10, 18)     # 18 is the neighbour budget their shipped preamble measures
LAM = 1.0                 # shrink towards the gene mean, their cfg["lam"]
FRACS = tuple(round(0.05 + 0.025 * i, 3) for i in range(17))   # 0.05 .. 0.45


def mcc_counts(tp, tn, fp, fn):
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / d if d > 0 else float('nan')


def mcc_at_frac(scored, frac):
    """scored: list of (score, is_fatal). Call the top `frac` of the ranking fatal."""
    n = len(scored)
    k = max(1, min(n - 1, round(frac * n)))
    order = sorted(range(n), key=lambda i: -scored[i][0])
    call = set(order[:k])
    tp = sum(1 for i in call if scored[i][1]); fp = k - tp
    P = sum(1 for _s, y in scored if y)
    fn = P - tp; tn = n - k - fn
    return mcc_counts(tp, tn, fp, fn)


def spearman(xs, ys):
    def rank(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0]*len(v); i = 0
        while i < len(o):
            j = i
            while j+1 < len(o) and v[o[j+1]] == v[o[i]]: j += 1
            a = (i+j)/2 + 1
            for t in range(i, j+1): r[o[t]] = a
            i = j+1
        return r
    a, b = rank(xs), rank(ys); n = len(a)
    ma, mb = sum(a)/n, sum(b)/n
    num = sum((x-ma)*(y-mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x-ma)**2 for x in a)); db = math.sqrt(sum((y-mb)**2 for y in b))
    return num/(da*db) if da and db else float('nan')


def neighbour_scores(recs, W, exclude_position):
    """recs: list of dicts with pos, lfc, ng. Returns a severity score per record.
    Severity is -(nb - M): a neighbourhood more depleted than the gene's mean is more severe."""
    M = sum(r['lfc'] for r in recs) / len(recs)
    out = []
    for i, r in enumerate(recs):
        num = den = 0.0
        for j, s in enumerate(recs):
            if i == j: continue
            d = abs(s['pos'] - r['pos'])
            if d > W: continue
            if exclude_position and d == 0: continue
            w = max(0.0, 1.0 - d / (W + 1.0))        # their linear kernel
            num += w * s['lfc']; den += w
        nb = (num + LAM * M) / (den + LAM)            # their shrinkage towards the gene mean
        out.append(-(nb - M))
    return out, M


def main():
    raw = collections.defaultdict(list)
    for r in csv.DictReader(open(ROWS, encoding='utf-8')):
        if r.get('is_stop_gain') in ('True','true','1'): continue
        try: lfc = float(r['lfc_mean']); pos = int(float(r['canonical_position'] or r['position']))
        except Exception: continue
        try: ng = float(r['n_guides'] or 1)
        except Exception: ng = 1.0
        raw[(r['cell_line'], r['gene'])].append(dict(pos=pos, lfc=lfc, ng=ng, fatal=lfc < CUT))
    by_line = collections.defaultdict(list)
    for (line, gene), recs in raw.items():
        by_line[line].append((gene, recs))
    print(f"fatal cut: LFC < {CUT}; windows {WINDOWS}; cut swept as a RANK FRACTION {FRACS[0]}..{FRACS[-1]}")
    print("severity = -(neighbour mean - gene mean), their kernel and shrinkage\n")

    for excl in (False, True):
        tag = 'POSITION excluded (only other residues inform)' if excl else 'SELF excluded (same-residue substitutions still count)'
        print(f"--- {tag} ---")
        hdr = (f"{'cell line':<10} {'W':>3} {'n':>6} {'Spearman':>9} {'(a) 15%':>9} "
               f"{'(b) best frac':>14} {'(c) honest':>11} {'best f':>7}")
        print(hdr); print('-'*len(hdr))
        agg = collections.defaultdict(lambda: collections.defaultdict(list))
        for line, genes in sorted(by_line.items()):
            for W in WINDOWS:
                scored, sp_x, sp_y, gene_of = [], [], [], []
                for gene, recs in genes:
                    if len(recs) < 8: continue
                    sc, _M = neighbour_scores(recs, W, excl)
                    for s, r in zip(sc, recs):
                        scored.append((s, r['fatal'])); sp_x.append(s); sp_y.append(-r['lfc'])
                        gene_of.append(gene)
                if len(scored) < 200: continue
                P = sum(1 for _s, y in scored if y)
                if P < 10 or P == len(scored): continue
                sp = spearman(sp_x, sp_y)
                a = mcc_at_frac(scored, 0.15)
                bf, b = max(((f, mcc_at_frac(scored, f)) for f in FRACS), key=lambda t: (t[1] if t[1]==t[1] else -2))
                gs = sorted({g for g in gene_of}); half = len(gs)//2
                hs = []
                for A, B in ((set(gs[:half]), set(gs[half:])), (set(gs[half:]), set(gs[:half]))):
                    tr = [s for s, g in zip(scored, gene_of) if g in A]
                    te = [s for s, g in zip(scored, gene_of) if g in B]
                    if len(tr) < 50 or len(te) < 50: continue
                    if not any(y for _s, y in tr) or not any(y for _s, y in te): continue
                    f_tr = max(FRACS, key=lambda f: (lambda m: m if m == m else -2)(mcc_at_frac(tr, f)))
                    hs.append(mcc_at_frac(te, f_tr))
                c = sum(hs)/len(hs) if hs else float('nan')
                print(f"{line:<10} {W:>3} {len(scored):>6} {sp:>+9.3f} {a:>+9.3f} {b:>+14.3f} {c:>+11.3f} {bf:>7.3f}")
                agg[W]['sp'].append(sp); agg[W]['a'].append(a); agg[W]['b'].append(b)
                if c == c: agg[W]['c'].append(c)
        print('-'*len(hdr))
        for W in WINDOWS:
            if not agg[W]['sp']: continue
            print(f"{'MEAN':<10} {W:>3} {'':>6} {st.mean(agg[W]['sp']):>+9.3f} {st.mean(agg[W]['a']):>+9.3f} "
                  f"{st.mean(agg[W]['b']):>+14.3f} {st.mean(agg[W]['c']):>+11.3f}")
        print()
    print("(a) a fixed 15% rank cut. (b) the best rank fraction, chosen on the rows it is scored on -")
    print("    an UPPER BOUND. (c) the fraction chosen on half the GENES and read on the other half,")
    print("    both ways averaged - the honest number, and the one that says whether a rank fraction")
    print("    transfers where tick 4's absolute threshold did not.")
    print("Scale: physics score reached Spearman +0.060, honest MCC +0.069 (D-056). Ceiling +0.441 (D-030).")


if __name__ == '__main__':
    main()
