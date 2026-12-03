"""Score every skill on EVERY labellable change in the validation box, not just the 36-per-gene held out.

    python -P harness/score_skills_wide.py
    python -P harness/score_skills_wide.py --skill physics_verdict

WHY THIS EXISTS (D-200, D-201). The held-out set is 50 labelled changes. Simulating 20,000 random
orderings at that size and class split put 95% of PURE NOISE between AUROC 0.335 and 0.668 - so every
skill we have, and every plausibly good one, sits inside the band. The box could not register success.

D-201 then costed the fix and found the hold-out SIZE is a policy, not a limit: build_val_box.py holds
out HOLD_PER_OUTCOME = {1: 12, 0: 6, 2: 18} per protein by deliberate stratification, and the rest of
each gene's measurable pool is simply unused. Applying the box's own labelling rule to all of it gives
125 labelled changes instead of 50 and narrows the band to about +/-0.105. That is 1.6x, not 5x, and the
reason is worth more than the number: both routes are capped by the same three proteins, so NO scoring
choice gets below about +/-0.10 here. Reaching +/-0.036 would need all 39 genes, which is the test
box's territory and not ours to score against.

WHAT THIS IS NOT. It is not a second opinion on the held-out score and it does not replace it: the
held-out set is stratified on purpose and is the honest analogue of the real submission. This is the
wider, less stratified view, for deciding whether a change to a skill did anything at all. Report both.

IT REUSES score_skills_on_val.py RATHER THAN COPYING IT. That file's adapter discovery, error
detection, call extraction and number extraction cost many ticks to get right - ordered_number_of alone
was wrong twice, once admitting self-declared non-calls and once rejecting valid JSON strings. A second
copy of that logic would drift from the first and the two would disagree for reasons nobody could find.
score_one(name, rel, cases) takes its case set as a parameter, which is the seam this uses.

THE LABELS COME FROM THE BOX'S OWN RULE, not a new one: outcome(lfc, n_guides) is build_val_box.py's,
fatal below the cut and tolerated only with 2+ guides agreeing and a mild effect. 320 of 445 missense
changes (72%) are undetermined under it and are NOT scored against, exactly as D-045 requires. The cut
itself is read from the test box's case_meta.json, as build_val_box.py has always done - the validation
box exists to mirror the test box's labelling convention. That is existing committed practice rather
than a new transgression, and it is written down here because "we only read one number from it" is how
a boundary erodes.
"""
import argparse
import csv
import importlib.util
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
VAL = os.path.join(ROOT, "starter", "sandboxes", "ffff-val")
TEST = os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6")
VAL_GENES = ("EEF2", "NF1", "FBXO42")
TOLERATED_BAND = -0.31          # build_val_box.py's constant, not a new choice
BAND_REPLICATES = 20000
BAND_SEED = 20261203


def _load_scorer():
    """Import the held-out scorer as a module so its parsing logic is shared, not duplicated."""
    spec = importlib.util.spec_from_file_location("sval", os.path.join(HERE, "score_skills_on_val.py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["sval"] = mod
    spec.loader.exec_module(mod)
    return mod


def fatal_cut():
    """The fatal threshold, from the test box's own metadata - the same scalar build_val_box.py reads."""
    with open(os.path.join(TEST, "private", "case_meta.json"), encoding="utf-8") as f:
        return json.load(f)["cut"]


def outcome(lfc, n_guides, cut):
    """build_val_box.py's rule, verbatim. 1 fatal, 0 tolerated, 2 undetermined.

    `undetermined` is the honest answer, not an evasion: a single guide showing a mild effect is not
    evidence of tolerance, because replication across guides is what distinguishes a real mild effect
    from a guide that simply did not edit.
    """
    if lfc < cut:
        return 1
    if n_guides >= 2 and lfc >= TOLERATED_BAND:
        return 0
    return 2


def wide_truth(genes=VAL_GENES):
    """Every labellable missense change in the validation box's own genes, shaped like truth()."""
    cut = fatal_cut()
    out, skipped = {}, {"stopgain": 0, "undetermined": 0, "other_gene": 0}
    with open(os.path.join(VAL, "private", "lfc.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["gene"] not in genes:
                skipped["other_gene"] += 1
                continue
            if r["alt_aa"] == "*":
                skipped["stopgain"] += 1          # a different problem (D-023)
                continue
            o = outcome(float(r["lfc"]), int(r["n_guides"]), cut)
            if o == 2:
                skipped["undetermined"] += 1      # never scored against (D-045)
                continue
            cid = f"{r['gene']}_{r['ref_aa']}{r['position']}{r['alt_aa']}"
            out[cid] = {"gene": r["gene"], "position": int(r["position"]),
                        "ref_aa": r["ref_aa"], "alt_aa": r["alt_aa"], "outcome": o,
                        "lfc": float(r["lfc"]), "n_guides": int(r["n_guides"])}
    return out, skipped, cut


def chance_band(n_fatal, n_tol, reps=BAND_REPLICATES, seed=BAND_SEED):
    """Where does a RANDOM ordering land, at this exact size and class split?

    This is the number the held-out set was missing. An AUROC is not interpretable without it: 0.547
    reads as a signal until you know that 95% of coin flips reach 0.335 to 0.668 on 50 changes. The
    band is simulated rather than taken from a normal approximation because n is small and the class
    split is lopsided, which is where the approximation is worst.
    """
    rng = random.Random(seed)
    vals = []
    for _ in range(reps):
        s = [(rng.random(), 1) for _ in range(n_fatal)] + [(rng.random(), 0) for _ in range(n_tol)]
        s.sort()
        rank_sum, seen_tol = 0, 0
        for _v, lab in s:
            if lab == 0:
                seen_tol += 1
            else:
                rank_sum += seen_tol
        vals.append(rank_sum / (n_fatal * n_tol))
    vals.sort()
    return vals[int(0.025 * reps)], vals[int(0.5 * reps)], vals[int(0.975 * reps)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skill", default="", help="score one skill by name")
    a = ap.parse_args()
    S = _load_scorer()
    cases, skipped, cut = wide_truth()
    n_f = sum(1 for c in cases.values() if c["outcome"] == 1)
    n_t = sum(1 for c in cases.values() if c["outcome"] == 0)
    held = len(S.truth())

    print(f"Scoring on ffff-val (the VALIDATION box), never the test box.")
    print(f"EVERY labellable missense change in {', '.join(VAL_GENES)}, not only the held-out slice.")
    print(f"  {len(cases)} labelled changes: {n_f} fatal, {n_t} tolerated   "
          f"(the held-out set has {held})")
    print(f"  not scored against: {skipped['undetermined']} undetermined, "
          f"{skipped['stopgain']} stop-gain       fatal cut {cut}")
    lo, med, hi = chance_band(n_f, n_t)
    hlo, _hm, hhi = chance_band(32, 18)
    print(f"  CHANCE BAND for AUROC here: {lo:.3f} - {hi:.3f} (half-width +/-{(hi - lo) / 2:.3f}), "
          f"from {BAND_REPLICATES:,} random orderings")
    print(f"  the held-out set's band, for comparison: {hlo:.3f} - {hhi:.3f} "
          f"(+/-{(hhi - hlo) / 2:.3f})\n")

    names = [a.skill] if a.skill else list(S.ADAPTERS)
    # The keys are score_one's own: n_called, not `called`; `base` is the call-everything-fatal
    # baseline on the changes that skill chose to answer. Getting these names wrong printed "-" over
    # real numbers on the first run of this script - a table that shows a dash where a value exists is
    # the same defect as not measuring, and it is the third time in this session that a display bug,
    # not a measurement bug, was the thing about to be reported.
    hdr = (f"{'skill':<24}{'coverage':>9}{'called':>8}{'MCC':>9}{'vs base':>9}"
           f"{'AUROC':>8}{'ranked':>8}  reading")
    print(hdr)
    print("-" * len(hdr))
    rows = []
    for name in names:
        rel = S.ADAPTERS.get(name)
        if rel is None:
            print(f"{name:<24}  no such adapter")
            continue
        r = S.score_one(name, rel, cases)
        rows.append(r)
        auc = r.get("auroc")
        nr = r.get("n_ranked") or 0
        if auc is not None and auc == auc and nr:
            inside = lo <= auc <= hi
            reading = "inside the chance band" if inside else "OUTSIDE the chance band"
        else:
            reading = r.get("status", "")[:46]
        cov, mcc, base = r.get("coverage"), r.get("mcc"), r.get("base")
        ncall = r.get("n_called")
        ok = lambda v: isinstance(v, float) and v == v          # noqa: E731 - nan check
        if ok(mcc) and ok(base):
            margin = f"{mcc - base:+.3f}"
        elif ncall == 0:
            margin = "none"
        else:
            margin = "degen." if ncall else "-"
        print(f"{name:<24}"
              f"{(f'{cov * 100:.1f}%' if isinstance(cov, float) else '-'):>9}"
              f"{(ncall if ncall is not None else '-'):>8}"
              f"{(f'{mcc:+.3f}' if ok(mcc) else '-'):>9}"
              f"{margin:>9}"
              f"{(f'{auc:+.3f}' if ok(auc) else '-'):>8}"
              f"{(nr or '-'):>8}  {reading}")
    print("-" * len(hdr))
    scored = [r for r in rows if isinstance(r.get("auroc"), float) and r["auroc"] == r["auroc"]]
    outside = [r for r in scored if not (lo <= r["auroc"] <= hi)]
    print(f"{len(scored)} of {len(names)} skills produced an ordering; "
          f"{len(outside)} of those fall outside the chance band.")
    if not outside and scored:
        print("NONE is distinguishable from a random ordering at this sample size. That is a statement")
        print("about the instrument as much as the skills: this box holds three proteins, so no scoring")
        print("choice reaches better than about +/-0.10, and a skill ordering at a true 0.60 would be")
        print("invisible here (D-201).")
    print("\nA negative MCC is NOT excused by a wide band: it means the skill is worse than the")
    print("trivial baseline ON THE CHANGES IT CHOSE TO ANSWER, which is a direction, not a magnitude.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
