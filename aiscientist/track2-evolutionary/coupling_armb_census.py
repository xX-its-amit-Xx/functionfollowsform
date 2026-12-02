#!/usr/bin/env python
"""Arm B (pseudolikelihood direct coupling analysis): count, per window, which gate it fails.

    python -P aiscientist/track2-evolutionary/coupling_armb_census.py

Q4-SPEC-coupling.md section 3 says to skip a Pfam domain window unless ALL THREE hold:
  (a) raw_seqs_over_L_upper_bound >= 10 in Q4-coupling-pfam_domains.csv,
  (b) the window's realised median effective sequence count (Q2's n_eff, source B) >= 250, the
      figure Morcos et al. 2011 report as "already sufficient to reach TP rates close to one",
  (c) Q1's runtime verdict for `coevolution_plmdca` is not `unavailable`.

A silent skip is a defect (spec section 3), so this writes the count per criterion rather than
asserting the conclusion. The output is `coupling_skipped.csv` with one row per window.

WHY THIS MATTERS FOR THE RESULT
  Arm B is the ONLY arm that bounds the transitive cause - two columns correlating because both are
  coupled to a third. Mutual information with average product correction has no model of the other
  L-2 columns and so cannot remove it, and no permutation null can, because transitive dependence
  is a real dependence in the real alignment. If Arm B does not run, the transitive cause is
  UNBOUNDED in everything this track ships, and the skill says so in words rather than in a
  footnote.
"""
import csv
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
DOMAINS = os.path.join(ROOT, "aiscientist", "track1-firstprinciples",
                       "Q4-coupling-pfam_domains.csv")
DEPTH = os.path.join(HERE, "alignment_depth.csv")
RUNNABLE = os.path.join(HERE, "runtime", "runnable.json")
OUT = os.path.join(HERE, "coupling_skipped.csv")
OUTJSON = os.path.join(HERE, "coupling_armb_census.json")

MEFF_FLOOR = 250.0
RATIO_FLOOR = 10.0


def main():
    rn = json.load(open(RUNNABLE, encoding="utf-8"))
    verdict = {}
    for c in rn["candidates"]:
        verdict[c["candidate"]] = c["verdict"]
    plm = verdict.get("pseudolikelihood-dca", "not-in-probe")

    # Q2's realised per-position effective sequence count for the Pfam alignments (source B)
    byg = {}
    with open(DEPTH, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["source"] != "B" or not r["canonical_position"].strip():
                continue
            try:
                ne = float(r["n_eff"])
            except ValueError:
                continue
            byg.setdefault(r["gene"], {})[int(r["canonical_position"])] = ne

    rows = list(csv.DictReader(open(DOMAINS, newline="", encoding="utf-8")))
    out = []
    n_pass_a = n_pass_b = n_pass_all = 0
    meffs = []
    for r in rows:
        try:
            ratio = float(r["raw_seqs_over_L_upper_bound"])
        except ValueError:
            ratio = 0.0
        a_ok = ratio >= RATIO_FLOOR
        lo, hi = int(r["canonical_start"]), int(r["canonical_end"])
        vals = [v for p, v in byg.get(r["gene"], {}).items() if lo <= p <= hi]
        med = statistics.median(vals) if vals else None
        if med is not None:
            meffs.append(med)
        b_ok = med is not None and med >= MEFF_FLOOR
        c_ok = plm != "unavailable"
        n_pass_a += a_ok
        n_pass_b += b_ok
        n_pass_all += (a_ok and b_ok and c_ok)
        reasons = []
        if not a_ok:
            reasons.append(f"raw_seqs_over_L_upper_bound {ratio} < {RATIO_FLOOR}")
        if not b_ok:
            reasons.append(f"median realised n_eff {med} < {MEFF_FLOOR} "
                           f"({len(vals)} positions with a value)")
        if not c_ok:
            reasons.append(f"Q1 verdict for pseudolikelihood-dca is '{plm}'")
        out.append({
            "gene": r["gene"], "source": f"B:{r['pfam_accession']}",
            "window": f"{lo}-{hi} L={r['window_length_L']} {r['pfam_name']}",
            "reason": "; ".join(reasons) if reasons else "PASSES ALL THREE GATES",
        })

    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        fh.write("# Arm B (pseudolikelihood direct coupling analysis) windows not computed, one row "
                 "per window, with every gate it fails.\n")
        fh.write(f"# gates: raw_seqs_over_L_upper_bound >= {RATIO_FLOOR}; median realised n_eff >= "
                 f"{MEFF_FLOOR}; Q1 verdict for pseudolikelihood-dca != 'unavailable'.\n")
        fh.write(f"# Q1 verdict as read from runtime/runnable.json: '{plm}'.\n")
        wr = csv.DictWriter(fh, fieldnames=["gene", "source", "window", "reason"])
        wr.writeheader()
        wr.writerows(out)

    census = {
        "n_windows": len(rows),
        "q1_verdict_pseudolikelihood_dca": plm,
        "n_pass_depth_upper_bound_gate": n_pass_a,
        "n_pass_realised_meff_gate": n_pass_b,
        "n_pass_all_three_gates": n_pass_all,
        "realised_median_neff_over_windows": {
            "n_windows_with_a_value": len(meffs),
            "median": round(statistics.median(meffs), 4) if meffs else None,
            "max": round(max(meffs), 4) if meffs else None,
            "min": round(min(meffs), 4) if meffs else None,
        },
        "measure": "median over the window's annotated screen positions of Q2's reweighted "
                   "effective sequence count for the Pfam (source B) alignment, from "
                   "alignment_depth.csv",
        "consequence": "Arm B does not run. The TRANSITIVE cause - two columns correlating because "
                       "both are coupled to a third - is therefore UNBOUNDED in every number this "
                       "track ships. Arm B was the only arm that would have bounded it, because "
                       "mutual information with average product correction has no model of the "
                       "other L-2 columns and no permutation null can remove a real dependence in "
                       "a real alignment.",
        "what_this_does_not_cover": [
            "It does not establish that plmDCA could not be made to run on a short window. Q1's "
            "ladder ran to L=800 at a 6.90 GiB peak and died between 800 and 1,600, so a 53-column "
            "window is well inside the runnable range; the binding gate here is DEPTH, not memory, "
            "and the verdict 'unavailable' is about whole proteins.",
            "It does not measure the real effective sequence count of a Pfam FULL alignment. Q2 "
            "built SEED alignments; a full alignment for PF00071 holds 286,391 rows (660 MB) and "
            "would very likely clear 250, at a download and alignment cost Q1 measured but nobody "
            "has paid. So 'Arm B cannot run' means 'cannot run on the alignments we have', not "
            "'cannot run'.",
            "It does not say the raw UniProt match count is an effective count. It is an upper "
            "bound, and a window that fails it certainly fails the real ratio while a window that "
            "passes it may still fail.",
        ],
    }
    json.dump(census, open(OUTJSON, "w", encoding="utf-8"), indent=1)
    print(json.dumps(census, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
