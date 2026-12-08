#!/usr/bin/env python
"""P1 - Does the kill call differ BETWEEN cell lines, beyond replicate noise?

THE QUESTION (Amit, 2026-12-07, relayed; PROMPTS.md newest entry). The next phase asks
why an edit kills and why only in some cells. That hypothesis is only testable in THIS
dataset if the screen's five cell lines actually disagree about which changes are lethal.
So, before any swarm: for how many of the verified changes does the kill call differ
between the five lines, beyond what replicate noise allows?

WHAT IT READS. `features/residue_features.csv` only - the project's own feature table,
21,900 rows = 3,650 distinct amino-acid changes x 6 (editor, cell_line) combinations:
be3 in all five lines, plus be4 in A375. No box `private/` file is opened, so no held-out
label is touched.

THE CALL RULE is the box's own, established authoritative in D-324 (it reproduces the
box's published 539/541/2,387 exactly):
  fatal        lfc_mean <= cut
  tolerated    lfc_mean > cut, measured by >= 2 distinct guides, EVERY one at or above cut
  undetermined otherwise
`lfc_min` is the worst guide, so "every guide at or above the cut" is exactly
`lfc_min >= cut`. The cut is per (editor, cell_line) - the 5th percentile of that screen's
non-targeting controls - and the per-line values come from the project's own
`Q2-curate_proline.py` (5 decimal places).

THE THREE MEASURES, deliberately nested, because the loose one overstates and the strict
one is the claim that survives:
  M1  raw disagreement:    some line says fatal and some line says tolerated.
  M2  M1 + noise:          the LFC gap between that pair exceeds combined guide noise
                           (Welch t with Welch-Satterthwaite df, two-sided 0.05).
  M3  M2 + cut-independent: the pair's calls would still flip if BOTH lines used the
                           other's threshold, so the disagreement is in the data and not
                           an artefact of the two lines having different cuts.

Run:  python -P analysis/P1-between-line-disagreement.py
"""
import csv, json, math, os, statistics, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FEATURES = os.path.join(ROOT, "features", "residue_features.csv")
OUT_JSON = os.path.join(HERE, "P1-between-line-disagreement.json")

# Per (editor, cell_line) fatal cut: the 5th percentile of that screen's non-targeting
# controls. Values are the project's own, from
# aiscientist/track1-firstprinciples/scripts/Q2-curate_proline.py.
FATAL_CUT = {
    ("be3", "A375"): -0.88244, ("be3", "HA1E"): -0.63979,
    ("be3", "HAP1"): -0.83590, ("be3", "MELJUSO"): -0.83232,
    ("be3", "OVCAR8"): -0.89146, ("be4", "A375"): -0.93165,
}
BE3_LINES = ["A375", "HA1E", "HAP1", "MELJUSO", "OVCAR8"]


def fnum(s):
    if s in ("", None, "None", "NA"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def fint(s):
    v = fnum(s)
    return None if v is None else int(v)


def call_of(lfc_mean, lfc_min, n_guides, cut):
    """The box's own three-way call. Returns 'fatal' | 'tolerated' | 'undetermined'."""
    if lfc_mean is None or cut is None:
        return "undetermined"
    if lfc_mean <= cut:
        return "fatal"
    # above the cut: tolerated needs >=2 guides and EVERY guide at or above the cut
    if n_guides is not None and n_guides >= 2 and lfc_min is not None and lfc_min >= cut:
        return "tolerated"
    return "undetermined"


def welch(m1, s1, n1, m2, s2, n2):
    """Welch t-test on two guide-level means. Returns (t, df, crit, significant).

    s is the between-guide SD within one (change, line) cell; n is that cell's guide
    count. With n=1 there is no within-cell SD at all, so this returns None - which is
    the single most important limitation of this analysis and is counted, not hidden.
    """
    if None in (m1, s1, n1, m2, s2, n2) or n1 < 2 or n2 < 2:
        return None
    v1, v2 = (s1 * s1) / n1, (s2 * s2) / n2
    se = math.sqrt(v1 + v2)
    if se == 0:
        return None
    t = (m1 - m2) / se
    # Welch-Satterthwaite degrees of freedom
    d1, d2 = n1 - 1, n2 - 1
    denom = (v1 * v1) / d1 + (v2 * v2) / d2
    if denom == 0:
        return None
    df = (v1 + v2) ** 2 / denom
    # two-sided 0.05 critical t, by df. Table lookup, conservative (rounds df DOWN).
    TCRIT = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365,
             8: 2.306, 9: 2.262, 10: 2.228, 12: 2.179, 15: 2.131, 20: 2.086, 30: 2.042}
    key = max(k for k in TCRIT if k <= max(1, int(df)))
    crit = TCRIT[key]
    return (t, df, crit, abs(t) > crit)


def main():
    rows = []
    with open(FEATURES, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)

    # ---- the be3 panel: one editor, five lines, so line is the only thing varying ----
    # (A375 also carries be4; mixing editors would confound editor with line, so the
    #  between-line comparison uses be3 only and be4 is reported separately below.)
    cells = defaultdict(dict)   # change key -> line -> cell dict
    verified = {}
    for r in rows:
        if r["editor"] != "be3":
            continue
        line = r["cell_line"]
        if line not in BE3_LINES:
            continue
        key = (r["gene"], r["position"], r["ref_aa"], r["alt_aa"])
        cut = FATAL_CUT[("be3", line)]
        lm, lmin = fnum(r["lfc_mean"]), fnum(r["lfc_min"])
        ng, sd = fint(r["n_guides"]), fnum(r["lfc_sd"])
        cells[key][line] = {
            "lfc_mean": lm, "lfc_min": lmin, "n_guides": ng, "lfc_sd": sd,
            "cut": cut, "call": call_of(lm, lmin, ng, cut),
        }
        verified[key] = (r.get("ref_aa_matches_reference_sequence", "")
                         or "").strip().lower() in ("true", "1", "yes")

    all_changes = sorted(cells)
    complete = [k for k in all_changes if len(cells[k]) == 5]
    ver_complete = [k for k in complete if verified.get(k)]

    # ---- guide-count structure: the binding constraint on this whole question ----
    ng_hist = defaultdict(int)
    for k in complete:
        for line in BE3_LINES:
            ng_hist[cells[k][line]["n_guides"]] += 1
    # is n_guides the same across lines for a change? (same library screened in each line)
    same_ng = sum(1 for k in complete
                  if len({cells[k][line]["n_guides"] for line in BE3_LINES}) == 1)
    # changes where EVERY line has >=2 guides -> the only ones a within-cell noise test
    # can even be attempted on
    testable = [k for k in ver_complete
                if all((cells[k][l]["n_guides"] or 0) >= 2 for l in BE3_LINES)]
    # ...and where at least two lines do
    pair_testable = [k for k in ver_complete
                     if sum(1 for l in BE3_LINES if (cells[k][l]["n_guides"] or 0) >= 2) >= 2]

    # ---- call distribution per line ----
    per_line = {}
    for line in BE3_LINES:
        c = defaultdict(int)
        for k in ver_complete:
            c[cells[k][line]["call"]] += 1
        per_line[line] = dict(c)

    # ---- M1 / M2 / M3 ----
    m1, m2, m3 = [], [], []
    m1_examples, m3_examples = [], []
    noise_untestable = 0      # M1 holds but no pair has 2+ guides on both sides
    for k in ver_complete:
        calls = {l: cells[k][l]["call"] for l in BE3_LINES}
        fatal_lines = [l for l in BE3_LINES if calls[l] == "fatal"]
        tol_lines = [l for l in BE3_LINES if calls[l] == "tolerated"]
        if not (fatal_lines and tol_lines):
            continue
        m1.append(k)
        if len(m1_examples) < 12:
            m1_examples.append({
                "change": "%s %s%s%s" % (k[0], k[2], k[1], k[3]),
                "calls": calls,
                "lfc": {l: cells[k][l]["lfc_mean"] for l in BE3_LINES},
                "n_guides": {l: cells[k][l]["n_guides"] for l in BE3_LINES},
            })
        # test every fatal x tolerated pair
        any_sig, any_sig_cutindep, any_testable = False, False, False
        for fl in fatal_lines:
            for tl in tol_lines:
                a, b = cells[k][fl], cells[k][tl]
                w = welch(a["lfc_mean"], a["lfc_sd"], a["n_guides"],
                          b["lfc_mean"], b["lfc_sd"], b["n_guides"])
                if w is None:
                    continue
                any_testable = True
                if not w[3]:
                    continue
                any_sig = True
                # cut-independent: the calls flip under EITHER line's threshold
                if a["lfc_mean"] <= b["cut"] and b["lfc_mean"] > a["cut"]:
                    any_sig_cutindep = True
        if not any_testable:
            noise_untestable += 1
        if any_sig:
            m2.append(k)
        if any_sig_cutindep:
            m3.append(k)
            if len(m3_examples) < 12:
                m3_examples.append({
                    "change": "%s %s%s%s" % (k[0], k[2], k[1], k[3]),
                    "calls": calls,
                    "lfc": {l: cells[k][l]["lfc_mean"] for l in BE3_LINES},
                    "lfc_sd": {l: cells[k][l]["lfc_sd"] for l in BE3_LINES},
                    "n_guides": {l: cells[k][l]["n_guides"] for l in BE3_LINES},
                    "cut": {l: cells[k][l]["cut"] for l in BE3_LINES},
                })

    # ---- a looser measure, for contrast: any non-identical call set ----
    m0 = [k for k in ver_complete
          if len({cells[k][l]["call"] for l in BE3_LINES}) > 1]

    # ---- the cut-only control: how much of M1 is just the thresholds differing? ----
    # Apply ONE common cut (the median of the five) to every line and recount M1.
    common_cut = statistics.median(FATAL_CUT[("be3", l)] for l in BE3_LINES)
    m1_common = 0
    for k in ver_complete:
        calls = {}
        for l in BE3_LINES:
            c = cells[k][l]
            calls[l] = call_of(c["lfc_mean"], c["lfc_min"], c["n_guides"], common_cut)
        if any(v == "fatal" for v in calls.values()) and any(
                v == "tolerated" for v in calls.values()):
            m1_common += 1

    # ---- HA1E is the odd line out; is it carrying the disagreement? ----
    ha1e_involved = 0
    for k in m1:
        calls = {l: cells[k][l]["call"] for l in BE3_LINES}
        if calls["HA1E"] in ("fatal", "tolerated"):
            others = [calls[l] for l in BE3_LINES if l != "HA1E"]
            if calls["HA1E"] == "fatal" and "tolerated" in others:
                ha1e_involved += 1
            elif calls["HA1E"] == "tolerated" and "fatal" in others:
                ha1e_involved += 1

    # ---- spread of LFC across lines, for the continuous view ----
    spreads = []
    for k in ver_complete:
        vals = [cells[k][l]["lfc_mean"] for l in BE3_LINES
                if cells[k][l]["lfc_mean"] is not None]
        if len(vals) == 5:
            spreads.append(max(vals) - min(vals))
    spreads.sort()

    def pct(p):
        if not spreads:
            return None
        return round(spreads[min(len(spreads) - 1, int(p * len(spreads)))], 4)

    result = {
        "question": ("for how many verified changes does the kill call differ BETWEEN "
                     "the five cell lines, beyond replicate noise?"),
        "panel": "be3 only, five lines (be4 exists for A375 alone and would confound "
                 "editor with line)",
        "denominators": {
            "distinct_changes_be3": len(all_changes),
            "measured_in_all_five_lines": len(complete),
            "and_reference_residue_verified": len(ver_complete),
        },
        "guide_structure": {
            "n_guides_histogram_over_cells": {str(k): v for k, v in sorted(
                ng_hist.items(), key=lambda kv: (kv[0] is None, kv[0]))},
            "changes_with_identical_n_guides_across_lines": same_ng,
            "changes_where_every_line_has_2plus_guides": len(testable),
            "changes_where_2plus_lines_have_2plus_guides": len(pair_testable),
        },
        "calls_per_line": per_line,
        "fatal_cut_per_line": {l: FATAL_CUT[("be3", l)] for l in BE3_LINES},
        "M0_any_call_difference_incl_undetermined": len(m0),
        "M1_fatal_in_one_line_tolerated_in_another": len(m1),
        "M1_under_one_common_cut": m1_common,
        "M1_with_HA1E_on_one_side": ha1e_involved,
        "M1_but_no_pair_testable_for_noise": noise_untestable,
        "M2_M1_surviving_welch_noise_test": len(m2),
        "M3_M2_and_cut_independent": len(m3),
        "lfc_spread_across_lines": {
            "median": pct(0.50), "p90": pct(0.90), "p99": pct(0.99),
            "max": round(spreads[-1], 4) if spreads else None,
        },
        "common_cut_used_for_control": round(common_cut, 5),
        "M1_examples": m1_examples,
        "M3_examples": m3_examples,
    }

    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)

    # ---- report ----
    d = result["denominators"]
    print("=" * 78)
    print("P1  between-line disagreement in the kill call")
    print("=" * 78)
    print("denominator: %d distinct be3 changes, %d measured in all five lines, "
          "%d of those reference-verified" % (d["distinct_changes_be3"],
                                              d["measured_in_all_five_lines"],
                                              d["and_reference_residue_verified"]))
    print()
    print("GUIDE STRUCTURE (the binding constraint)")
    for k, v in result["guide_structure"]["n_guides_histogram_over_cells"].items():
        print("  n_guides=%-5s %6d cells" % (k, v))
    print("  identical n_guides across all five lines: %d of %d changes"
          % (same_ng, len(complete)))
    print("  every line has >=2 guides:  %d changes" % len(testable))
    print("  >=2 lines have >=2 guides:  %d changes" % len(pair_testable))
    print()
    print("CALLS PER LINE (of %d verified, all-five changes)" % len(ver_complete))
    print("  %-9s %8s %10s %13s %10s" % ("line", "fatal", "tolerated", "undetermined",
                                          "cut"))
    for line in BE3_LINES:
        c = per_line[line]
        print("  %-9s %8d %10d %13d %10.5f"
              % (line, c.get("fatal", 0), c.get("tolerated", 0),
                 c.get("undetermined", 0), FATAL_CUT[("be3", line)]))
    print()
    print("THE ANSWER, nested from loose to strict")
    print("  M0  any call difference at all (incl. undetermined): %6d" % len(m0))
    print("  M1  fatal in one line AND tolerated in another:      %6d" % len(m1))
    print("        of which HA1E is on one side of the split:     %6d" % ha1e_involved)
    print("        under ONE common cut (%.5f) instead:      %6d"
          % (common_cut, m1_common))
    print("        M1 cases with no pair testable for noise:      %6d"
          % noise_untestable)
    print("  M2  M1 and the gap beats guide noise (Welch, 0.05):  %6d" % len(m2))
    print("  M3  M2 and cut-independent (flips under either cut): %6d" % len(m3))
    print()
    s = result["lfc_spread_across_lines"]
    print("CONTINUOUS VIEW: max-minus-min lfc_mean across the five lines")
    print("  median %.4f   p90 %.4f   p99 %.4f   max %.4f"
          % (s["median"], s["p90"], s["p99"], s["max"]))
    print()
    print("wrote %s" % OUT_JSON)
    return 0


if __name__ == "__main__":
    sys.exit(main())
