"""Q5 unit 4 - what the box can actually test, per substitution, with the denominator.

WHY A DENOMINATOR TABLE IS THE DELIVERABLE AND NOT A SCORE. The prior covers 380 ordered
substitutions. The screen contains 28 of them. Calibration - does a prior score of -4 really
mean more lethal than a score of -1 - can only be measured where the screen has rows, and the
number of rows per substitution decides whether 'measured' means anything at all. A
calibration curve computed from 12 rows is a drawing, not a measurement. So this unit writes,
per substitution: how many rows, how many distinct changes, how many genes, and how many of
those changes have enough guides for a label that is not `undetermined` under the three-valued
rule (D-045, D-051).

NO LABEL IS READ. Not one log fold change, not one fatal call. Every column here is a COUNT of
measurements, which is what a denominator is. That keeps this unit usable without touching
either box's labels, and it is why the same table applies to the validation box and the test
box alike.

Per D-045 and D-051: a change resting on ONE guide whose log fold change reads near zero is
ambiguous between 'tolerated' and 'never edited', because the editing-failure rate is roughly
a third. The three-valued rule therefore calls such a change `undetermined`. The consequence
for this table, and it is a bias to declare rather than a quality filter: `n_guides >= 2` is a
NECESSARY condition for a `tolerated` label but not for a `fatal` one, so the per-substitution
counts below are an upper bound on what is scorable, and the scorable subset is entangled with
measurement depth (D-051's own stated limitation).

Run:
    python -P aiscientist/track1-firstprinciples/Q5-calibration_denominators.py

Writes (beside this file):
    Q5-calibration_denominators.csv   one row per substitution OBSERVED in the panel
    Q5-falsifiability_classes.csv     all 380, with the reason code for the unfalsifiable ones
    Q5-calibration_denominators.json  totals and the honest limits
"""
from __future__ import annotations

import csv
import json
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PANEL = os.path.join(REPO, "features", "residue_features.csv")
REACH = os.path.join(HERE, "Q5-reachability_380.csv")

# Reason codes for a substitution that cannot be tested in this box. The order is the order
# in which they are checked, most fundamental first.
REASONS = {
    "UNREACHABLE_CHEMISTRY": (
        "no cytosine-base-editor route exists at all, even allowing bystander editing of "
        "several cytosines inside one codon"
    ),
    "REACHABLE_BUT_ABSENT_FROM_LIBRARY": (
        "the chemistry allows it, but no guide in this panel's library produces it at any "
        "screened position - an absence of targeting, not of biology"
    ),
    "FALSIFIABLE": "present in the panel with at least one measured row",
}


def main() -> None:
    reach = {}
    with open(REACH, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            reach[(r["ref_aa"], r["alt_aa"])] = r

    rows = defaultdict(int)
    changes = defaultdict(set)
    genes = defaultdict(set)
    positions = defaultdict(set)
    multi_guide_changes = defaultdict(set)
    guide_hist = defaultdict(lambda: defaultdict(int))
    cell_lines = defaultdict(set)
    editors = defaultdict(set)

    with open(PANEL, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["is_stop_gain"] != "False":
                continue
            key = (r["ref_aa"], r["alt_aa"])
            chg = (r["gene"], r["position"])
            rows[key] += 1
            changes[key].add(chg)
            genes[key].add(r["gene"])
            positions[key].add(chg)
            cell_lines[key].add(r["cell_line"])
            editors[key].add(r["editor"])
            try:
                ng = int(r["n_guides"])
            except (TypeError, ValueError):
                ng = 0
            guide_hist[key][min(ng, 4)] += 1
            if ng >= 2:
                multi_guide_changes[key].add(chg)

    obs = sorted(rows)
    out = []
    for key in obs:
        a, b = key
        rr = reach[key]
        out.append(
            {
                "ref_aa": a,
                "alt_aa": b,
                "substitution": f"{a}->{b}",
                "panel_rows": rows[key],
                "panel_distinct_changes": len(changes[key]),
                "panel_distinct_genes": len(genes[key]),
                "changes_with_2plus_guides": len(multi_guide_changes[key]),
                "frac_changes_with_2plus_guides": round(
                    len(multi_guide_changes[key]) / len(changes[key]), 4
                ),
                "cell_lines": len(cell_lines[key]),
                "editors": "|".join(sorted(editors[key])),
                "cbe_min_edits_same_codon": rr["cbe_min_edits_same_codon"],
                "reachable_cbe_single_edit": rr["reachable_cbe"],
                "reachable_single_nt": rr["reachable_single_nt"],
                "is_charge_reversal": rr["is_charge_reversal"],
                "min_nt_changes": rr["min_nt_changes"],
            }
        )
    out.sort(key=lambda d: -d["panel_rows"])

    with open(os.path.join(HERE, "Q5-calibration_denominators.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    # --- all 380, classified ---------------------------------------------------------------
    cls = []
    for (a, b), rr in sorted(reach.items()):
        n = rows.get((a, b), 0)
        if n > 0:
            reason, falsifiable = "FALSIFIABLE", True
        elif rr["reachable_cbe_bystander"] == "True":
            reason, falsifiable = "REACHABLE_BUT_ABSENT_FROM_LIBRARY", False
        else:
            reason, falsifiable = "UNREACHABLE_CHEMISTRY", False
        cls.append(
            {
                "ref_aa": a,
                "alt_aa": b,
                "substitution": f"{a}->{b}",
                "falsifiable_in_this_box": falsifiable,
                "reason_code": reason,
                "panel_rows": n,
                "panel_distinct_changes": len(changes.get((a, b), ())),
                "reachable_by_our_editors_single_edit": rr["reachable_cbe"],
                "reachable_by_our_editors_incl_bystander": rr["reachable_cbe_bystander"],
                "reachable_by_single_nucleotide": rr["reachable_single_nt"],
                "needs_codon_saturation": rr["needs_codon_saturation"],
                "min_nt_changes": rr["min_nt_changes"],
            }
        )
    with open(os.path.join(HERE, "Q5-falsifiability_classes.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cls[0].keys()))
        w.writeheader()
        w.writerows(cls)

    n_f = sum(c["falsifiable_in_this_box"] for c in cls)
    tot_rows = sum(rows.values())
    thin = [d["substitution"] for d in out if d["panel_distinct_changes"] < 11]
    meta = {
        "_measure": {
            "source_table": "features/residue_features.csv",
            "row_unit": "gene x position x ref->alt x editor x cell line",
            "change_unit": "(gene, position) - one residue, pooled over editor and cell line",
            "missense_filter": "is_stop_gain == False",
            "labels_read": "NONE - no log fold change and no fatal call is read anywhere here",
        },
        "n_substitutions_total": len(cls),
        "n_falsifiable_in_this_box": n_f,
        "n_unfalsifiable": len(cls) - n_f,
        "unfalsifiable_by_reason": {
            k: sum(1 for c in cls if c["reason_code"] == k)
            for k in ("REACHABLE_BUT_ABSENT_FROM_LIBRARY", "UNREACHABLE_CHEMISTRY")
        },
        "reason_code_meanings": REASONS,
        "total_missense_rows_covered": tot_rows,
        "share_of_prediction_space_that_is_unfalsifiable": round(
            (len(cls) - n_f) / len(cls), 4
        ),
        "substitutions_too_thin_for_a_calibration_curve": {
            "rule": (
                "fewer than 11 distinct changes. 11 is not arbitrary: it is the number this "
                "project measured as the minimum needed for a per-gene zero fatal count to "
                "mean anything at the panel rate of 0.258 fatal per change (D-040, D-213, "
                "read method SECONDHAND). The same arithmetic applies to a per-substitution "
                "cell: below it, a flat calibration curve is indistinguishable from no data."
            ),
            "substitutions": thin,
            "n": len(thin),
        },
        "substitutions_with_no_two_guide_change_at_all": {
            "rule": (
                "changes_with_2plus_guides == 0. Under the three-valued rule a `tolerated` "
                "label requires at least two guides, so for these substitutions the box can "
                "produce `fatal` and `undetermined` but never `tolerated`. Calibration on "
                "them is one-sided inside an already one-sided assay."
            ),
            "substitutions": [d["substitution"] for d in out if d["changes_with_2plus_guides"] == 0],
            "n": sum(1 for d in out if d["changes_with_2plus_guides"] == 0),
        },
        "two_sided_calibratable_substitutions": {
            "rule": "at least 11 distinct changes AND at least one change with 2+ guides",
            "n": sum(
                1
                for d in out
                if d["panel_distinct_changes"] >= 11 and d["changes_with_2plus_guides"] > 0
            ),
            "of_total_ordered_substitutions": len(cls),
        },
        "guide_depth_overall": {
            "frac_of_changes_with_2plus_guides": round(
                sum(len(multi_guide_changes[k]) for k in obs)
                / sum(len(changes[k]) for k in obs),
                4,
            ),
            "measure": "distinct (gene, position) changes, missense only, pooled over substitutions",
        },
        "what_this_table_cannot_support": [
            "it cannot say a substitution is tolerated or fatal - no label is read",
            "`changes_with_2plus_guides` is an upper bound on what is scorable, and under the "
            "three-valued rule a single-guide change can still carry a `fatal` label, so the "
            "scorable set remains entangled with measurement depth (D-051)",
            "the row counts pool five cell lines and two editors; a substitution with 800 rows "
            "across 4 lines is not 800 independent measurements",
            "it says nothing about whether the prior is any good - only about where a "
            "calibration measurement is possible at all",
        ],
    }
    with open(os.path.join(HERE, "Q5-calibration_denominators.json"), "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=1)

    print(f"{'subst':8s} {'rows':>6s} {'changes':>8s} {'genes':>6s} {'2+guides':>9s} {'frac':>6s} cbe_edits")
    for d in out:
        print(
            f"{d['substitution']:8s} {d['panel_rows']:6d} {d['panel_distinct_changes']:8d} "
            f"{d['panel_distinct_genes']:6d} {d['changes_with_2plus_guides']:9d} "
            f"{d['frac_changes_with_2plus_guides']:6.2f} {d['cbe_min_edits_same_codon']}"
        )
    print(
        f"\nfalsifiable {n_f}/380; unfalsifiable {len(cls)-n_f} "
        f"({meta['unfalsifiable_by_reason']}); rows covered {tot_rows}"
    )
    print("too thin for a calibration curve (<11 distinct changes):", thin)


if __name__ == "__main__":
    main()
