"""T3-Q3-measure_chains.py - the three measures that stand in for a score the `route_bank` skill
cannot have.

    python -P aiscientist/track1-firstprinciples/T3-Q3-measure_chains.py
    python -P aiscientist/track1-firstprinciples/T3-Q3-measure_chains.py --out <json>

WHY THERE IS NO MATTHEWS CORRELATION COEFFICIENT HERE. The project's lethality oracle is the log
fold change table: for each guide, log2 of (its DNA-barcode share at the end of the screen divided
by its share at the start). A negative number means cells carrying that edit became rarer. That is
the only outcome this instrument measures, and it carries no information about WHICH route to death
was taken - a cell that dies by apoptosis, a cell that stops dividing, a cell that ages into
senescence, a cell that differentiates and a cell that divides at 90% of the control rate all lose
barcode share (DECISIONS.md D-018). Correlating a route claim against that table would therefore
measure nothing while looking exactly like a score. Three different measures are reported instead.

MEASURE 1 - CHAIN COMPLETENESS. Over fatal missense changes, how many can be given a complete chain
with every arrow sourced? Reported at three strictnesses, because the honest answer depends entirely
on whether the ENTRY arrow is counted:
    1a STRICT, including the entry arrow (change -> the route's first molecule).
    1b RELAXED: the damaged gene is a node of a route that is not vetoed in that line and whose own
       arrows are all sourced (no unsourced arrow, not registered-by-definition-only).
    1c WEAKEST: the damaged gene is a node of any non-vetoed route, sourced or not.
Measure 1a is expected to be ZERO and the zero is the finding, not a bug: no database supplies the
arrow from "this residue changed" to "this step of this route fails". 1b is the number worth
quoting, with its definition attached every time.

MEASURE 2 - THE LOOK-ALIKE AUDIT, re-run as code from the files (T3-Q3-validate_routes.py owns it).
How many routes name a measurement that would separate them from "alive and dividing more slowly",
how many of those measurements this box can actually sell, and how many have an indirect test.

MEASURE 3 - BRCA1 AGREEMENT against the 18 changes that carry both a lethality readout and a
measured mechanism (D-050). BRCA1 is a TEST-BOX target (ffff-proto5), so this measure is COMPUTED
AND REPORTED, never tuned on: no threshold, parameter or route-bank content was chosen using it,
and the run reads only public MaveDB assay files plus the public screen table. Nothing under
starter/sandboxes/ffff-proto5/private/ is opened.

THE VALIDATION BOX DOES NOT EXIST YET. `ffff-val` is unbuilt (BACKLOG.md, "Build ffff-val ...
Blocks all skill tuning"), so measure 1 CANNOT be computed on the validation box. It is computed on
the stand-in this project already uses for the same reason: the 44 panel genes that are NOT
ffff-proto5 targets, i.e. the panel minus BRCA1, HNRNPU and MED12. That stand-in SHARES instrument,
guide library and cell lines with the test box, so it is not an independent box and the gap between
validation and test that HIERARCHY.md asks for cannot be measured from it. Said here rather than
left for a reader to discover.

ACTUAL OUTPUT, 2026-12-02, this machine (full record in T3-Q3-chain-measures.json):

    MEASURE 1  chain completeness over fatal missense changes of the 44 non-test-box genes
      denominator                                      : 1365 fatal missense rows
      1a strict, entry arrow counted                    : 0   <- zero BY CONSTRUCTION
      1b gene is a node of a fully sourced, non-vetoed route: 225
      1c gene is a node of any non-vetoed route         : 258
      1b by gene   : CUL3 57, TFRC 42, SLC25A28 39, NFE2L2 34, BAX 13, STEAP3 9, BCL2L2 8,
                     MCL1 8, BAK1 6, PMAIP1 5, BCL2L1 4
      1b by line   : HAP1 56, HA1E 48, MELJUSO 43, A375 39, OVCAR8 39
      1b routes    : R07 ferroptosis 181, R01 intrinsic apoptosis 44, R03 p53 3
    MEASURE 2  routes naming a distinguishing observable: 18 of 18; PURCHASABLE 0; indirect 5
               (L03, R01, R02, R03, R07); look-alikes on every call 3; death routes vetoed per line
               HAP1 2, OVCAR8 4, MELJUSO 3, A375 3, HA1E 4 of 15
    MEASURE 3  19 missense (20 any category) changes carry both assays and a screen row, against
               D-050's 18 - discrepancy reported and NOT resolved; route_bank names a tier-1 route
               for 0 of them and states a fully sourced chain for 0. NOT EVALUABLE by construction.

READ MEASURE 1b WITH ITS COMPOSITION, not as a rate. 181 of the 225 are ferroptosis (R07), and that
is a property of which genes the 47-gene panel happens to contain - CUL3, TFRC, SLC25A28, NFE2L2 and
STEAP3 are five iron and oxidative-stress nodes - not a finding that fatal changes tend to kill by
ferroptosis. Every per-gene criterion this project built turned out to be downstream of protein
length (D-038, D-040), and a count whose denominator is "genes we chose to measure" is the same
class of artefact. The count is a measurability statistic. It is not evidence about biology.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, os.path.join(_ROOT, "aiscientist", "skills"))

import route_bank as rb                                     # noqa: E402

SCORABILITY = os.path.join(_ROOT, "aiscientist", "track3-network", "data", "scorability.csv")
ASSAY_ACTIVITY = os.path.join(_ROOT, "assays", "data",
                              "BRCA1__activity__urn_mavedb_00000003-a-2.csv")
ASSAY_BINDING = os.path.join(_ROOT, "assays", "data",
                             "BRCA1__binding_BARD1__urn_mavedb_00000003-b-2.csv")

# ffff-proto5's three target proteins. Quarantined from every decision and from measure 1.
TEST_BOX_TARGETS = ("BRCA1", "HNRNPU", "MED12")

ENTRY_ARROW_NOTE = (
    "The entry arrow is the step from 'this residue changed' to 'the first molecule of this route "
    "stops working'. No database supplies it: a route database says the damaged gene and its "
    "partner co-participate in a reaction, and co-participation is not causation. So under the "
    "strict reading every chain in this bank is incomplete by exactly one arrow, for every change, "
    "and measure 1a is 0 by construction rather than by measurement.")


def read_fatal_missense(path: str) -> list:
    """Fatal missense rows of the stand-in validation set, from the scorability table.

    FATAL here means mean_lfc <= fatal_cut, where the cut is that cell line's own 5th percentile of
    non-targeting control guides, carried in the row. VERDICT 'measured' means at least one guide
    annotated to make exactly that one amino-acid change and no non-amino-acid edit exists - it does
    NOT mean the edit happened (T3-Q1). Rows for the three test-box targets are dropped.
    """
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["gene"] in TEST_BOX_TARGETS:
                continue
            if "Missense" not in row["category"] or row["verdict"] != "measured":
                continue
            try:
                lfc, cut = float(row["mean_lfc"]), float(row["fatal_cut"])
            except (TypeError, ValueError):
                continue
            if lfc <= cut:
                rows.append({"gene": row["gene"], "position": int(row["position"]),
                             "ref_aa": row["ref_aa"], "alt_aa": row["alt_aa"],
                             "cell_line": row["cell_line"], "mean_lfc": lfc, "fatal_cut": cut})
    return rows


def measure_1(bank: dict, sources: dict, rows: list) -> dict:
    """Chain completeness at three strictnesses, with the per-gene and per-line breakdown."""
    strict = relaxed = weakest = 0
    per_gene, per_line, routes_used = {}, {}, {}
    for r in rows:
        res = rb.route_bank(r["gene"], r["position"], r["ref_aa"], r["alt_aa"], r["cell_line"],
                            bank=bank, sources=sources)
        t1 = [x for x in res["candidate_routes"] if x["tier"] == 1]
        t1_sourced = [x for x in t1 if x["chain_fully_sourced"]]
        if t1:
            weakest += 1
        if t1_sourced:
            relaxed += 1
            per_gene[r["gene"]] = per_gene.get(r["gene"], 0) + 1
            per_line[r["cell_line"]] = per_line.get(r["cell_line"], 0) + 1
            for x in t1_sourced:
                routes_used[x["route_id"]] = routes_used.get(x["route_id"], 0) + 1
        # strict: the entry arrow would also have to be sourced. Nothing in the bank sources it.
    return {
        "denominator_fatal_missense_rows": len(rows),
        "denominator_measure": (
            "rows of aiscientist/track3-network/data/scorability.csv with category Missense, "
            "verdict 'measured', mean_lfc <= that line's own fatal_cut (5th percentile of its "
            "non-targeting control guides), gene NOT one of ffff-proto5's three targets"),
        "m1a_strict_with_entry_arrow": strict,
        "m1a_note": ENTRY_ARROW_NOTE,
        "m1b_relaxed_gene_is_node_of_a_fully_sourced_non_vetoed_route": relaxed,
        "m1b_definition": (
            "the damaged gene is itself a node of at least one route that (i) is not vetoed in that "
            "cell line, (ii) has no unsourced arrow, and (iii) is not registered by definition only. "
            "Every arrow of that route carries a citation and a read method. The entry arrow is NOT "
            "counted; see m1a_note."),
        "m1c_weakest_gene_is_node_of_any_non_vetoed_route": weakest,
        "m1b_per_gene": dict(sorted(per_gene.items(), key=lambda kv: -kv[1])),
        "m1b_per_cell_line": dict(sorted(per_line.items(), key=lambda kv: -kv[1])),
        "m1b_routes_used": dict(sorted(routes_used.items())),
        "what_this_does_not_cover": [
            "It does not say the chain is TRUE for that change. It says every arrow of a published "
            "route carries a primary record and the cell line does not rule the route out.",
            "It does not say the change took that route. 0 of 18 routes have a distinguishing "
            "observable purchasable from this box, so no purchase could decide.",
            "'Fatal' is a barcode-share change below a control percentile, which cannot separate "
            "death from arrest, senescence, differentiation or slower division (D-018).",
            "'measured' in the scorability table is about ATTRIBUTABILITY, not occurrence: it does "
            "not mean the edit happened, and a near-zero reading stays ambiguous at an editing "
            "failure rate of roughly a third (D-045, T3-Q1).",
            "The denominator is the panel minus the three test-box targets, NOT the validation box: "
            "ffff-val does not exist yet, so this set shares instrument, library and cell lines with "
            "the test box and the validation-to-test gap cannot be measured from it.",
        ],
    }


def measure_2(bank: dict) -> dict:
    routes = bank["routes"]
    naming = sorted(rid for rid, r in routes.items()
                    if str(r["distinguishing_observable_from_lookalikes"]).strip())
    purchasable = sorted(rid for rid, r in routes.items() if r["observable_purchasable_in_box"])
    indirect = sorted(rid for rid, r in routes.items()
                      if not str(r["indirect_test_in_box"]).strip().lower().startswith("none"))
    lookalikes = sorted(rid for rid, r in routes.items() if r["is_death"] is False)
    veto_map = {line: sorted(rid for rid, r in routes.items()
                             if r["is_death"] is not False
                             and r["cell_line_switch"][line]["verdict"].startswith(rb.VETO_PREFIXES))
                for line in rb.CELL_LINES}
    return {
        "n_routes": len(routes),
        "n_lookalikes_returned_on_every_call": len(lookalikes),
        "lookalike_ids": lookalikes,
        "n_routes_naming_a_distinguishing_observable": len(naming),
        "n_routes_whose_observable_is_purchasable_in_box": len(purchasable),
        "n_routes_with_an_indirect_test_in_box": len(indirect),
        "indirect_test_route_ids": indirect,
        "death_routes_vetoed_per_cell_line": {k: len(v) for k, v in veto_map.items()},
        "death_routes_vetoed_per_cell_line_ids": veto_map,
        "the_measure_of_the_zero": (
            "0 purchasable is measured against ffff-proto5's 13-item menu as implemented on "
            "2026-12-02 and nothing wider. It is NOT a claim that no such assay exists, nor that no "
            "public dataset could grade a death route - that is a separate survey with its own "
            "measure (T3-Q5: 47 query strings over 6 databases on 2026-12-02)."),
        "what_this_does_not_cover": [
            "It counts whether a measurement is NAMED and whether it is on the menu. For nine of "
            "the non-purchasable observables no primary assay record was opened, so whether the "
            "named measurement would in fact separate the route from senescence, differentiation "
            "and slower division is reasoned, not measured.",
            "A veto count is per cell line, not per residue, so it cannot move a per-residue score "
            "and is not meant to.",
        ],
    }


def _assay_changes(path: str) -> set:
    with open(path, newline="", encoding="utf-8") as fh:
        return {(r["position"], r["ref_aa"], r["alt_aa"]) for r in csv.DictReader(fh)}


def measure_3(bank: dict, sources: dict) -> dict:
    """BRCA1 agreement against D-050's 18 changes. Reported, never tuned on."""
    if not (os.path.isfile(ASSAY_ACTIVITY) and os.path.isfile(ASSAY_BINDING)):
        return {"status": "assay files not found", "paths": [ASSAY_ACTIVITY, ASSAY_BINDING]}
    both = _assay_changes(ASSAY_ACTIVITY) & _assay_changes(ASSAY_BINDING)
    screen, screen_any = set(), {}
    with open(SCORABILITY, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["gene"] != "BRCA1":
                continue
            key = (row["position"], row["ref_aa"], row["alt_aa"])
            screen_any[key] = row["category"]
            if "Missense" in row["category"]:
                screen.add(key)
    overlap = sorted(both & screen, key=lambda t: (int(t[0]), t[2]))
    overlap_any = sorted(both & set(screen_any), key=lambda t: (int(t[0]), t[2]))
    non_missense = [("".join((r, p, al)), screen_any[(p, r, al)])
                    for p, r, al in overlap_any if (p, r, al) not in screen]
    tier1 = chains = 0
    for position, ref_aa, alt_aa in overlap:
        res = rb.route_bank("BRCA1", int(position), ref_aa, alt_aa, "HAP1",
                            bank=bank, sources=sources)
        t1 = [x for x in res["candidate_routes"] if x["tier"] == 1]
        tier1 += bool(t1)
        chains += bool([x for x in t1 if x["chain_fully_sourced"]])
    return {
        "n_changes_with_both_assays_and_a_screen_row": len(overlap),
        "n_changes_any_category": len(overlap_any),
        "non_missense_among_them": non_missense,
        "my_measure": (
            "distinct (position, ref_aa, alt_aa) keys present in BOTH MaveDB deposits "
            "(urn:mavedb:00000003-a-2 activity and -b-2 BARD1 binding, every key carrying a numeric "
            "value) AND present as a BRCA1 row of scorability.csv. Missense rows only for the "
            "headline count; the any-category count adds stop-gains."),
        "expected_from_D_050": 18,
        "discrepancy_not_resolved": (
            f"D-050 records 18 changes carrying both readouts plus a screen log fold change; this "
            f"measure finds {len(overlap_any)} in both assays with a screen row, of which "
            f"{len(overlap)} are missense and {len(non_missense)} are not "
            f"({', '.join(f'{c} ({cat})' for c, cat in non_missense) or 'none'}). The 20 matches "
            "D-050's own statement that 20 of our 143 BRCA1 changes fall inside residues 2-304 and "
            "all 20 are measured by the assays, so the gap is in how the 18 was narrowed - most "
            "likely a different BRCA1 change list (D-050's screen set rather than this table) or a "
            "label-level filter. NOT VERIFIED: resolving it would need the per-case BRCA1 table "
            "under starter/sandboxes/ffff-proto5/private/, which this script does not open. The "
            "number quoted here is mine with the measure attached; D-050's 18 is left standing and "
            "flagged for the project to settle. Neither number changes the verdict below."),
        "changes": ["".join((ref, pos, alt)) for pos, ref, alt in overlap],
        "n_for_which_route_bank_names_a_tier_1_route": tier1,
        "n_for_which_route_bank_states_a_fully_sourced_chain": chains,
        "verdict": (
            "NOT EVALUABLE, and the reason is structural rather than a shortfall in effort. BRCA1 is "
            "a node of NO route in this bank, so the skill returns no tier-1 route and no chain "
            "starting at the damaged gene for any of these changes. There is therefore nothing for "
            "the measured mechanism to agree or disagree with, and the agreement count is 0 of "
            f"{len(overlap)} by that construction, not by a mismatch of claims. An agreement "
            "statistic computed here would be a statistic about an empty set."),
        "caveat_that_travels_with_all_18": (
            "NEITHER assay is in human cells. The activity assay is in vitro phage display of "
            "BRCA1 RING-domain autoubiquitination; the binding assay is a yeast two-hybrid for the "
            "BRCA1-BARD1 heterodimer; our lethality readout is in human cancer lines. So a measured "
            "loss of BARD1 binding in yeast and a depletion in HAP1 are two different systems, and "
            "the comparison is a HYPOTHESIS about mechanism, not ground truth for it (D-050)."),
        "quarantine_statement": (
            "BRCA1 is one of ffff-proto5's three target proteins. This measure was COMPUTED AND "
            "REPORTED, and nothing was tuned on it: no threshold, no parameter and no route-bank "
            "content was chosen using these rows. The inputs are the public MaveDB deposits "
            "urn:mavedb:00000003-a-2 and -b-2 and the public screen table. Nothing under "
            "starter/sandboxes/ffff-proto5/private/ was opened by this script."),
        "what_this_does_not_cover": [
            "The assay window, not assay coverage, is the limit: only 20 of our 143 BRCA1 changes "
            "fall inside residues 2-304 (the RING-domain region where BARD1 binds), and all 20 are "
            "measured by the assays. Widening it needs a different deposit, not more rows.",
            "18 cases in one domain of one protein measured in two non-human systems is a worked "
            "demonstration, not an evaluation set.",
        ],
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("MEASURE 1")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(_HERE, "T3-Q3-chain-measures.json"))
    ap.add_argument("--bank-dir", default=None)
    a = ap.parse_args(argv)

    bank = rb.load_bank(a.bank_dir)
    sources = rb.load_sources()
    rows = read_fatal_missense(SCORABILITY)
    m1 = measure_1(bank, sources, rows)
    m2 = measure_2(bank)
    m3 = measure_3(bank, sources)

    print("MEASURE 1  chain completeness over fatal missense changes of the 44 non-test-box genes")
    print(f"  denominator                                      : "
          f"{m1['denominator_fatal_missense_rows']} fatal missense rows "
          f"(mean_lfc <= that line's control 5th percentile, verdict 'measured')")
    print(f"  1a strict, entry arrow counted                    : "
          f"{m1['m1a_strict_with_entry_arrow']}   <- zero BY CONSTRUCTION, read m1a_note")
    print(f"  1b gene is a node of a fully sourced, non-vetoed route: "
          f"{m1['m1b_relaxed_gene_is_node_of_a_fully_sourced_non_vetoed_route']}")
    print(f"  1c gene is a node of any non-vetoed route         : "
          f"{m1['m1c_weakest_gene_is_node_of_any_non_vetoed_route']}")
    print(f"  1b by gene                                        : {m1['m1b_per_gene']}")
    print(f"  1b by cell line                                   : {m1['m1b_per_cell_line']}")
    print(f"  1b routes used                                    : {m1['m1b_routes_used']}")
    print("MEASURE 2  the look-alike audit, re-run from the files")
    print(f"  routes naming a distinguishing observable         : "
          f"{m2['n_routes_naming_a_distinguishing_observable']} of {m2['n_routes']}")
    print(f"  of those, PURCHASABLE from the 13-item menu       : "
          f"{m2['n_routes_whose_observable_is_purchasable_in_box']}")
    print(f"  with an indirect test in the box                  : "
          f"{m2['n_routes_with_an_indirect_test_in_box']} {m2['indirect_test_route_ids']}")
    print(f"  look-alikes returned on every call                : "
          f"{m2['n_lookalikes_returned_on_every_call']} {m2['lookalike_ids']}")
    print(f"  death routes vetoed per line                      : "
          f"{m2['death_routes_vetoed_per_cell_line']}")
    print("MEASURE 3  BRCA1, against D-050's changes with both a lethality readout and a mechanism")
    print(f"  changes with both assays and a screen row         : "
          f"{m3.get('n_changes_with_both_assays_and_a_screen_row')} missense, "
          f"{m3.get('n_changes_any_category')} any category "
          f"(D-050 records {m3.get('expected_from_D_050')}; discrepancy reported, NOT resolved)")
    print(f"  route_bank names a tier-1 route for               : "
          f"{m3.get('n_for_which_route_bank_names_a_tier_1_route')}")
    print(f"  route_bank states a fully sourced chain for       : "
          f"{m3.get('n_for_which_route_bank_states_a_fully_sourced_chain')}")
    print(f"  verdict: {m3.get('verdict')}")

    payload = {"measure_1_chain_completeness": m1, "measure_2_lookalike_audit": m2,
               "measure_3_brca1_agreement": m3,
               "no_mcc_because": (
                   "The lethality oracle is a log fold change table and it carries no information "
                   "about which death route was taken (D-018). A correlation coefficient against it "
                   "would measure nothing while looking like a score. There is therefore no "
                   "comparison here against the physics baseline's missense MCC +0.091 nor against "
                   "the pooled ceiling (+0.441 estimated, D-030; superseded by +0.7578 measured "
                   "from a true replicate, commit 675fd99)."),
               "validation_box_status": (
                   "ffff-val does not exist yet (BACKLOG.md). Measure 1 is computed on the 44 panel "
                   "genes that are not ffff-proto5 targets, which shares instrument, guide library "
                   "and cell lines with the test box and is therefore NOT an independent validation "
                   "box. No test-box score is reported and none was computed.")}
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=1)
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
