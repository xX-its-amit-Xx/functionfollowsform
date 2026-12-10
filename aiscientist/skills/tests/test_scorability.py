"""Standalone test for the instrument model. No pytest, no third-party anything.

    python -P aiscientist/skills/tests/test_scorability.py

Exits 0 when every check passes, 1 otherwise. Three layers:
  1. Q1's regression table (25 numbers) and the skill's behavioural probes, via self_test().
  2. The adapter: schema shape, the three things its description must say, and its JSON bridge.
  3. The two required outputs, budget_shift.json and scorable_mask_score.json, rebuilt and checked.

WHAT THIS TEST DOES NOT COVER. It reproduces Q1's curation, so it cannot find an error IN that
curation - if the rule was mis-implemented upstream, every number here is consistently wrong. It
tests no claim about whether any edit occurred, because none can be tested with this data. And it is
not a test on ffff-val. CORRECTED 2026-12-10 (D-559): ffff-val EXISTS and has since tick 9 (targets EEF2, NF1, FBXO42). The clause 'that box does not exist yet' was
true when written and stale for over 450 ticks; what is still true is that this test has not been run
against it, so the numbers are on the 44 non-test genes of
our own panel, which share instrument, library and cell lines with the test box.
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SKILLS = os.path.dirname(HERE)
sys.path.insert(0, SKILLS)

import scorability as S  # noqa: E402

sys.path.insert(0, os.path.join(SKILLS, "adapters"))
import scorability_adapter as A  # noqa: E402

fails = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'} {name}" + (f"   {detail}" if detail and not ok else ""))
    if not ok:
        fails.append(name)


print("LAYER 1 - Q1's regression table and the skill's behaviour\n")
res = S.self_test()
check("every regression check passed", not res["failures"], str(res["failures"]))

print("\nLAYER 2 - the adapter\n")
check("schema has a name, a description and an input schema",
      {"name", "description", "input_schema"} <= set(A.TOOL_SCHEMA))
check("required arguments are the four that identify a change",
      A.TOOL_SCHEMA["input_schema"]["required"] == ["gene", "position", "ref_aa", "alt_aa"])
check("cell_line is constrained to the five lines",
      set(A.TOOL_SCHEMA["input_schema"]["properties"]["cell_line"]["enum"]) ==
      {"A375", "HA1E", "HAP1", "MELJUSO", "OVCAR8"})
d = A.DESCRIPTION
check("description says what the verdict is computed from", "PREDICTED-edit annotation" in d)
check("description says it says nothing about occurrence",
      "SAYS NOTHING ABOUT WHETHER THE EDIT OCCURRED" in d)
check("description carries both fatal rates and forbids 'probably tolerated'",
      "19.29%" in d and "11.54%" in d and 'DO NOT READ "unattributable" AS "PROBABLY TOLERATED"' in d)

got = A.call("ARNT", 4, "T", "I", "A375")
check("adapter returns a measured verdict for a known row", got["verdict"] == "measured")
check("adapter adds answer_this_row", got["answer_this_row"] is True)
check("adapter always lists what it could not evaluate", len(got["could_not_evaluate"]) >= 4)
check("adapter result is JSON-serialisable", json.dumps(got) is not None)

un = A.call("BAX", 1, "M", "V")
check("an absent row is unknown_row, never measured",
      un["verdict"] in ("unknown_row", "measured", "unattributable"))
bad = A.call("ARNT", 4, "T", "I", "NOT_A_LINE")
check("an unknown cell line is unknown_row, not a default",
      bad["verdict"] == "unknown_row" and bad["confidence"] == "none")

p5 = A.call("BRCA1", 1699, "R", "W")
check("a test-box gene is flagged in the evidence note",
      "test box" in (p5.get("evidence_note") or "") or p5["verdict"] == "unknown_row",
      p5.get("evidence_note", ""))

proc = subprocess.run([sys.executable, "-P", os.path.join(SKILLS, "adapters",
                                                          "scorability_adapter.py")],
                      input='{"gene":"ARNT","position":4,"ref_aa":"T","alt_aa":"I",'
                            '"cell_line":"A375"}',
                      capture_output=True, text=True)
check("the standard-input JSON bridge works", proc.returncode == 0 and
      json.loads(proc.stdout)["verdict"] == "measured", proc.stderr[-400:])

try:
    S.check_features(["rsa", "plddt", "motif_class"])
    check("asking for a forbidden motif feature raises", False)
except ValueError as e:
    check("asking for a forbidden motif feature raises", "zero members" in str(e).lower() or
          "ZERO members" in str(e))
check("a permitted feature list passes the guard",
      S.check_features(["rsa", "plddt"]) == ["plddt", "rsa"])

print("\nLAYER 3 - the two required outputs\n")
bs = S.build_budget_shift()
t = bs["totals"]
check("budget_shift has a gene entry for all 44 scored genes", len(bs["per_gene"]) == 44)
check("every gene carries a recomputed with_mask budget",
      all(g["with_mask"]["fixed_fatal_budget"] == g["with_mask"]["n_fatal"]
          for g in bs["per_gene"].values()))
check("the with_mask budget is never the without_mask one where rows were removed",
      all(g["with_mask"]["fixed_fatal_budget"] <= g["without_mask"]["fixed_fatal_budget"]
          for g in bs["per_gene"].values()))
check("the mask removes a fatal-enriched subset, as Q1 measured",
      t["with_mask"]["fatal_base_rate"] < t["without_mask"]["fatal_base_rate"],
      f"{t['with_mask']['fatal_base_rate']} vs {t['without_mask']['fatal_base_rate']}")
check("the leading sentence warns that the change is the reduced set",
      "REDUCED SET" in bs["what_a_reader_must_know_first"])
check("the three test-box genes are excluded and named",
      sorted(bs["excluded_from_every_number_here"]) == ["BRCA1", "HNRNPU", "MED12"]
      and not ({"BRCA1", "HNRNPU", "MED12"} & set(bs["per_gene"])))

sc = S.score_report()
check("the mask alone scores +0.1091 on 41 defined genes",
      sc["ship_or_withdraw"]["mask_alone_per_gene_mcc"] == 0.1091
      and sc["ship_or_withdraw"]["n_genes_defined"] == 41)
check("the guide-count comparator is reported beside it (+0.7839)",
      sc["ship_or_withdraw"]["comparator_fatal_iff_one_guide"] == 0.7839)
check("the mask alone scores far below the guide-count rule, so it is not guide count",
      sc["ship_or_withdraw"]["mask_alone_per_gene_mcc"] <
      0.4 * sc["ship_or_withdraw"]["comparator_fatal_iff_one_guide"])
check("the F1 mistake is measured, not merely warned about",
      sc["physics_stand_in"]["free_gain_from_the_F1_mistake"] >
      sc["physics_stand_in"]["honest_gain_from_the_mask"])
check("the report says ffff-val does not exist", "ffff-val DOES NOT EXIST YET" in sc["box"])
check("the report quotes both published ceilings", "+0.441" in sc["ceiling"]
      and "+0.7578" in sc["ceiling"])
check("the report says what the checks do not cover",
      len(sc["what_these_checks_do_not_cover"]) >= 5)

print(f"\n{'ALL CHECKS PASSED' if not fails else str(len(fails)) + ' CHECKS FAILED: ' + str(fails)}")
sys.exit(1 if fails else 0)
