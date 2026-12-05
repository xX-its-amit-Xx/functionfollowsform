"""T3-Q3-validate_routes.py - validate the 18-file route bank and re-run its two audits as code.

    python -P aiscientist/track1-firstprinciples/T3-Q3-validate_routes.py
    python -P aiscientist/track1-firstprinciples/T3-Q3-validate_routes.py --bank-dir <dir> --out <json>

Exit code 0 when the bank obeys T3-Q3-SCHEMA.md, 1 on any schema failure, with one line per failure
naming the file and the field.

WHY A COUNT CHANGING IS NOT A FAILURE. The two audits below are measurements of the bank, not
assertions about it. If a route gains a purchasable observable because the box starts selling a
cell-state readout, the count changes and that CHANGE IS THE RESULT - the honest headline of this
whole queen's work is "0 of 18 routes have a distinguishing observable purchasable from the box",
and the day that becomes 1 of 18 is the day task 3 becomes partly gradeable. So a changed count is
printed, loudly, and does not fail the run. What fails the run is a file that CONTRADICTS itself -
for example claiming a purchasable observable with a menu key that is not on the menu.

THE TWO AUDITS
  (a) Coverage against an independent controlled vocabulary: how many of the 15 regulated
      cell-death modalities named by the Nomenclature Committee on Cell Death (NCCD) 2018 consensus
      have a file, and how many of those are registered by definition only - meaning no arrow-level
      primary record was opened for them, so they are registered, not curated.
      Expected on 2026-12-02: 15 of 15, 3 definition-only.
  (b) The look-alike audit: how many routes name a measurement that would distinguish them from
      "the cell is alive and dividing more slowly", how many of those measurements can actually be
      bought from this box's 13-item menu, and how many have an indirect test (something the box
      CAN do that bears on whether the route is AVAILABLE in a line - never on whether a change
      TOOK it). Expected on 2026-12-02: 18 name one, 0 purchasable, 5 with an indirect test.

TEST THAT WAS ACTUALLY RUN (2026-12-02, this machine):

    > python -P aiscientist/track1-firstprinciples/T3-Q3-validate_routes.py
    SCHEMA: 18 file(s) checked, 0 failure(s), 1 warning(s)
      warning: T3-Q3-R06-pyroptosis.json: cell_line_switch[HAP1].verdict
               'unknown_derivation_permits' is not in T3-Q3-SCHEMA.md's vocabulary; treated as
               neither a veto nor a capability
    AUDIT (a) NCCD 2018 coverage  : of 15 modalities, with a file: 15  [as expected]
                                    definition-only routes: 3  [as expected]  (R11, R14, R15)
    AUDIT (b) routes naming a distinguishing observable: 18  [as expected]
              routes whose observable is PURCHASABLE   : 0  [as expected]
              routes with an indirect test in the box  : 5  [as expected]  (L03, R01, R02, R03, R07)
    BANK      route files: 18  [as expected]; arrows: 62  [as expected]; unsourced arrows: 2
    VETO MAP per cell line        : HAP1 2, OVCAR8 4, MELJUSO 3, A375 3, HA1E 4 of 15 death routes
    wrote aiscientist/track1-firstprinciples/T3-Q3-audit-rerun.json
    exit 0

RESOLVED 2026-12-05 (D-221). The warning below fired for months and is now gone: R06's HAP1
verdict is `not_excluded_by_derivation_but_unknown`, a term already in the schema's list and already
used by R14. The builder was changed as well as the route file, so a rebuild cannot restore the
coinage. This validator now reports 0 failures and 0 warnings, and the veto map did not move,
because both terms are `unknown`-family. The original note is kept because its REASONING is the
point and still governs the next such case:

ONE WARNING WAS A REAL FINDING, not noise: R06 (pyroptosis) carried the verdict
`unknown_derivation_permits` for HAP1, which is not in T3-Q3-SCHEMA.md's verdict vocabulary. It is
an `unknown`-family verdict, so the skill treats it as neither a veto nor a capability and the route
still appears as a candidate - which is the safe direction. Either the schema's list or the builder
needs the word added; a verdict outside the vocabulary is exactly how a new veto would get silently
ignored, so it is printed rather than normalised.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, os.path.join(_ROOT, "aiscientist", "skills"))

import route_bank as rb                                     # noqa: E402

# The 15 regulated-cell-death modalities of the NCCD 2018 consensus (Galluzzi L, Vitale I,
# Aaronson SA, et al. Molecular mechanisms of cell death: recommendations of the Nomenclature
# Committee on Cell Death 2018. Cell Death Differ. 2018;25(3):486-541, PMID 29362479, Box 1
# "Operational definitions", read PART). Listed here so the coverage audit compares the bank
# against a vocabulary it did not itself write.
NCCD2018_RCD_MODALITIES = (
    "Intrinsic apoptosis",
    "Extrinsic apoptosis",
    "MPT-driven necrosis",
    "Necroptosis",
    "Ferroptosis",
    "Pyroptosis",
    "Parthanatos",
    "Entotic cell death",
    "NETotic cell death",
    "Lysosome-dependent cell death",
    "Autophagy-dependent cell death",
    "Immunogenic cell death",
    "Cellular senescence",
    "Mitotic catastrophe",
    "Anoikis",
)

EXPECTED = {
    "nccd_modalities": 15,
    "nccd_with_a_file": 15,
    "definition_only": 3,
    "routes_naming_an_observable": 18,
    "routes_with_purchasable_observable": 0,
    "routes_with_an_indirect_test": 5,
    "n_route_files": 18,
    "n_steps": 62,
    "n_steps_unsourced": 2,
}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("THE TWO AUDITS")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bank-dir", default=None, help="route-bank directory to validate")
    ap.add_argument("--out", default=os.path.join(_HERE, "T3-Q3-audit-rerun.json"),
                    help="where to write the audit re-run")
    a = ap.parse_args(argv)

    failures = []
    try:
        bank = rb.load_bank(a.bank_dir)
    except rb.BankError as exc:
        print(f"SCHEMA FAILURE: {exc}", file=sys.stderr)
        return 1
    routes = bank["routes"]
    warnings = list(bank["warnings"])

    # ---- extra checks the loader does not make, because they are audit-level, not load-level ----
    for rid, route in sorted(routes.items()):
        if route["is_death"] is False and not rid.startswith("L"):
            failures.append(f"{rid}: is_death is false but the route id is not an L-prefixed look-alike")
        if route["is_death"] is not False and rid.startswith("L"):
            failures.append(f"{rid}: an L-prefixed look-alike must have is_death false")
        # `definition_only` means no ARROW-LEVEL PRIMARY record was opened. Reading the consensus
        # vocabulary's own definition PART is exactly what such a route rests on, so that is not a
        # contradiction; a primary_research arrow read FULL or PART would be.
        if route["definition_only"]:
            primary = [s["step_id"] for s in route["steps"]
                       if s["source_type"] == "primary_research"
                       and s["read_method"] in ("FULL", "PART")]
            if primary:
                warnings.append(
                    f"{rid}: flagged definition_only yet {', '.join(primary)} cite primary research "
                    "read FULL or PART; one of the two is wrong")
        if not str(route["distinguishing_observable_from_lookalikes"]).strip():
            failures.append(f"{rid}: distinguishing_observable_from_lookalikes is empty")

    for f in failures:
        print(f"SCHEMA FAILURE: {f}", file=sys.stderr)
    print(f"SCHEMA: {len(routes)} file(s) checked, {len(failures)} failure(s), "
          f"{len(warnings)} warning(s)")
    for w in warnings:
        print(f"  warning: {w}")

    # ---- audit (a): coverage against the NCCD 2018 vocabulary ----
    terms = {str(r["nccd2018_term"]) for r in routes.values()}

    def norm(text: str) -> str:
        """Lowercase alphanumerics only, so 'MPT-driven necrosis' matches 'Mitochondrial
        permeability transition (MPT)-driven necrosis' without a hand-written alias table."""
        return "".join(c for c in text.lower() if c.isalnum())

    covered, missing = [], []
    for modality in NCCD2018_RCD_MODALITIES:
        key = norm(modality)
        hit = next((rid for rid, r in sorted(routes.items())
                    if key and (key in norm(str(r["nccd2018_term"]))
                                or norm(str(r["nccd2018_term"])) in key)), None)
        (covered if hit else missing).append((modality, hit))
    definition_only = sorted(rid for rid, r in routes.items() if r["definition_only"])

    # ---- audit (b): the look-alike audit ----
    naming = sorted(rid for rid, r in routes.items()
                    if str(r["distinguishing_observable_from_lookalikes"]).strip())
    purchasable = sorted(rid for rid, r in routes.items() if r["observable_purchasable_in_box"])
    indirect = sorted(rid for rid, r in routes.items()
                      if not str(r["indirect_test_in_box"]).strip().lower().startswith("none"))

    # ---- the veto map, which is what the cell-line switch buys the agenda ----
    veto_map = {}
    for line in rb.CELL_LINES:
        vetoed = sorted(rid for rid, r in routes.items()
                        if r["is_death"] is not False
                        and r["cell_line_switch"][line]["verdict"].startswith(rb.VETO_PREFIXES))
        veto_map[line] = vetoed
    n_death = sum(1 for r in routes.values() if r["is_death"] is not False)

    def flag(label, got, key):
        want = EXPECTED[key]
        return f"{label} {got}" + ("  [as expected]" if got == want
                                   else f"  [CHANGED from {want}: this change is the result, "
                                        f"not an error - read it]")

    print(flag("AUDIT (a) NCCD 2018 coverage  : of 15 modalities, with a file:", len(covered),
               "nccd_with_a_file"))
    print(flag("                                definition-only routes:", len(definition_only),
               "definition_only") + f"  ({', '.join(definition_only)})")
    if missing:
        print("                                NOT covered: " +
              ", ".join(m for m, _ in missing))
    print(flag("AUDIT (b) routes naming a distinguishing observable:", len(naming),
               "routes_naming_an_observable"))
    print(flag("          routes whose observable is PURCHASABLE   :", len(purchasable),
               "routes_with_purchasable_observable"))
    print(flag("          routes with an indirect test in the box  :", len(indirect),
               "routes_with_an_indirect_test") + f"  ({', '.join(indirect)})")
    print(flag("BANK      route files:", bank["n_route_files"], "n_route_files")
          + flag("; arrows:", bank["n_steps"], "n_steps")
          + flag("; unsourced arrows:", bank["n_steps_unsourced"], "n_steps_unsourced"))
    print(f"VETO MAP per cell line        : " + ", ".join(
        f"{line} {len(v)}" for line, v in veto_map.items()) + f" of {n_death} death routes")

    payload = {
        "run_date": "computed at run time; see file mtime",
        "bank_directory": bank["directory"],
        "schema_failures": failures,
        "schema_warnings": warnings,
        "audit_a_nccd2018_coverage": {
            "modalities_in_vocabulary": len(NCCD2018_RCD_MODALITIES),
            "modalities_with_a_file": len(covered),
            "modalities_without_a_file": [m for m, _ in missing],
            "mapping": {m: rid for m, rid in covered},
            "definition_only_routes": definition_only,
            "expected_on_2026_12_02": {"with_a_file": 15, "definition_only": 3},
        },
        "audit_b_lookalike_audit": {
            "routes_naming_a_distinguishing_observable": naming,
            "routes_whose_observable_is_purchasable_in_box": purchasable,
            "routes_with_an_indirect_test_in_box": indirect,
            "expected_on_2026_12_02": {"naming": 18, "purchasable": 0, "indirect": 5},
            "what_this_count_does_not_cover": (
                "It counts whether a MEASUREMENT IS NAMED and whether that measurement is on the "
                "box's menu. It does not check that the named measurement would in fact separate "
                "the route from senescence, differentiation and slower division - for nine of the "
                "non-purchasable observables no primary assay record was opened, so those rows are "
                "reasoned, not measured (T3-Q6 cannot-say 9). And a count of 0 purchasable is "
                "measured against this box's 13-item menu on 2026-12-02 and nothing wider."),
        },
        "veto_map_per_cell_line": veto_map,
        "n_death_routes": n_death,
        "bank_version": {
            "n_route_files": bank["n_route_files"],
            "n_steps": bank["n_steps"],
            "n_steps_unsourced": bank["n_steps_unsourced"],
            "box_menu_at_curation": list(bank["box_menu_at_curation"]),
            "nccd2018_terms_present": sorted(terms),
        },
    }
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=1)
    print(f"wrote {a.out}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
