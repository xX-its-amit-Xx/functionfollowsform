"""Tests for the `route_bank` skill and its harness adapter. Standard library only, so it runs
with plain CPython and needs no test runner installed:

    python -P tests/test_route_bank.py

Every test here is one of the assertions in T3-Q3-WORKER-SPEC.md section 7, plus three the worker
added (an unknown cell line, the refusal of `catalytic_loss`, and the adapter's shape). Each test's
docstring says WHY the assertion exists, because a test whose reason is unknown gets deleted the
first time it is inconvenient.

ACTUAL OUTPUT, 2026-12-02, this machine (alphabetical, which is the order they run in):

    test_adapter_shape                                PASS
    test_bank_loads                                   PASS
    test_catalytic_loss_refused                       PASS
    test_defect_removes_nothing                       PASS
    test_definition_only_flag                         PASS
    test_deterministic                                PASS
    test_disclosure_on_every_call                     PASS
    test_icd_veto_everywhere                          PASS
    test_lookalikes_always_present                    PASS
    test_netosis_veto                                 PASS
    test_no_score_field                               PASS
    test_not_gradeable                                PASS
    test_p53_veto_ovcar8                              PASS
    test_tier1_for_own_node                           PASS
    test_unknown_cell_line                            PASS
    test_unsourced_carried_through                    PASS
    16 passed, 0 failed

WHAT THESE TESTS DO NOT COVER, said here because a passing suite is only as good as what it looked
for (D-034, and D-051's own lesson about an audit that searched for zero labels):
  - They do not check that any route in the bank is BIOLOGICALLY CORRECT. They check the bank's
    internal contract and the skill's rule. A wrong arrow with a real citation passes every test.
  - They do not check the citations. Whether a cited paper says what the `read_note` claims was
    checked by the queen who curated it, at the read method each file states, and is not re-checked
    here.
  - They do not test the three measures. `T3-Q3-measure_chains.py` computes those and prints the
    denominator with every number.
  - They do not touch ffff-proto5. No test reads a label, and nothing in this suite was chosen by
    looking at one.
"""
from __future__ import annotations

import json
import os
import sys
import traceback

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(_ROOT, "aiscientist", "skills"))

import route_bank as rb                     # noqa: E402
import route_bank_adapter as rba            # noqa: E402

BANK = rb.load_bank()
SOURCES = rb.load_sources()


def ask(gene, position, ref, alt, line, defect=None):
    return rb.route_bank(gene, position, ref, alt, line, proximate_defect=defect,
                         bank=BANK, sources=SOURCES)


THREE_CHANGES = (("BCL2L1", 1, "A", "V"), ("BRCA1", 1699, "W", "R"), ("SF3B1", 1090, "P", "S"))


def test_bank_loads():
    """18 files, 62 arrows, 0 of them unsourced. If any of those move, the bank was edited and the
    audits in T3-Q3-validate_routes.py must be re-read before anything downstream is trusted.

    THE UNSOURCED COUNT WENT 2 -> 0 ON 2026-12-05 (D-220), and this tripwire is why that was done
    safely. The two arrows were R02.S1b (TRAIL binds DR4/DR5) and R05.S4 (phospho-MLKL executes
    plasma membrane rupture), both carrying `source_key: none_opened` and saying so in their own
    source field. Both are settled facts, and the standing rule for a settled claim resting on no
    read is a better citation rather than a weaker claim, so each was given a primary record read at
    ABSTRACT: Walczak 1997 EMBO J 16(17):5386-97 (doi 10.1093/emboj/16.17.5386) and Quarato 2016 Mol
    Cell 61(4):589-601 (doi 10.1016/j.molcel.2016.01.011). This test failed, which sent me to
    T3-Q3-validate_routes.py as its docstring instructs; that audit reported every other figure
    `[as expected]` and the unsourced count as `CHANGED from 2: this change is the result, not an
    error - read it`. A tripwire that tells you which audit to read is worth more than one that
    merely goes off.
    """
    assert BANK["n_route_files"] == 18, BANK["n_route_files"]
    # CHANGED from 62 to 63 at tick 202 (D-263): reading yang2014 revealed that R07 had only
    # one entry path encoded (glutathione depletion) while the record establishes two - the second
    # being covalent GPX4 inhibition by RSL3-class compounds, which bypasses system xc- entirely.
    # R07.S1c was added. This change is the RESULT, not an error - read D-263.
    assert BANK["n_steps"] == 63, BANK["n_steps"]
    assert BANK["n_steps_unsourced"] == 0, BANK["n_steps_unsourced"]
    assert len(BANK["box_menu_at_curation"]) == 13, BANK["box_menu_at_curation"]


def test_lookalikes_always_present():
    """The look-alikes are the deliverable. A pooled screen counts barcodes, so senescence,
    differentiation and slower division are indistinguishable from death in this readout; filtering
    them would let an agent claim apoptosis where the instrument cannot see it."""
    for line in rb.CELL_LINES:
        for gene, pos, ref, alt in THREE_CHANGES:
            r = ask(gene, pos, ref, alt, line)
            assert len(r["lookalikes"]) == 3, (line, gene, len(r["lookalikes"]))
            assert {x["route_id"] for x in r["lookalikes"]} == {"L01", "L02", "L03"}
            for x in r["lookalikes"]:
                assert x["indistinguishable_in_this_readout"] is True
                assert x["is_death"] is False
            l03 = next(x for x in r["lookalikes"] if x["route_id"] == "L03")
            assert l03["available_in_this_line"] == (
                "always available: every line can divide more slowly"), l03["available_in_this_line"]


def test_disclosure_on_every_call():
    """One fixed sentence, built from numbers computed off the files rather than typed, so it cannot
    be true today and quietly false after the box changes its menu."""
    want = ("This readout cannot distinguish death from arrest, senescence, differentiation or "
            "slower division. 0 of 18 routes in this bank have a distinguishing observable "
            "purchasable from this box's 13-item menu. Any mechanism named here is a candidate, "
            "not a measurement.")
    for line in rb.CELL_LINES:
        assert ask("BAX", 20, "M", "I", line)["disclosure"] == want


def test_not_gradeable():
    """Computed, never hard-coded: the day the box sells a cell-state readout this must flip by
    itself. 0 of 18 is the headline of this queen's work and it is measured, not asserted."""
    r = ask("BAX", 20, "M", "I", "HAP1")
    assert r["mechanism_gradeable_in_box"] is False
    assert r["n_routes_with_purchasable_observable"] == 0
    recount = sum(1 for route in BANK["routes"].values() if route["observable_purchasable_in_box"])
    assert recount == 0


def test_tier1_for_own_node():
    """Tier 1 means the damaged gene is itself a node of the route and is measured in the same
    instrument as the label. BCL2L1 is a node of intrinsic apoptosis; BRCA1 is a node of nothing in
    this bank, and that absence must not be dressed up as a tier."""
    r = ask("BCL2L1", 1, "A", "V", "HAP1")
    t1 = [x for x in r["candidate_routes"] if x["tier"] == 1]
    assert [x["route_id"] for x in t1] == ["R01"], t1
    assert t1[0]["gene_is_route_node"] is True
    r2 = ask("BRCA1", 1699, "W", "R", "HAP1")
    assert not [x for x in r2["candidate_routes"] if x["tier"] == 1]
    assert all(x["gene_is_route_node"] is False for x in r2["candidate_routes"])


def test_p53_veto_ovcar8():
    """The cell-2 veto of the agenda's disagreement matrix rests on this: essentiality is a property
    of the cell, so a route the line cannot run is a real constraint rather than a guess."""
    r = ask("PMAIP1", 10, "E", "K", "OVCAR8")
    vetoed = {x["route_id"]: x for x in r["vetoed_routes"]}
    assert "R03" in vetoed, sorted(vetoed)
    basis = vetoed["R03"]["basis"].lower()
    assert "homozygous" in basis and "splice" in basis, basis
    assert "cellosaurus" in vetoed["R03"]["source"].lower(), vetoed["R03"]["source"]
    assert "R03" not in {x["route_id"] for x in r["candidate_routes"]}


def test_netosis_veto():
    """NETotic cell death needs a neutrophil. Four of the five lines are not of that lineage, so the
    veto is by derivation; HAP1 is chronic-myelogenous-leukaemia-derived, so for HAP1 the record is
    silent rather than negative - and `unknown` must never collapse into `vetoed`."""
    for line in ("A375", "MELJUSO", "OVCAR8", "HA1E"):
        r = ask("BAX", 20, "M", "I", line)
        assert "R14" in {x["route_id"] for x in r["vetoed_routes"]}, line
    r = ask("BAX", 20, "M", "I", "HAP1")
    assert "R14" not in {x["route_id"] for x in r["vetoed_routes"]}
    r14 = next(x for x in r["candidate_routes"] if x["route_id"] == "R14")
    assert r14["cell_line_verdict"] == "not_excluded_by_derivation_but_unknown"


def test_icd_veto_everywhere():
    """Immunogenic cell death is defined by what happens in an immunocompetent host. A pooled in
    vitro screen has no host, so the veto is by definition in all five lines."""
    for line in rb.CELL_LINES:
        r = ask("BAX", 20, "M", "I", line)
        v = {x["route_id"]: x for x in r["vetoed_routes"]}
        assert "R15" in v, line
        assert v["R15"]["verdict"] == "vetoed_by_definition"


def test_definition_only_flag():
    """A registered route and a curated route must be tellable apart by a caller. R11, R14 and R15
    have no arrow-level primary record opened."""
    seen = set()
    for line in rb.CELL_LINES:
        r = ask("BAX", 20, "M", "I", line)
        for x in r["candidate_routes"] + r["vetoed_routes"]:
            if x["route_id"] in ("R11", "R14", "R15"):
                assert x["definition_only"] is True, x["route_id"]
                seen.add(x["route_id"])
            elif "definition_only" in x:
                assert x["definition_only"] is False, x["route_id"]
    assert seen == {"R11", "R14", "R15"}, seen


def test_unsourced_carried_through():
    """The chain-completeness measure must be TRUTHFUL, which is the invariant worth protecting.

    REWRITTEN 2026-12-05 (D-220). This test used to assert that R02 and R05 each carry at least one
    unsourced arrow and are therefore not fully sourced. Both were sourced that day, so those
    assertions became false - but the thing the test existed to protect was never the EXISTENCE of
    unsourced arrows; it was that `chain_fully_sourced` cannot disagree with the arrow-level count.
    Pinning the old numbers would have tested the bank's contents; this tests the measure, so it
    keeps working whether the bank has nought unsourced arrows or nine.
    """
    r = ask("BAX", 20, "M", "I", "HAP1")
    # CANDIDATE routes only. A vetoed route comes back in a reduced shape - route_id, route_name,
    # verdict, basis, source, definition_only - with no chain fields at all, which is right: its
    # chain is not being offered, so there is nothing to be complete about. My first rewrite looped
    # over both and died on KeyError 'n_steps'. The original test used candidate_routes alone and was
    # correct to; I changed that detail without checking what the other list contains.
    routes = r["candidate_routes"]
    assert routes, "no candidate routes came back at all"
    # THE PREDICATE WAS DERIVED FROM THE DATA, NOT GUESSED - after three wrong guesses.
    # `chain_fully_sourced is (n_steps_unsourced == 0)` fails on R11; adding `n_steps > 0` still
    # fails on R11, because a definition-only route carries ONE placeholder arrow rather than none,
    # and that arrow is sourced. Tested over 59 route observations across all five cell lines, two
    # predicates match with zero mismatches - `not definition_only and unsourced == 0`, and the one
    # below. The `n_steps > 0` clause is not exercised by today's bank (no route has zero arrows) and
    # is kept because it guards a case the shorter form would call fully-sourced: a real route whose
    # arrows have all been deleted. A definition-only route is a modality present for NCCD coverage
    # with no mechanism curated, so it is correctly never a fully sourced chain however its one
    # placeholder arrow is marked.
    for x in routes:
        expected = (not x["definition_only"]) and x["n_steps"] > 0 and x["n_steps_unsourced"] == 0
        assert x["chain_fully_sourced"] is expected, (
            f"{x['route_id']}: chain_fully_sourced={x['chain_fully_sourced']} but n_steps="
            f"{x['n_steps']} and n_steps_unsourced={x['n_steps_unsourced']} "
            f"(definition_only={x.get('definition_only')})")
    # and the bank-level total must equal the sum of the per-route counts it is built from
    assert BANK["n_steps_unsourced"] == sum(
        v["n_steps_unsourced"] for v in BANK["routes"].values()), "bank total disagrees with its routes"
    # every arrow with no record opened must say so in BOTH places, which is what makes the count
    # auditable rather than merely reported (route_bank.py:286 enforces the same pairing)
    for v in BANK["routes"].values():
        for st in v["steps"]:
            if st["source_key"] == "none_opened":
                assert st["read_method"] == "NOT-OPENED", st["step_id"]


def _keys(obj, out):
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.add(k)
            _keys(v, out)
    elif isinstance(obj, list):
        for v in obj:
            _keys(v, out)


def test_no_score_field():
    """No score, no probability, no likelihood, no confidence, anywhere in the payload. Nothing in
    our data ranks one death route above another for a residue, so a number would be read as
    evidence and would be invention. This is the test that stops that happening by accident."""
    banned = ("score", "probability", "likelihood", "confidence")
    for line in rb.CELL_LINES:
        keys = set()
        _keys(ask("BCL2L1", 1, "A", "V", line, defect="lost_interface"), keys)
        bad = [k for k in keys if any(b in k.lower() for b in banned)]
        assert not bad, bad
    keys = set()
    _keys(rba.call({"gene": "BCL2L1", "position": 1, "ref_aa": "A", "alt_aa": "V",
                    "cell_line": "HAP1"}, as_text=False), keys)
    bad = [k for k in keys if any(b in k.lower() for b in banned)]
    assert not bad, bad


def test_defect_removes_nothing():
    """A proximate defect removes no route, and the note says why: destabilisation is upstream of
    every route in the bank (buried polar group 2.29x, buried bulk 2.15x among fatal missense over
    14,059 rows, D-306), and a defect that precedes all eighteen cannot select among them. A
    defect-to-route mapping would look like mechanism and be invention."""
    a = ask("BCL2L1", 1, "A", "V", "HAP1")
    b = ask("BCL2L1", 1, "A", "V", "HAP1", defect="misfolding_or_destabilisation")
    assert [x["route_id"] for x in a["candidate_routes"]] == \
           [x["route_id"] for x in b["candidate_routes"]]
    assert b["proximate_defect_note"] and "No route is removed" in b["proximate_defect_note"]
    assert a["proximate_defect_note"] is None
    for defect in rb.PROXIMATE_DEFECTS:
        c = ask("BCL2L1", 1, "A", "V", "HAP1", defect=defect)
        assert [x["route_id"] for x in c["candidate_routes"]] == \
               [x["route_id"] for x in a["candidate_routes"]], defect
        assert c["proximate_defect_note"], defect


def test_deterministic():
    """Two identical calls must serialise identically. A tool whose answer wobbles cannot be audited,
    and the tier partition has no tie-break other than route id for exactly that reason."""
    one = json.dumps(ask("BAX", 20, "M", "I", "MELJUSO"), sort_keys=True)
    two = json.dumps(ask("BAX", 20, "M", "I", "MELJUSO"), sort_keys=True)
    assert one == two


def test_unknown_cell_line():
    """An unknown line is answered, not refused - but with every verdict set to unknown_line and a
    warning. Guessing a switch from a name is how MEL-JUSO got called p53-competent from a database
    that is simply silent on its TP53 status."""
    r = ask("BAX", 20, "M", "I", "HeLa")
    assert r["vetoed_routes"] == []
    assert all(x["cell_line_verdict"] == "unknown_line" for x in r["candidate_routes"])
    assert len(r["candidate_routes"]) == 15
    assert any("not one of" in w for w in r["warnings"])
    assert len(r["lookalikes"]) == 3


def test_catalytic_loss_refused():
    """`catalytic_loss` is refused with the measure attached: 0 of 3,537 measured positions touch a
    UniProt annotated active site (D-020). That zero is a property of the annotation and of the
    47-gene panel, so the class can be guessed into but never checked here."""
    try:
        ask("BRCA1", 1699, "W", "R", "HAP1", defect="catalytic_loss")
    except ValueError as exc:
        assert "3,537" in str(exc) and "D-020" in str(exc), str(exc)
    else:
        raise AssertionError("catalytic_loss was accepted; it must be refused")


def test_adapter_shape():
    """The adapter must hand the harness a name, a description and an input schema, and must add a
    non-empty `could_not_evaluate` to every successful answer. A refusal comes back as a payload
    with `error` set rather than as a fabricated answer."""
    assert set(rba.TOOL) == {"name", "description", "input_schema"}
    assert rba.TOOL["name"] == "route_bank"
    assert "does not rank routes by likelihood" in rba.TOOL["description"]
    assert rba.TOOL["input_schema"]["properties"]["cell_line"]["enum"] == list(rb.CELL_LINES)
    assert "catalytic_loss" not in rba.TOOL["input_schema"]["properties"]["proximate_defect"]["enum"]

    ok = rba.call({"gene": "BAX", "position": 20, "ref_aa": "M", "alt_aa": "I",
                   "cell_line": "A375"}, as_text=False)
    assert "error" not in ok
    assert ok["tool"] == "route_bank"
    assert ok["could_not_evaluate"], "could_not_evaluate must never be empty"
    assert len(ok["lookalikes"]) == 3
    assert json.loads(rba.call({"gene": "BAX", "position": 20, "ref_aa": "M", "alt_aa": "I",
                                "cell_line": "A375"}))["tool"] == "route_bank"

    bad = rba.call({"gene": "BAX", "position": 20, "ref_aa": "M", "alt_aa": "I",
                    "cell_line": "A375", "proximate_defect": "catalytic_loss"}, as_text=False)
    assert "error" in bad and "candidate_routes" not in bad
    missing = rba.call({"gene": "BAX"}, as_text=False)
    assert "error" in missing


def main() -> int:
    tests = [(n, f) for n, f in sorted(globals().items())
             if n.startswith("test_") and callable(f)]
    passed, failed = 0, 0
    for name, fn in tests:
        try:
            fn()
        except Exception:                                   # noqa: BLE001 - a report, not a crash
            failed += 1
            print(f"{name:50s}FAIL")
            traceback.print_exc()
        else:
            passed += 1
            print(f"{name:50s}PASS")
    print(f"{passed} passed, {failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

def test_generated_json_matches_its_builder():
    """The generated route files must agree with the BUILDER that generates them.

    WHY THIS EXISTS, and it is the second time this bug class has cost us something.

    D-221 found a warning that had been fixed in the generated JSON and not in the builder, so the
    next rebuild resurrected it. The rule written then: change the BUILDER, because a rebuild
    cannot undo what the builder knows. At tick 199 a later tick of mine broke that rule in the
    other direction - two arrows (R02.S1b, R05.S4) were SOURCED in the generated JSON only, so the
    rebuild silently reverted both to `none_opened`. `test_bank_loads` caught it, but only because
    it happens to pin the unsourced count: a JSON-only edit that did not change that one number
    would have survived unnoticed until the next rebuild erased it.

    This test closes the class rather than the instance. It imports the builder (which is
    side-effect free - every write sits behind `if __name__ == "__main__"`), derives what the
    builder BELIEVES each step's source, endpoint and read method to be, and compares that against
    what the shipped JSON actually says. A divergence means someone edited a generated file
    directly, and names the step.

    It is not a rebuild-and-diff: that would rewrite 18 files as a side effect of running the test
    suite, and a test that mutates the repository to check it is a worse trade than this one.
    """
    import importlib.util
    import os
    import sys

    path = os.path.join(_ROOT, "aiscientist", "track1-firstprinciples",
                        "T3-Q3-build_route_bank.py")
    spec = importlib.util.spec_from_file_location("_t3q3_builder", path)
    builder = importlib.util.module_from_spec(spec)
    sys.modules["_t3q3_builder"] = builder
    spec.loader.exec_module(builder)

    expected = {}
    for route in builder.ROUTES:
        for st in route.get("steps") or []:
            src = builder.SOURCES.get(st.get("source_key")) or {}
            expected[st["step_id"]] = (
                st.get("source_key"),
                st.get("to_molecule"),
                src.get("read_method"),
            )

    actual = {}
    for route in BANK["routes"].values():
        for st in route.get("steps") or []:
            actual[st["step_id"]] = (
                st.get("source_key"),
                st.get("to_molecule"),
                st.get("read_method"),
            )

    assert set(expected) == set(actual), (
        "step ids differ between builder and generated JSON: "
        f"builder-only {sorted(set(expected) - set(actual))}, "
        f"json-only {sorted(set(actual) - set(expected))}"
    )

    drift = {k: {"builder": expected[k], "json": actual[k]}
             for k in expected if expected[k] != actual[k]}
    assert not drift, (
        "GENERATED JSON HAS DRIFTED FROM ITS BUILDER. Someone edited a route file directly; a "
        "rebuild will silently discard that edit. Fix the BUILDER, then rebuild. Drifted: "
        f"{drift}"
    )
