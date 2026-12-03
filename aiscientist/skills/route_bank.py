"""route_bank - the named routes to death that a cell line does not rule out, and the three
look-alikes that are not death at all.

WHAT IT DOES. Given one amino-acid change in one named cell line - gene, residue position,
reference amino acid, substituted amino acid, cell line - it returns every named molecular route to
death that this cell line does not rule out, each with its molecular steps, each step's primary
source and how that source was read, and the one measurement that would distinguish that route from
the alternatives. On every call it also returns three LOOK-ALIKES that are not death at all -
cellular senescence, differentiation, and simply dividing more slowly - flagged as indistinguishable
in this readout. That last part is the point of the file. A pooled base-editing screen measures how
much a guide's DNA barcode is depleted from the population; a cell that dies, a cell that stops
dividing, a cell that differentiates and a cell that divides at 90% of the control rate all lose
barcode share, so the instrument cannot tell them apart (DECISIONS.md D-018). Without the
look-alikes an agent can quietly claim "apoptosis" where the instrument can see no such thing.

WHAT IT IS NOT. It is not a predictor and it carries no score, no ranking and no probability.
Nothing in our data ranks one death route above another for a given residue, so a number attached to
such a ranking would be read as evidence and would be invention. Instead the routes are partitioned
into three deterministic TIERS by a single property - whether the damaged gene, or any gene, of that
route is measured in our own 47-gene instrument - and the reason for each tier is printed in the
output as `why_this_tier`.

ABBREVIATIONS, spelled out because this file is read alone:
  LFC   log fold change: log2 of (a guide's barcode share at the end of the screen / its share at the
        start). Negative means the cells carrying that edit became rarer.
  MOMP  mitochondrial outer-membrane permeabilisation: BAX and BAK proteins oligomerise into a pore
        through the outer membrane of the mitochondrion, letting cytochrome c out into the cytosol.
  NCCD  Nomenclature Committee on Cell Death, whose 2018 consensus (Galluzzi et al., Cell Death and
        Differentiation 25:486-541) supplies the controlled vocabulary of route names.
  MCC   Matthews correlation coefficient, the project's lethality metric. This skill has none, on
        purpose: see "NO MCC" below.
  HGNC  HUGO Gene Nomenclature Committee, the authority for human gene symbols.

NO MCC, STATED UP FRONT. The oracle for lethality in this project is the log fold change table, and
that table contains no information about which death route was taken (D-018). A correlation
coefficient between this bank and that table would correlate a mechanism claim against a quantity
that carries no mechanism. There is therefore no MCC here, no comparison against the physics
baseline's missense MCC +0.091, and none against the pooled ceiling (+0.441 estimated, D-030;
superseded by +0.7578 measured from a true replicate, commit 675fd99). Three different measures are
reported instead, by `T3-Q3-measure_chains.py`.

GROUNDED IN. The 18 route files under `aiscientist/track1-firstprinciples/T3-Q3-routes/`, built by
`T3-Q3-build_route_bank.py` (Track 3 Queen 3, 2026-12-02): 62 arrows, 2 of them unsourced and
counted as such, 15 of the 15 NCCD 2018 regulated-cell-death modalities represented, 3 of those
registered by definition only. The bank is loaded from disk at run time and never embedded in this
code, because two arrows are known to be unsourced and will be corrected; a copy inside the code
would go stale silently.

HOW TO RUN IT

    python -P aiscientist/skills/route_bank.py --gene BCL2L1 --position 1 --ref A --alt V \
        --cell-line HAP1

    python -P aiscientist/skills/route_bank.py --gene BRCA1 --position 1699 --ref W --alt R \
        --cell-line OVCAR8 --proximate-defect misfolding_or_destabilisation --summary

TEST THAT WAS ACTUALLY RUN (2026-12-02, this machine, Windows, CPython):

    > python -P tests/test_route_bank.py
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
    (exit 0; the tests run alphabetically, which is why the order differs from the spec's table.)

AND THE THREE MEASURES, run the same day:

    > python -P aiscientist/track1-firstprinciples/T3-Q3-measure_chains.py
    MEASURE 1 chain completeness, 1365 fatal missense rows of the 44 non-test-box genes:
              0 strict (the entry arrow is sourced by nothing), 225 where the damaged gene is a node
              of a fully sourced non-vetoed route, 258 where it is a node of any non-vetoed route
    MEASURE 2 18 of 18 routes name a distinguishing observable; 0 purchasable; 5 indirect
    MEASURE 3 BRCA1: NOT EVALUABLE by construction - 0 tier-1 routes for a gene the bank has no
              node for, so there is nothing for the 18 measured mechanisms to agree with

WHAT IT CANNOT SAY - the short list; the full one is in `aiscientist/skills/route_bank.md`.
  1. It cannot say which route a change actually took. No route in the bank has a distinguishing
     observable purchasable from the box's 13-item menu (0 of 18), so the question is not merely
     unanswered, it is unaskable in this instrument.
  2. It cannot distinguish death from arrest, senescence, differentiation or slower division, and
     says so on every call in the `disclosure` field.
  3. "Catalytic loss" is untestable here: 0 of 3,537 measured positions touch a UniProt annotated
     active site (D-020). That is a property of the annotation and of the 47-gene panel, not of
     biology. The skill refuses the class rather than scoring it.
  4. A route whose cell-line switch rests on a citation rather than on our own measurement is
     labelled `cited` in `cell_line_rests_on`. Every brake-removal verdict is cited (Q2).
  5. A tier-1 route means the damaged gene is a node of that route and is measured in the same
     instrument as the label. It does NOT mean that damaging that gene runs that route.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys

# --------------------------------------------------------------------------------------------
# constants that are part of the contract
# --------------------------------------------------------------------------------------------

CELL_LINES = ("HAP1", "OVCAR8", "MELJUSO", "A375", "HA1E")

# The project's proximate-defect class list (D-020, D-027). `catalytic_loss` is deliberately absent.
PROXIMATE_DEFECTS = (
    "lost_interface",
    "misfolding_or_destabilisation",
    "mislocalisation",
    "splicing_or_rna_level",
    "dominant_negative_or_toxic_gain",
    "all_partners_lost_normal_abundance",
    "unexplained",
)

# THE SPELLING IS THE BOX'S, NOT OURS (D-208). Two of these seven names used to differ from the
# contract - `dominant_negative_or_gain_of_function` and `all_partners_lost_with_normal_abundance`
# - and the mismatch was not cosmetic: the validator below REJECTS any name not in the tuple, so a
# caller using the box's own published spelling got an error, and a grep for the box's name found
# zero skill files while this file carried the concept under another name. The box's `mechanism.class_*`
# field numbers them 0-6 in exactly this order, so the index into PROXIMATE_DEFECTS IS the class
# number the submission wants. The old spellings are accepted as aliases rather than dropped, because
# a rename that silently rejects a previously valid argument is a worse bug than the one it fixes.
PROXIMATE_DEFECT_ALIASES = {
    "dominant_negative_or_gain_of_function": "dominant_negative_or_toxic_gain",
    "all_partners_lost_with_normal_abundance": "all_partners_lost_normal_abundance",
}


def canonical_proximate_defect(name):
    """The box's spelling for a defect name, accepting our own former spellings."""
    return PROXIMATE_DEFECT_ALIASES.get(name, name)

# Four panel genes are NOT UniProt canonical (D-300). The skill holds no sequences, so it cannot
# check a position; it records which sequence the caller must have used, so a later numbering error
# is visible rather than silent.
NON_CANONICAL_SEQUENCE = {
    "BRCA1": "P38398-7",
    "HNRNPU": "Q00839-2",
    "NF1": "P21359-2",
    "PELP1": "ENSP00000301396",
}

READ_METHODS = ("FULL", "PART", "ABSTRACT", "NOT-OPENED", "OWN-REASONING")

# Verdict vocabulary from T3-Q3-SCHEMA.md. Anything outside it is reported as a warning, never
# silently coerced: an unrecognised verdict could be a new veto we are about to ignore.
KNOWN_VERDICTS = (
    "capable", "capable_in_principle_unmeasured", "capable_but_unprimed_hypothesis", "uncertain",
    "unknown", "unknown_prior_low", "probably_vetoed", "probably_vetoed_by_inference", "vetoed",
    "vetoed_by_definition", "not_excluded_by_derivation_but_unknown",
    "probably_vetoed_in_an_attached_screen", "depends_on_p53_status_see_R03", "always_available",
    "plausible_unmeasured", "unknown_cdkn2a_null", "unknown_immortalised",
)

VETO_PREFIXES = ("vetoed", "probably_vetoed")

# Our own screen measured these verdicts; everything else in the switch rests on a citation. Q2
# measured that our screen cannot rank the five lines once each line's dynamic range is divided out,
# so even a "measured" basis here is a per-line contrast, not a ranking.
MEASURED_SOURCE_KEYS = ("kingplan_f3",)

REQUIRED_TOP_LEVEL = (
    "route_id", "route_name", "nccd2018_term", "nccd2018_definition_verbatim", "is_death",
    "definition_only", "summary", "steps", "cell_line_switch",
    "distinguishing_observable_from_lookalikes", "observable_purchasable_in_box", "box_menu_item",
    "indirect_test_in_box", "panel_nodes", "cannot_say", "box_menu_at_curation", "n_steps",
    "n_steps_unsourced", "n_steps_read_full_or_part",
)

REQUIRED_STEP = (
    "step_id", "from_molecule", "to_molecule", "relation", "source", "source_key", "source_type",
    "read_method", "read_note", "cell_lines_capable", "distinguishing_observable",
    "purchasable_in_box", "box_menu_item",
)

DISCLOSURE_TEMPLATE = (
    "This readout cannot distinguish death from arrest, senescence, differentiation or slower "
    "division. {n_purchasable} of {n_routes} routes in this bank have a distinguishing observable "
    "purchasable from this box's {n_menu}-item menu. Any mechanism named here is a candidate, not a "
    "measurement."
)

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_DEFAULT_BANK_DIR = os.path.join(
    _REPO_ROOT, "aiscientist", "track1-firstprinciples", "T3-Q3-routes")
_DEFAULT_SOURCES_CSV = os.path.join(
    _REPO_ROOT, "aiscientist", "track1-firstprinciples", "T3-Q3-sources.csv")
_BUILDER_HINT = (
    "python -P aiscientist/track1-firstprinciples/T3-Q3-build_route_bank.py "
    "aiscientist/track1-firstprinciples/T3-Q3-routes")


class BankError(RuntimeError):
    """The bank on disk is missing, empty, or does not obey T3-Q3-SCHEMA.md."""


# --------------------------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------------------------

def bank_dir(explicit: str | None = None) -> str:
    """Where the 18 route files live. Explicit argument wins, then FFFF_ROUTE_BANK_DIR, then the
    repository's own copy."""
    return explicit or os.environ.get("FFFF_ROUTE_BANK_DIR") or _DEFAULT_BANK_DIR


def load_sources(path: str | None = None) -> dict:
    """The source registry, keyed by source_key. Optional: every arrow already carries its own
    citation and read method, so a missing registry degrades the `source` string in a veto record
    and nothing else."""
    path = path or _DEFAULT_SOURCES_CSV
    out = {}
    if not os.path.isfile(path):
        return out
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            out[row["source_key"]] = row
    return out


def _check_route(route: dict, path: str, seen_ids: dict, warnings: list) -> None:
    where = os.path.basename(path)
    for field in REQUIRED_TOP_LEVEL:
        if field not in route:
            raise BankError(f"{where}: missing required field '{field}' (T3-Q3-SCHEMA.md)")
    rid = route["route_id"]
    ok_id = (len(rid) == 3 and rid[0] in "RL" and rid[1:].isdigit())
    if not ok_id:
        raise BankError(f"{where}: route_id '{rid}' does not match ^(R|L)\\d{{2}}$")
    if rid in seen_ids:
        raise BankError(f"{where}: route_id '{rid}' already used by {seen_ids[rid]}")
    seen_ids[rid] = where

    if route["observable_purchasable_in_box"] != (route["box_menu_item"] is not None):
        raise BankError(
            f"{where}: observable_purchasable_in_box is {route['observable_purchasable_in_box']} "
            f"but box_menu_item is {route['box_menu_item']!r}; the schema makes them equivalent")
    if route["box_menu_item"] is not None and route["box_menu_item"] not in route["box_menu_at_curation"]:
        raise BankError(
            f"{where}: box_menu_item {route['box_menu_item']!r} is not one of the "
            f"{len(route['box_menu_at_curation'])} keys in box_menu_at_curation")
    if not isinstance(route["cannot_say"], list) or not route["cannot_say"]:
        raise BankError(f"{where}: cannot_say must be a non-empty list")

    switch = route["cell_line_switch"]
    if set(switch) != set(CELL_LINES):
        raise BankError(
            f"{where}: cell_line_switch keys are {sorted(switch)}; expected {sorted(CELL_LINES)}")
    for line, entry in switch.items():
        for field in ("verdict", "basis", "source_key"):
            if field not in entry:
                raise BankError(f"{where}: cell_line_switch[{line}] has no '{field}'")
        if entry["verdict"] not in KNOWN_VERDICTS:
            warnings.append(
                f"{where}: cell_line_switch[{line}].verdict '{entry['verdict']}' is not in "
                f"T3-Q3-SCHEMA.md's vocabulary; treated as neither a veto nor a capability")

    unsourced = 0
    for step in route["steps"]:
        for field in REQUIRED_STEP:
            if field not in step:
                raise BankError(f"{where}: step {step.get('step_id', '?')} has no '{field}'")
        sid = step["step_id"]
        if not sid.startswith(rid + ".S"):
            raise BankError(f"{where}: step_id '{sid}' does not start with '{rid}.S'")
        if step["read_method"] not in READ_METHODS:
            raise BankError(f"{where}: step {sid} read_method '{step['read_method']}' unknown")
        if step["source_key"] == "none_opened":
            unsourced += 1
            if step["read_method"] != "NOT-OPENED":
                raise BankError(
                    f"{where}: step {sid} is source_key none_opened but read_method is "
                    f"'{step['read_method']}'; an unsourced arrow must be NOT-OPENED")
        if step["purchasable_in_box"] != (step["box_menu_item"] is not None):
            raise BankError(
                f"{where}: step {sid} purchasable_in_box disagrees with box_menu_item")
    if unsourced != route["n_steps_unsourced"]:
        raise BankError(
            f"{where}: n_steps_unsourced says {route['n_steps_unsourced']} but "
            f"{unsourced} step(s) carry source_key none_opened")
    if len(route["steps"]) != route["n_steps"]:
        raise BankError(
            f"{where}: n_steps says {route['n_steps']} but the file has {len(route['steps'])}")
    if route["nccd2018_definition_verbatim"]:
        methods = {s["read_method"] for s in route["steps"]
                   if s["source_key"] in ("nccd2018",)}
        if methods and not methods & {"FULL", "PART"}:
            raise BankError(
                f"{where}: carries a verbatim NCCD 2018 quotation but no step reads that source "
                f"FULL or PART; verbatim quotation is allowed only from FULL or PART")


def load_bank(directory: str | None = None) -> dict:
    """Read and validate every route file. Raises rather than falling back: a silently stale or
    partial bank changes both audit counts without saying so, which is worse than a crash."""
    directory = bank_dir(directory)
    if not os.path.isdir(directory):
        raise BankError(
            f"No route-bank directory at {directory}. Build it with:\n  {_BUILDER_HINT}\n"
            "There is deliberately no built-in copy of the bank: a stale copy would be invisible.")
    paths = sorted(glob.glob(os.path.join(directory, "T3-Q3-*.json")))
    if not paths:
        raise BankError(
            f"The route-bank directory {directory} holds no T3-Q3-*.json files. Build it with:\n"
            f"  {_BUILDER_HINT}")
    routes, seen, warnings = {}, {}, []
    for path in paths:
        with open(path, encoding="utf-8") as fh:
            route = json.load(fh)
        _check_route(route, path, seen, warnings)
        routes[route["route_id"]] = route
    n_purchasable = sum(1 for r in routes.values() if r["observable_purchasable_in_box"])
    menus = {tuple(r["box_menu_at_curation"]) for r in routes.values()}
    return {
        "routes": routes,
        "directory": directory,
        "warnings": warnings,
        "n_route_files": len(routes),
        "n_steps": sum(r["n_steps"] for r in routes.values()),
        "n_steps_unsourced": sum(r["n_steps_unsourced"] for r in routes.values()),
        "n_routes_with_purchasable_observable": n_purchasable,
        "box_menu_at_curation": sorted(menus)[0] if len(menus) == 1 else sorted(
            {m for menu in menus for m in menu}),
        "curated": sorted({r.get("curated_by", "") for r in routes.values()})[-1],
    }


# --------------------------------------------------------------------------------------------
# the rule
# --------------------------------------------------------------------------------------------

def _is_veto(verdict: str) -> bool:
    return verdict.startswith(VETO_PREFIXES)


def _tier(route: dict, gene: str) -> tuple:
    """Three tiers, assigned by one property only: whether a gene of this route is measured in our
    own instrument. This is a statement about MEASURABILITY, never about likelihood."""
    nodes = route["panel_nodes"]
    if gene in nodes:
        return (1, "the damaged gene is itself a node of this route, and it is measured in the same "
                   "instrument as the label")
    if nodes:
        return (2, "this route has nodes measured in our own instrument, so its availability in this "
                   "line is testable with be_screen:<CELL LINE> purchases")
    return (3, "no node of this route is measured in our instrument; it is listed because it is a "
               "real published route that the cell line does not rule out")


def _source_string(source_key: str, sources: dict) -> str:
    row = sources.get(source_key)
    if not row:
        return f"source_key={source_key} (not in T3-Q3-sources.csv)"
    return f"{row['citation']} [read {row['read_method']}; source_key={source_key}]"


def _defect_note(proximate_defect: str | None) -> str | None:
    """`proximate_defect` constrains almost nothing, and the note says why rather than pretending.
    A defect-to-route mapping would look like mechanism and be invention (T3-Q3-WORKER-SPEC 3.4)."""
    if proximate_defect is None:
        return None
    base = ("No route is removed by a proximate defect. ")
    if proximate_defect == "splicing_or_rna_level":
        return base + (
            "An RNA-level defect reduces or alters the protein; the route taken then depends on what "
            "the protein was doing, and this bank adds no constraint.")
    if proximate_defect == "all_partners_lost_normal_abundance":
        return base + (
            "An RNA-level or upstream defect reduces or alters the protein and this bank adds no "
            "constraint. D-027: every tested partner lost at once with normal abundance means an "
            "upstream cofactor or nucleotide defect, not a lost interface.")
    return base + (
        "Destabilisation is the dominant testable proximate defect - buried polar group 2.29x and "
        "buried bulk 2.15x enrichment among fatal missense over 14,059 rows, against a "
        "protein-protein interface at 1.15x (D-306) - and it sits UPSTREAM of every route in this "
        "bank. A defect that precedes all eighteen routes cannot select among them.")


def route_bank(gene: str,
               position: int,
               ref_aa: str,
               alt_aa: str,
               cell_line: str,
               proximate_defect: str | None = None,
               bank: dict | None = None,
               bank_directory: str | None = None,
               sources: dict | None = None) -> dict:
    """Return the routes this cell line does not rule out, plus the three look-alikes.

    Raises ValueError on `proximate_defect="catalytic_loss"` (D-020: 0 of 3,537 measured positions
    touch a UniProt annotated active site, so the class is guessable-into and never checkable here)
    and on any class outside the project's list. An unknown cell line is NOT an error: the full
    candidate set comes back with every verdict set to `unknown_line` and a warning, because
    guessing a switch from a name is how a line's p53 status gets invented.
    """
    proximate_defect = (canonical_proximate_defect(proximate_defect)
                        if proximate_defect is not None else None)
    if proximate_defect is not None and proximate_defect not in PROXIMATE_DEFECTS:
        if proximate_defect == "catalytic_loss":
            raise ValueError(
                "catalytic_loss is not an available proximate defect in this box: 0 of 3,537 "
                "measured positions touch a UniProt annotated active site (D-020). That zero is a "
                "property of the annotation and of the 47-gene panel, not of biology. Use "
                "'unexplained' rather than a class no measurement here could ever check.")
        raise ValueError(
            f"proximate_defect {proximate_defect!r} is not one of {list(PROXIMATE_DEFECTS)}")

    bank = bank or load_bank(bank_directory)
    sources = sources if sources is not None else load_sources()
    routes = bank["routes"]
    warnings = list(bank["warnings"])

    line_known = cell_line in CELL_LINES
    if not line_known:
        warnings.append(
            f"cell_line {cell_line!r} is not one of {list(CELL_LINES)}. No switch applies, so every "
            "route is returned with verdict 'unknown_line'. A switch is never guessed from a name.")

    gene = gene.strip()
    all_nodes = {n for r in routes.values() for n in r["panel_nodes"]}
    if gene not in all_nodes:
        warnings.append(
            f"{gene} is not a node of any route in this bank, so no tier-1 route exists for it. "
            "That is normal and is NOT evidence that no route runs: most routes are downstream of "
            "the damaged protein, and the arrow from 'this residue changed' to 'this step fails' is "
            "the claim no database supplies.")

    seq_note = (
        f"{gene} is NOT UniProt canonical: positions must be numbered on {NON_CANONICAL_SEQUENCE[gene]} "
        "(D-300). This skill holds no sequences and did not check the position."
        if gene in NON_CANONICAL_SEQUENCE else
        "Position was not checked: this skill holds no sequences. The caller is responsible for "
        "numbering on the sequence the screen uses.")

    candidate_routes, vetoed_routes, lookalikes = [], [], []
    for rid in sorted(routes):
        route = routes[rid]
        entry = route["cell_line_switch"][cell_line] if line_known else {
            "verdict": "unknown_line",
            "basis": "this cell line is not in the bank; no switch applies",
            "source_key": "none_opened",
        }
        verdict, basis = entry["verdict"], entry["basis"]
        source = _source_string(entry["source_key"], sources)

        if route["is_death"] is False:                       # L01, L02, L03
            available = ("always available: every line can divide more slowly"
                         if verdict == "always_available" else f"{verdict}: {basis}")
            lookalikes.append({
                "route_id": rid,
                "route_name": route["route_name"],
                "is_death": False,
                "indistinguishable_in_this_readout": True,
                "distinguishing_observable": route["distinguishing_observable_from_lookalikes"],
                "observable_purchasable_in_box": route["observable_purchasable_in_box"],
                "box_menu_item": route["box_menu_item"],
                "available_in_this_line": available,
                "panel_nodes": list(route["panel_nodes"]),
                "n_steps_unsourced": route["n_steps_unsourced"],
                "cannot_say": list(route["cannot_say"]),
            })
            continue

        if line_known and _is_veto(verdict):
            vetoed_routes.append({
                "route_id": rid,
                "route_name": route["route_name"],
                "verdict": verdict,
                "basis": basis,
                "source": source,
                "definition_only": route["definition_only"],
            })
            continue

        tier, why = _tier(route, gene)
        candidate_routes.append({
            "route_id": rid,
            "route_name": route["route_name"],
            "nccd2018_term": route["nccd2018_term"],
            "is_death": route["is_death"],
            "tier": tier,
            "why_this_tier": why,
            "gene_is_route_node": gene in route["panel_nodes"],
            "cell_line_verdict": verdict,
            "cell_line_basis": basis,
            "cell_line_source": source,
            "cell_line_rests_on": ("measured" if entry["source_key"] in MEASURED_SOURCE_KEYS
                                   else "cited"),
            "summary": route["summary"],
            "steps": route["steps"],
            "distinguishing_observable": route["distinguishing_observable_from_lookalikes"],
            "observable_purchasable_in_box": route["observable_purchasable_in_box"],
            "box_menu_item": route["box_menu_item"],
            "indirect_test_in_box": route["indirect_test_in_box"],
            "panel_nodes": list(route["panel_nodes"]),
            "definition_only": route["definition_only"],
            "n_steps": route["n_steps"],
            "n_steps_unsourced": route["n_steps_unsourced"],
            "chain_fully_sourced": route["n_steps_unsourced"] == 0 and not route["definition_only"],
            "cannot_say": list(route["cannot_say"]),
        })

    candidate_routes.sort(key=lambda r: (r["tier"], r["route_id"]))

    disclosure = DISCLOSURE_TEMPLATE.format(
        n_purchasable=bank["n_routes_with_purchasable_observable"],
        n_routes=bank["n_route_files"],
        n_menu=len(bank["box_menu_at_curation"]))

    out = {
        "query": {
            "gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
            "cell_line": cell_line, "proximate_defect": proximate_defect,
            "sequence_identifier_note": seq_note,
        },
        "mechanism_gradeable_in_box": bank["n_routes_with_purchasable_observable"] > 0,
        "n_routes_with_purchasable_observable": bank["n_routes_with_purchasable_observable"],
        "candidate_routes": candidate_routes,
        "vetoed_routes": vetoed_routes,
        "lookalikes": lookalikes,
        "proximate_defect_note": _defect_note(proximate_defect),
        "disclosure": disclosure,
        "warnings": warnings,
        "bank_version": {
            "n_route_files": bank["n_route_files"],
            "n_steps": bank["n_steps"],
            "n_steps_unsourced": bank["n_steps_unsourced"],
            "box_menu_at_curation": list(bank["box_menu_at_curation"]),
            "curated": bank["curated"],
            "directory": bank["directory"],
        },
    }
    return out


# --------------------------------------------------------------------------------------------
# command line
# --------------------------------------------------------------------------------------------

def _summarise(result: dict) -> str:
    q = result["query"]
    lines = [
        f"{q['gene']} {q['ref_aa']}{q['position']}{q['alt_aa']} in {q['cell_line']}"
        + (f"  (proximate defect: {q['proximate_defect']})" if q["proximate_defect"] else ""),
        "",
        f"mechanism gradeable in this box : {result['mechanism_gradeable_in_box']} "
        f"({result['n_routes_with_purchasable_observable']} of "
        f"{result['bank_version']['n_route_files']} routes have a purchasable observable)",
        "",
        f"CANDIDATE ROUTES ({len(result['candidate_routes'])}), tier then route id, no ranking:",
    ]
    for r in result["candidate_routes"]:
        flag = " [definition only, registered not curated]" if r["definition_only"] else ""
        unsourced = (f" [{r['n_steps_unsourced']} unsourced arrow(s)]"
                     if r["n_steps_unsourced"] else "")
        lines.append(f"  T{r['tier']} {r['route_id']} {r['route_name']}{flag}{unsourced}")
        lines.append(f"       switch   : {r['cell_line_verdict']} (rests on {r['cell_line_rests_on']})")
        lines.append(f"       tell them apart by: {r['distinguishing_observable'][:150]}")
        lines.append(f"       buy next : {r['box_menu_item'] or 'NOTHING ON THE MENU BUYS THIS STEP'}")
        lines.append(f"       indirect : {r['indirect_test_in_box'][:150]}")
    lines += ["", f"VETOED IN THIS LINE ({len(result['vetoed_routes'])}):"]
    for r in result["vetoed_routes"]:
        lines.append(f"  {r['route_id']} {r['route_name']}: {r['verdict']}")
        lines.append(f"       because  : {r['basis'][:170]}")
    lines += ["", f"LOOK-ALIKES THAT ARE NOT DEATH ({len(result['lookalikes'])}), always returned:"]
    for r in result["lookalikes"]:
        lines.append(f"  {r['route_id']} {r['route_name']}")
        lines.append(f"       in this line: {r['available_in_this_line'][:150]}")
        lines.append(f"       tell apart  : {r['distinguishing_observable'][:150]}")
    if result["proximate_defect_note"]:
        lines += ["", "PROXIMATE DEFECT: " + result["proximate_defect_note"]]
    lines += ["", "DISCLOSURE: " + result["disclosure"]]
    for w in result["warnings"]:
        lines.append("WARNING: " + w)
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.split("HOW TO RUN IT")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene", required=True, help="HGNC gene symbol, e.g. BCL2L1")
    ap.add_argument("--position", required=True, type=int, help="residue number in the screen's sequence")
    ap.add_argument("--ref", required=True, help="one-letter reference amino acid")
    ap.add_argument("--alt", required=True, help="one-letter substituted amino acid")
    ap.add_argument("--cell-line", required=True,
                    help="one of " + ", ".join(CELL_LINES) + "; anything else returns unknown_line")
    ap.add_argument("--proximate-defect", default=None, choices=list(PROXIMATE_DEFECTS) + [None],
                    help="optional, from Track 1. catalytic_loss is refused on purpose (D-020).")
    ap.add_argument("--bank-dir", default=None,
                    help="override the route-bank directory (also FFFF_ROUTE_BANK_DIR)")
    ap.add_argument("--summary", action="store_true", help="print a readable summary, not JSON")
    a = ap.parse_args(argv)
    try:
        result = route_bank(a.gene, a.position, a.ref, a.alt, a.cell_line,
                            proximate_defect=a.proximate_defect, bank_directory=a.bank_dir)
    except (BankError, ValueError) as exc:
        print(f"route_bank refused: {exc}", file=sys.stderr)
        return 2
    print(_summarise(result) if a.summary else json.dumps(result, indent=1, sort_keys=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
