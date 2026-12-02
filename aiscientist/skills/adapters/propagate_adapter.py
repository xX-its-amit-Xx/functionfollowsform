"""Harness adapter: exposes `propagate` to the sandbox agent as a tool.

The sandbox agent reaches our skills over MCP (Model Context Protocol - the wire format
`harness/run_agent.py` uses to hand an agent a set of tools). That harness starts the
agent with `--mcp-config` pointing at the box's own server, so this adapter is written to
be registerable three ways and to need none of them to be importable:

  1. as a plain function, `TOOL["handler"](**arguments) -> dict`, for any registry;
  2. as an MCP tool, `register(server)` with a FastMCP-style server object;
  3. from the command line, reading one JSON object on standard input and writing one out,
     which is how a sandbox that shells out to a tool can call it:

       echo '{"gene":"ARNT","position":136,"ref_aa":"V","alt_aa":"I","cell_line":"A375"}' \
         | python -P aiscientist/skills/adapters/propagate_adapter.py

  Self-test:
       python -P aiscientist/skills/adapters/propagate_adapter.py --selftest

WHAT THE AGENT IS TOLD, AND WHY IT IS WORDED THIS WAY
-----------------------------------------------------
The description below is what the agent reads before deciding to call the tool, so it has
to prevent the three misreadings that would turn this tool into a liability:

  - that an ABSTENTION means the change is tolerated. It does not. 90.7% of rows abstain,
    and the assay is one-sided: a near-zero log fold change is ambiguous between
    "tolerated" and "never edited", at an editing-failure rate of roughly a third (D-045).
  - that `propagation_score` is a lethality prediction. It is not, and it was measured not
    to be, three ways.
  - that the per-line route switch is our own measurement. It is a citation (DepMap
    CRISPR-knockout gene effect); our own screen cannot rank the five lines.

SELF-TEST, run 2026-12-02, verbatim
-----------------------------------
  $ python -P aiscientist/skills/adapters/propagate_adapter.py --selftest
  [adapter] reached, two partners              abstain=False conf=low       cannot_say=16 could_not_evaluate=3 veto=False -> PASS
  [adapter] abstained                          abstain=True  conf=none      cannot_say=16 could_not_evaluate=4 veto=False -> PASS
  [adapter] HNRNPU, says nothing               abstain=True  conf=none      cannot_say=17 could_not_evaluate=5 veto=False -> PASS
  [adapter] intrinsic route, zero dependency   abstain=False conf=low       cannot_say=15 could_not_evaluate=3 veto=True -> PASS
  [adapter] unknown cell line is an error      -> PASS
  [adapter] proto5 row is flagged and warned   -> PASS
  ADAPTER CHECKS PASSED

BAX M20T in HAP1 is the case worth reading: the veto FIRES there, because the only partner
any deposited structure places at BAX residue 20 is BCL2L11 (O43521), and HAP1's DepMap
gene effect for BCL2L11 is +0.0328 - knocking it out does not slow HAP1, so the clipped
dependency is 0. The veto's claim is only "no partner this residue is known to contact is
one this cell line needs". It is NOT "BAX M20T is tolerated in HAP1".
"""
from __future__ import annotations

import argparse
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_SKILLS = os.path.dirname(_HERE)
if _SKILLS not in sys.path:
    sys.path.insert(0, _SKILLS)

import propagate as _P                                                      # noqa: E402

TOOL_NAME = "propagate_residue_to_route"

DESCRIPTION = """\
Given ONE amino-acid change in ONE of five named cell lines, name the experimentally
OBSERVED protein contacts at that residue, the partner proteins those contacts serve,
whether this cell line depends on those partners, and the provisional route connecting the
two. ABSTAINS EXPLICITLY, with a typed reason, wherever the chain cannot be stated - which
is 90.7% of the rows it can be asked about, and 100% of HNRNPU rows.

WHAT IT IS COMPUTED FROM. Observed contacts come from deposited PDBe structures, read one
hop secondhand through features/interface_residues.csv; no PDB entry was opened. Partner
dependency is DepMap's CRISPR-knockout Chronos gene effect for 158 of 164 partners (via the
Open Targets Platform; no DepMap release version is available because the DepMap portal
served a bot check), and our own base-editing screen's nonsense-minus-silent contrast for
the 6 partners that are also panel genes - three of which rest on 1, 2 and 3 stop-gain
guides and are returned with low_n_do_not_quote set.

THIS IS NOT A PREDICTOR, and that is a measurement, not modesty. Its within-gene score
shows no association with lethality at adequate power by three measures: partial Spearman
+0.0403 controlling protein length, which is the WRONG SIGN and below the 0.0777 limit
detectable at 80% power; percentile 0.868 of its own shuffled-partner null; and a
fixed-budget Matthews correlation coefficient of +0.038 against a random-ranking null whose
mean is +0.0731 - random ranking beats it. Do not use propagation_score to rank changes.

AN ABSTENTION IS NOT EVIDENCE OF TOLERANCE. It means no deposited structure places an
admissible human partner at that residue, which is a property of what has been
crystallised. Six panel genes have no partner structure data at all: HNRNPU, PAX8, PEX10,
PEX6, SLC25A28, SOX10.

IT CANNOT DISTINGUISH DEATH FROM ARREST, senescence, differentiation or slower division: a
pooled screen counts barcodes. It does not show a contact was LOST, only that the residue
participates in one. No route is curated - Q3's route bank does not exist, so every
route_id is provisional and derived from the partner's own identity. The per-line route
switch is CITED (DepMap), never measured by us, and it comes from the same DepMap source as
the partner dependency, so the two agreeing is one estimate stated twice, not corroboration.

USE IT FOR: writing the mechanism step of a reasoned chain, with each link carrying its own
source and read method; and for the narrow veto "no partner this residue is known to
contact is one this cell line needs", which is NOT "this change is tolerated".
"""

INPUT_SCHEMA = {
    "type": "object",
    "properties": {
        "gene": {"type": "string", "description": "HGNC symbol, e.g. ARNT. One of the 47 panel genes."},
        "position": {"type": "integer", "description": "residue number in the screen's own protein "
                                                       "numbering (verified for 3,545 of 3,545 "
                                                       "triples; four genes are not UniProt "
                                                       "canonical)"},
        "ref_aa": {"type": "string", "description": "reference amino acid, one letter"},
        "alt_aa": {"type": "string", "description": "substituted amino acid, one letter"},
        "cell_line": {"type": "string", "enum": list(_P.LINES),
                      "description": "exactly one of HAP1, MELJUSO, OVCAR8, HA1E, A375. The tool "
                                     "never defaults to a line; an unknown name is an error."},
        "verbose": {"type": "boolean", "default": False,
                    "description": "include the full evidence list and every partner's record. "
                                   "False returns the same verdict with the per-partner detail "
                                   "trimmed; cannot_say is returned in full either way."},
    },
    "required": ["gene", "position", "ref_aa", "alt_aa", "cell_line"],
}


def handler(gene: str, position: int, ref_aa: str, alt_aa: str, cell_line: str,
            verbose: bool = False, root: str | None = None) -> dict:
    """Call the skill and shape its answer for an agent. Never raises on a data question;
    raises only on a malformed request (an unknown cell line) or a missing curated input."""
    try:
        res = _P.propagate(gene, position, ref_aa, alt_aa, cell_line, root=root)
    except ValueError as exc:
        return {"ok": False, "error": "bad_request", "message": str(exc),
                "cannot_say": ["This tool knows exactly five cell lines and never defaults to "
                               "one, because a defaulted line would silently answer a different "
                               "question from the one asked."]}
    except _P.DataError as exc:
        return {"ok": False, "error": "data_unavailable", "message": str(exc),
                "cannot_say": ["A curated input is missing or has changed shape, so no answer is "
                               "returned at all. A default answer here would be "
                               "indistinguishable from a real one."]}

    out = {
        "ok": True,
        "tool": TOOL_NAME,
        "ships_as": res["ships_as"],
        "query": {"gene": res["gene"], "change": res["change"], "cell_line": res["cell_line"]},

        # -- the answer ------------------------------------------------------------------
        "abstain": res["abstain"],
        "abstain_reason": res["abstain_reason"],
        "answer": res["annotation"],
        "veto": res["veto"],

        # -- the chain, when there is one ------------------------------------------------
        "n_named_partners_at_residue": res["n_named_partners_at_residue"],
        "n_admitted_partners": res["n_admitted_partners"],
        "partners": res["partners"] if verbose else [
            {"gene_symbol": p["gene_symbol"], "accession": p["accession"],
             "essentiality_in_line": p["essentiality_in_line"],
             "essentiality_source": p["essentiality_source"],
             "low_n_do_not_quote": p["low_n_do_not_quote"],
             "route_id": p["route_id"]} for p in res["partners"]],
        "route_id": res["route_id"],
        "route_ids_all_admitted": res["route_ids_all_admitted"],
        "route_bank_status": res["route_bank_status"],

        # -- numbers, with their warnings attached ---------------------------------------
        "propagation_score": res["propagation_score"],
        "propagation_score_is_scoreable": False,
        "propagation_score_warning":
            "Do NOT rank changes by this. It correlates with protein length at Spearman +0.1332 "
            "and with LFC at -0.1315, almost the same size, so its whole apparent signal is the "
            "gene. Only score_minus_gene_mean may ever be scored, and it failed its tests.",
        "score_minus_gene_mean": res["score_minus_gene_mean"],
        "score_withheld_constant_within_gene_line": res["score_withheld_constant_within_gene_line"],

        # -- the cell line, as a citation --------------------------------------------------
        "cell_line_switch": {
            "verdict": res["cell_line_switch_measured"],
            "rests_on": res["q2_cell_line_switch"]["rests_on"],
            "p53_route_permitted": res["q2_cell_line_switch"]["p53_route_permitted"],
            "bax_bak_route_permitted": res["q2_cell_line_switch"]["bax_bak_route_permitted"],
            "routes_vetoed": res["q2_cell_line_switch"]["routes_vetoed"],
        },

        # -- what the instrument could and could not attribute ------------------------------
        "instrument_attributability": res["scorability"],
        "is_proto5_test_target": res["is_proto5_test_target"],

        # -- always non-empty ----------------------------------------------------------------
        "confidence": _confidence(res),
        "could_not_evaluate": _could_not_evaluate(res),
        "cannot_say": res["cannot_say"],
    }
    if verbose:
        out["evidence"] = res["evidence"]
        out["rejected_partners"] = res["rejected_partners"]
        out["residue_annotation_flags"] = res["residue_annotation_flags"]
        out["protein_length"] = res["protein_length"]
        out["lfc_mean_both_editors_pooled"] = res["lfc_mean_both_editors_pooled"]
    return out


def _confidence(res: dict) -> dict:
    """Confidence is reported as a named level with the reason for it, never as a bare
    number, because a bare number on a chain this thin would be read as a probability."""
    if res["abstain"]:
        return {"level": "none",
                "why": "the chain cannot be stated at all for this residue; the tool abstained",
                "is_a_probability": False}
    top = res["partners"][0]
    if top["low_n_do_not_quote"]:
        lvl, why = "very_low", (f"the partner dependency rests on {top['n_stopgain_guides']} "
                                f"stop-gain guides, below the 5-guide floor D-308 set")
    elif res["n_admitted_partners"] == 1:
        lvl, why = "low", ("one admitted partner, one deposited-contact annotation read one hop "
                           "secondhand, and a provisional route")
    else:
        lvl, why = "low", (f"{res['n_admitted_partners']} admitted partners, but every link is "
                           "an observed CO-PARTICIPATION, not a measured loss of contact, and the "
                           "route is provisional")
    return {"level": lvl, "why": why, "is_a_probability": False,
            "note": "the highest level this tool can return is 'low': it ships as an annotator "
                    "because its score failed three prespecified tests"}


def _could_not_evaluate(res: dict) -> list:
    out = []
    if res["abstain"]:
        out.append(f"the whole chain: {res['abstain_reason']}")
    if res["route_id"] in (None, "R-UNASSIGNED"):
        out.append("the route to death: no curated route bank exists, and this partner's identity "
                   "does not place it in the apoptosis machinery, so the route is R-UNASSIGNED")
    if res["score_withheld_constant_within_gene_line"]:
        out.append("score_minus_gene_mean: it is constant inside this (gene, cell line) group, so "
                   "a number here would be gene essentiality wearing a residue's clothes "
                   "(D-013, D-023)")
    if res["scorability"] is None:
        out.append("whether the instrument could attribute this change: no row for it in Q1's "
                   "scorability table, which means the guide library has no guide making exactly "
                   "this change")
    elif res["scorability"]["verdict"] != "measured":
        out.append("whether this change's LFC belongs to this change: Q1 calls it "
                   f"'{res['scorability']['verdict']}' - no guide isolates it")
    out.append("whether the cell actually died, and by which route: a pooled screen counts "
               "barcodes, so death, arrest, senescence, differentiation and slower division are "
               "one number (D-018)")
    out.append("whether the edit happened at all: no editing-efficiency or allele-frequency "
               "readout exists in this screen, and the assay is one-sided (D-045)")
    return out


TOOL = {"name": TOOL_NAME, "description": DESCRIPTION, "input_schema": INPUT_SCHEMA,
        "handler": handler}


def register(server):
    """Register with a FastMCP-style server, as `harness/run_agent.py` wires tools in."""
    @server.tool(name=TOOL_NAME, description=DESCRIPTION)
    def _propagate_residue_to_route(gene: str, position: int, ref_aa: str, alt_aa: str,
                                    cell_line: str, verbose: bool = False) -> dict:
        return handler(gene, position, ref_aa, alt_aa, cell_line, verbose=verbose)
    return _propagate_residue_to_route


def _selftest() -> int:
    bad = 0
    cases = [
        ("reached, two partners", dict(gene="ARNT", position=136, ref_aa="V", alt_aa="I",
                                       cell_line="A375"), False),
        ("abstained", dict(gene="ARNT", position=110, ref_aa="T", alt_aa="I",
                           cell_line="A375"), True),
        ("HNRNPU, says nothing", dict(gene="HNRNPU", position=741, ref_aa="R", alt_aa="C",
                                      cell_line="HAP1"), True),
        ("intrinsic route, zero dependency", dict(gene="BAX", position=20, ref_aa="M",
                                                  alt_aa="T", cell_line="HAP1"), False),
    ]
    for label, kw, want_abstain in cases:
        r = handler(**kw)
        ok = (r["ok"] and r["abstain"] == want_abstain and bool(r["cannot_say"])
              and bool(r["could_not_evaluate"]) and r["confidence"]["level"] in
              ("none", "very_low", "low") and r["propagation_score_is_scoreable"] is False)
        print(f"[adapter] {label:34s} abstain={r['abstain']!s:5s} "
              f"conf={r['confidence']['level']:9s} cannot_say={len(r['cannot_say'])} "
              f"could_not_evaluate={len(r['could_not_evaluate'])} veto={r['veto']['fires']} "
              f"-> {'PASS' if ok else 'FAIL'}")
        bad += 0 if ok else 1
    r = handler(gene="ARNT", position=136, ref_aa="V", alt_aa="I", cell_line="HeLa")
    ok = (r["ok"] is False and r["error"] == "bad_request")
    print(f"[adapter] {'unknown cell line is an error':34s} -> {'PASS' if ok else 'FAIL'}")
    bad += 0 if ok else 1
    r = handler(gene="BRCA1", position=1699, ref_aa="R", alt_aa="W", cell_line="HAP1")
    ok = r["is_proto5_test_target"] is True and any("ffff-proto5" in c for c in r["cannot_say"])
    print(f"[adapter] {'proto5 row is flagged and warned':34s} -> {'PASS' if ok else 'FAIL'}")
    bad += 0 if ok else 1
    print("ADAPTER CHECKS PASSED" if bad == 0 else f"{bad} ADAPTER CHECK(S) FAILED")
    return 1 if bad else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="harness adapter for the propagate skill")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--describe", action="store_true", help="print the tool's registration record")
    a = ap.parse_args(argv)
    if a.selftest:
        return _selftest()
    if a.describe:
        print(json.dumps({"name": TOOL_NAME, "description": DESCRIPTION,
                          "input_schema": INPUT_SCHEMA}, indent=1))
        return 0
    raw = sys.stdin.read().strip()
    if not raw:
        ap.error("no JSON object on standard input; use --selftest or --describe")
    print(json.dumps(handler(**json.loads(raw)), indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
