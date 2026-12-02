"""Harness adapter for the `route_bank` skill: exposes it to the sandbox's agent as one tool.

The sandbox agent reaches our skills the same way it reaches the box's own tools - a tool
declaration with a name, a description and an input schema, plus a function that takes the
arguments and hands back JSON text. The declaration lives beside this file in
`route_bank_adapter.json` so it can be read by anything, in any language, without importing Python;
this module loads that file rather than restating it, because two copies of a tool description drift
and the agent reads the description word for word.

HOW A HARNESS WIRES IT IN

    from aiscientist.skills import route_bank_adapter as rb
    tools   = [rb.TOOL]                       # what the model is shown
    payload = rb.call({"gene": "BCL2L1", "position": 1, "ref_aa": "A",
                       "alt_aa": "V", "cell_line": "HAP1"})     # JSON text, ready to return

    # or from a shell, which is how it was tested:
    python -P aiscientist/skills/route_bank_adapter.py --json '{"gene":"BAX","position":20,
        "ref_aa":"M","alt_aa":"I","cell_line":"A375"}'
    python -P aiscientist/skills/route_bank_adapter.py --declaration

WHAT THE ADAPTER ADDS to the skill's own answer, and nothing else:
  `could_not_evaluate`   - a list, never empty, of what this call did not establish. It names the
                           parts of the question the box cannot reach, per call, so the agent cannot
                           read silence as a negative.
  `why_no_ranking_is_returned` - one sentence. There is deliberately no score, no probability and no
                           confidence number anywhere in the payload. A route ranking has nothing in
                           our data to rest on, so a number would be read as evidence and would be
                           invention.
  `error`                - set instead of an answer when the call was refused, with the reason in
                           plain words. A refusal is a result; a fabricated answer is not.

TEST THAT WAS ACTUALLY RUN (2026-12-02, this machine):

    > python -P aiscientist/skills/route_bank_adapter.py --json "{\"gene\":\"BAX\",
          \"position\":20,\"ref_aa\":\"M\",\"alt_aa\":\"I\",\"cell_line\":\"A375\"}" --brief
    tool               : route_bank
    candidate routes   : 12  (tier 1: R01)
    vetoed in A375     : 3   (R13, R14, R15)
    look-alikes        : 3   (L01, L02, L03)
    purchasable observables: 0 of 18
    could_not_evaluate : 6 item(s)

    and `python -P tests/test_route_bank.py` covers it as test_adapter_shape (PASS).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:                       # so the module works whether imported or run
    sys.path.insert(0, _HERE)

import route_bank as _skill                     # noqa: E402  (path set above on purpose)

DECLARATION_PATH = os.path.join(_HERE, "route_bank_adapter.json")

with open(DECLARATION_PATH, encoding="utf-8") as _fh:
    DECLARATION = json.load(_fh)

#: what a harness shows the model: name, description, input schema. Nothing else.
TOOL = {k: DECLARATION[k] for k in ("name", "description", "input_schema")}

WHY_NO_RANKING = (
    "No score, probability or confidence number is returned. The lethality oracle in this box is a "
    "log fold change table, which carries no information about which death route was taken, so "
    "nothing in our data ranks one route above another for a given residue. A number here would be "
    "read as evidence and would be invention. The routes come back in deterministic tiers instead, "
    "each tier carrying the reason it was assigned."
)


def _could_not_evaluate(result: dict) -> list:
    """What this particular call did not establish. Never empty."""
    q = result["query"]
    items = [
        "which route this change actually took: "
        f"{result['n_routes_with_purchasable_observable']} of "
        f"{result['bank_version']['n_route_files']} routes have a distinguishing observable "
        "purchasable from this box's menu, so no purchase decides between them",
        "whether the cell died at all, as against stopping, ageing into senescence, "
        "differentiating or simply dividing more slowly: the three look-alikes are returned "
        "unfiltered for that reason",
        "whether this residue's damage reaches any route's first molecule. The arrow from 'this "
        "residue changed' to 'this step fails' needs a primary source per change and no database "
        "supplies it; nothing in this answer asserts it",
    ]
    unsourced = [r["route_id"] for r in result["candidate_routes"] if r["n_steps_unsourced"]]
    if unsourced:
        items.append(
            "the complete chain for " + ", ".join(unsourced) + ": each has at least one arrow with "
            "no primary record opened, so that chain is not fully sourced")
    def_only = [r["route_id"] for r in result["candidate_routes"] if r["definition_only"]]
    if def_only:
        items.append(
            "anything arrow-level about " + ", ".join(def_only) + ": registered against the "
            "nomenclature for completeness, with no arrow-level primary record opened. Registered, "
            "not curated")
    unknown = [r["route_id"] for r in result["candidate_routes"]
               if r["cell_line_verdict"].startswith("unknown")]
    if unknown:
        items.append(
            f"whether {q['cell_line']} can run " + ", ".join(unknown) + ": no record said. "
            "'unknown' is not a weaker form of 'vetoed' - a record with no field for a fact is "
            "silent on it, not evidence against it")
    if q["gene"] in _skill.NON_CANONICAL_SEQUENCE:
        items.append(
            f"whether position {q['position']} is numbered correctly: {q['gene']} is not UniProt "
            f"canonical ({_skill.NON_CANONICAL_SEQUENCE[q['gene']]}) and this tool holds no sequences")
    return items


def call(arguments: dict, as_text: bool = True):
    """Run the skill for one tool call. Returns JSON text by default, or the dict with as_text=False.

    A refusal (an unknown proximate-defect class, a missing route bank) comes back as a payload with
    `error` set and no answer, because a refusal the agent can read is useful and a fabricated
    answer is not.
    """
    try:
        gene = arguments["gene"]
        position = int(arguments["position"])
        ref_aa = arguments["ref_aa"]
        alt_aa = arguments["alt_aa"]
        cell_line = arguments["cell_line"]
    except (KeyError, TypeError, ValueError) as exc:
        payload = {
            "tool": TOOL["name"],
            "error": f"bad arguments: {exc}. Required: gene, position, ref_aa, alt_aa, cell_line.",
            "why_no_ranking_is_returned": WHY_NO_RANKING,
            "could_not_evaluate": ["everything: the call was not well formed"],
        }
        return json.dumps(payload, indent=1) if as_text else payload

    try:
        result = _skill.route_bank(
            gene, position, ref_aa, alt_aa, cell_line,
            proximate_defect=arguments.get("proximate_defect"))
    except (_skill.BankError, ValueError) as exc:
        payload = {
            "tool": TOOL["name"],
            "error": str(exc),
            "why_no_ranking_is_returned": WHY_NO_RANKING,
            "could_not_evaluate": ["everything: the call was refused, see error"],
        }
        return json.dumps(payload, indent=1) if as_text else payload

    payload = dict(result)
    payload["tool"] = TOOL["name"]
    payload["grounded_in"] = DECLARATION["grounded_in"]
    payload["why_no_ranking_is_returned"] = WHY_NO_RANKING
    payload["could_not_evaluate"] = _could_not_evaluate(result)
    payload["cannot_say_about_this_tool"] = DECLARATION["cannot_say"]
    return json.dumps(payload, indent=1) if as_text else payload


def _brief(payload: dict) -> str:
    tier1 = [r["route_id"] for r in payload["candidate_routes"] if r["tier"] == 1]
    return "\n".join([
        f"tool               : {payload['tool']}",
        f"candidate routes   : {len(payload['candidate_routes'])}  "
        f"(tier 1: {', '.join(tier1) or 'none'})",
        f"vetoed in {payload['query']['cell_line']:9s}: {len(payload['vetoed_routes'])}   "
        f"({', '.join(r['route_id'] for r in payload['vetoed_routes']) or 'none'})",
        f"look-alikes        : {len(payload['lookalikes'])}   "
        f"({', '.join(r['route_id'] for r in payload['lookalikes'])})",
        f"purchasable observables: {payload['n_routes_with_purchasable_observable']} of "
        f"{payload['bank_version']['n_route_files']}",
        f"could_not_evaluate : {len(payload['could_not_evaluate'])} item(s)",
    ])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("HOW A HARNESS")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", help="the tool call's arguments as a JSON object; '-' reads stdin")
    ap.add_argument("--declaration", action="store_true",
                    help="print the tool declaration a harness registers and exit")
    ap.add_argument("--brief", action="store_true", help="print a short human summary, not the payload")
    a = ap.parse_args(argv)
    if a.declaration:
        print(json.dumps(TOOL, indent=1))
        return 0
    if not a.json:
        ap.error("pass --json '<arguments>' or --declaration")
    raw = sys.stdin.read() if a.json == "-" else a.json
    # A Windows shell that pipes text in writes a byte-order mark first; json.loads rejects it.
    raw = raw.lstrip("﻿").strip()
    try:
        arguments = json.loads(raw)
    except json.JSONDecodeError as exc:
        print(f"--json was not valid JSON: {exc}", file=sys.stderr)
        return 2
    payload = call(arguments, as_text=False)
    if a.brief and "error" not in payload:
        print(_brief(payload))
    else:
        print(json.dumps(payload, indent=1))
    return 1 if "error" in payload else 0


if __name__ == "__main__":
    sys.exit(main())
