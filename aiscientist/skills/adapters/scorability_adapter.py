"""Harness adapter: exposes the instrument model to the sandbox's agent as one tool.

`harness/run_agent.py` wires the agent to the box's own tools over a Model Context Protocol server
and nothing else, so this adapter deliberately does not assume a server. It exposes three things, and
whichever way the harness grows it needs only one of them:

    TOOL_SCHEMA          the JSON-schema tool definition, name/description/input_schema, the shape
                         both the Anthropic tool-use API and a Model Context Protocol server take
    call(**kwargs)       the callable, returning a JSON-serialisable dict
    main()               a command-line bridge: reads one JSON object on standard input, writes one
                         JSON object on standard output, so any process can call it

    echo '{"gene":"TP53","position":175,"ref_aa":"R","alt_aa":"H"}' \
        | python -P aiscientist/skills/adapters/scorability_adapter.py

The agent-facing description is the part that matters most, and it says three things the agent will
otherwise get wrong: what the verdict is computed from, that it says NOTHING about whether the edit
occurred, and that the fatal rate is HIGHER among unattributable rows (19.29% against 11.54%) so
"unattributable" must never be read as "probably tolerated".
"""
from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from scorability import (  # noqa: E402
    FORBIDDEN_FEATURES, PROTO5_TARGETS, scorability, scorable_mask,
)

TOOL_NAME = "scorable_mask"

DESCRIPTION = """Ask the instrument whether the screen could attribute one amino-acid change at all,
before you spend a prediction on it.

Returns a verdict for (gene, position, reference amino acid, substituted amino acid, cell line):

  measured        at least one guide in the library is annotated to make THIS change and nothing
                  else - no second amino-acid change, no untranslated-region edit, no splice-site
                  edit. One measurement in the screen is attributable to this change alone.
  unattributable  every guide annotated for this change also makes something else, so no measurement
                  isolates it.
  unknown_row     the library has no guide annotated for this change at all. This is NOT "measured"
                  and NOT "unattributable"; it is a statement about the library's design.

WHAT IT IS COMPUTED FROM. The bystander structure of the library's PREDICTED-edit annotation (Hanna
2021, Zenodo deposit 4_HannaClinVarGenes2021): the list of edits each guide is designed to make, and
whether any one guide's list contains this change and nothing else. Guide count is deliberately NOT
an input.

IT SAYS NOTHING ABOUT WHETHER THE EDIT OCCURRED. No editing-efficiency or allele-frequency readout
exists in this screen, so occurrence is unknowable here. A "measured" row reading near zero is
exactly as ambiguous as it was before - tolerated, or never edited, at an editing-failure rate of
roughly a third. The verdict is about ATTRIBUTABILITY only.

DO NOT READ "unattributable" AS "PROBABLY TOLERATED". It is the opposite. Among unattributable
missense rows the fatal rate is 19.29%, against 11.54% among measured rows - a ratio of 1.672, on all
missense rows of the 44 non-test genes including the undetermined majority. A guide that changes two
amino acids has two chances to break the protein. So if you abstain on these rows, you are abstaining
on a fatal-ENRICHED subset, and your remaining fatal budget must be recomputed on what is left.

It also says nothing about severity, nothing about mechanism, and nothing about which of several
guides actually acted. It is silent on the 3,331 guide rows the screen measured that change no amino
acid (intron, splice site, untranslated region), and that silence is a gap in this table, not in the
data."""

TOOL_SCHEMA = {
    "name": TOOL_NAME,
    "description": DESCRIPTION,
    "input_schema": {
        "type": "object",
        "properties": {
            "gene": {"type": "string", "description": "HGNC symbol, e.g. TP53"},
            "position": {"type": "integer",
                         "description": "residue number in the screen-verified protein sequence; "
                                        "four genes are not the UniProt canonical isoform (BRCA1 is "
                                        "P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 the "
                                        "ENSP00000301396 product)"},
            "ref_aa": {"type": "string", "description": "reference amino acid, one letter"},
            "alt_aa": {"type": "string",
                       "description": "substituted amino acid, one letter, or * for a stop gain"},
            "cell_line": {"type": "string",
                          "enum": ["A375", "HA1E", "HAP1", "MELJUSO", "OVCAR8"],
                          "description": "omit for the consensus over every line in the table, "
                                         "which returns unattributable if ANY line is"},
        },
        "required": ["gene", "position", "ref_aa", "alt_aa"],
    },
}


def call(gene: str, position: int, ref_aa: str, alt_aa: str, cell_line: str | None = None) -> dict:
    """Run the skill and add the two fields an agent needs that the skill itself does not carry."""
    try:
        out = scorability(gene, position, ref_aa, alt_aa, cell_line)
    except FileNotFoundError as e:
        # A missing input is never answered with a default. A silently-defaulted verdict is
        # indistinguishable from a real one, which is the error class this skill exists to prevent.
        return {"error": str(e), "verdict": None, "confidence": "none",
                "could_not_evaluate": ["the curated table is not on disk"]}
    except (ValueError, TypeError) as e:
        return {"error": f"bad arguments: {e}", "verdict": None, "confidence": "none",
                "could_not_evaluate": ["the arguments did not parse"]}

    out["answer_this_row"] = out["verdict"] == "measured"
    out["could_not_evaluate"] = [
        "whether the edit occurred - no editing-efficiency readout exists in this screen",
        "how severe the change is, or by what mechanism",
        "which individual guide acted: the verdict is a property of the library's design, not of a "
        "delivery",
        "anything about guide rows that change no amino acid (intron, splice site, untranslated "
        "region)",
    ]
    if out["verdict"] == "unattributable":
        out["could_not_evaluate"].insert(
            0, "this row at all - and abstaining here removes a FATAL-ENRICHED row (19.29% against "
               "11.54%), so recompute your fatal budget on what is left")
    if out["gene"] in PROTO5_TARGETS:
        out["evidence_note"] = ((out["evidence_note"] + "; ") if out["evidence_note"] else "") + (
            f"{out['gene']} is one of the test box's three target genes; this row was used to tune "
            "nothing, and a verdict here is a lookup in a public table, not knowledge of the label")
    out["forbidden_as_features"] = sorted(FORBIDDEN_FEATURES)
    return out


TOOLS = {TOOL_NAME: (TOOL_SCHEMA, call)}


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] in ("--schema", "-s"):
        print(json.dumps(TOOL_SCHEMA, indent=1))
        return 0
    raw = sys.stdin.read().strip()
    if not raw:
        print(json.dumps({"error": "no JSON object on standard input"}))
        return 1
    try:
        req = json.loads(raw)
    except json.JSONDecodeError as e:
        print(json.dumps({"error": f"input is not JSON: {e}"}))
        return 1
    print(json.dumps(call(**req), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
