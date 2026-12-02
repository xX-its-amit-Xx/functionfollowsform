#!/usr/bin/env python
"""Harness adapter: exposes evo_coupling to the sandbox's agent as one tool.

`harness/run_agent.py` wires the agent to the box's own tools over a Model Context Protocol server
and nothing else, so this adapter does not assume a server. It exposes three things, and whichever
way the harness grows it needs only one of them, matching the convention the sibling adapters in
this folder already use:

    TOOL_SCHEMA          the JSON-schema tool definition - name, description, input_schema - the
                         shape both the Anthropic tool-use API and a Model Context Protocol server
                         take
    call(**kwargs)       the callable, returning a JSON-serialisable dict
    main()               a command-line bridge: one JSON object on standard input, one JSON object
                         on standard output, so any process can call it

    echo '{"gene":"BRCA2","position":2723,"alt_aa":"K"}' \
        | python -P aiscientist/skills/adapters/evo_coupling_adapter.py

    python -P aiscientist/skills/adapters/evo_coupling_adapter.py --schema
    python -P aiscientist/skills/adapters/evo_coupling_adapter.py --self-test

THE AGENT-FACING DESCRIPTION IS THE LOAD-BEARING PART of this file, and it says the four things an
agent will otherwise get wrong: that the measured answer on validation is a NULL result and the
number must not move a lethality call on its own; that the number is a property of a POSITION and
not of a substitution; that a silent `null` degree means the alignment was too shallow and is not a
vote for "tolerated"; and that the transitive cause is UNBOUNDED because the direct-coupling arm
never ran.
"""
from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from evo_coupling import (  # noqa: E402
    CANNOT_SEPARATE, NON_CANONICAL, TEST_BOX_GENES, VERDICTS, call as _call, _scores,
)

TOOL_NAME = "evo_coupling"

DESCRIPTION = """Ask the protein's own evolutionary record which OTHER residues one position changes
together with across species, and how much of that is more than a matched null would produce.

Returns, for (gene, position):
  coupling_degree      the fraction of the gene's candidate partner columns whose corrected mutual
                       information clears the 95th percentile of every null that ran, or null
  top_partners         the strongest surviving partners, each with its score and its null threshold
  null_p95             the null threshold the strongest pair was judged against
  survives_null        whether any partner cleared every null
  cannot_separate      a sentence, always present, naming the three causes the number cannot be
                       separated into. Read it before using the number.
  verdict              coupling_above_null | no_coupling_evidence | below_depth_floor |
                       position_not_measured_in_alignment | gene_not_in_panel | table_missing

READ THIS FIRST: ON VALIDATION THIS SKILL IS A MEASURED NULL. Coupling degree did not separate
fatal from non-fatal positions above the bar that was written down before the statistic was
computed. The exact figures and the power calculation are in the returned `score` block. A non-zero
degree is therefore a statement about the alignment, not evidence that the position is load-bearing,
and it must not move a lethality call on its own. The reason the tool exists anyway is that a
negative result with its denominator tells you not to spend your experiment budget here, which is
worth more than a dropped tool.

IT IS A PROPERTY OF A POSITION, NOT OF A SUBSTITUTION. Pass alt_aa if you like; it is recorded and
ignored. The statistic cannot say which amino acid to put at a position, and the cytosine base
editors in this assay reach only 26 of 380 ordered substitutions and never introduce proline, so a
pair statistic is silent about the 354 the assay cannot make.

A NULL DEGREE IS NOT A VOTE FOR "TOLERATED". It means the alignment at that position is below the
depth floor the specification names - the reweighted effective number of sequences in the column -
and that floor retains only 8,184 of 31,272 panel positions (26.2%), leaving 37 of 47 genes with
zero retained columns. The skill deliberately returns no number there rather than a weak one. It
also tells you, in `why_nothing`, that a second depth measure disagrees with the first and which
positions that second gate would have scored, so the gate choice is visible instead of silent.

THE TRANSITIVE CAUSE IS UNBOUNDED. Two columns can move together because both are coupled to a
third and never touch each other. Only a fitted direct-coupling model bounds that, and that arm did
not run: 0 of 131 Pfam domain windows cleared its gates, the binding one being a median realised
effective sequence count of 48.0 against a floor of 250. No permutation null can bound it, because
it is a real dependence in a real alignment.

WHAT IT IS GROUNDED IN. Mutual information with average product correction over Ensembl Compara
one-to-one orthologue alignments for 47 of 47 panel genes, already projected onto this screen's own
residue numbering and authenticated character-for-character against the screen's reference
sequences, so no off-by-one is possible. Sequence reweighting at 80% identity. Judged against a
within-clade column permutation null and an entropy-matched pair null. No structure, no protein
language model, no screen label and no sandbox entered the statistic.

NOTHING ELSE IT CAN SAY. It cannot say whether a coupled pair is in contact (no structure was used).
It cannot say which cause produced any coupling. It says nothing about whether an edit occurred: the
assay is one-sided, a near-zero readout is ambiguous between tolerated and never edited at an
editing-failure rate of roughly a third, so the negative class every score here was measured against
is contaminated and every area-under-curve figure is biased towards 0.5 by an unknown amount."""

TOOL_SCHEMA = {
    "name": TOOL_NAME,
    "description": DESCRIPTION,
    "input_schema": {
        "type": "object",
        "properties": {
            "gene": {"type": "string", "description": "HGNC symbol, e.g. BRCA2"},
            "position": {
                "type": "integer",
                "description": ("residue number in the screen-verified protein sequence. Four panel "
                                "genes are NOT the UniProt canonical isoform: BRCA1 is P38398-7, "
                                "HNRNPU Q00839-2, NF1 P21359-2, PELP1 the ENSP00000301396 product. "
                                "For those, a UniProt lookup at this number is a different residue."),
            },
            "alt_aa": {
                "type": "string",
                "description": ("substituted amino acid, one letter. Accepted for convenience and "
                                "DELIBERATELY IGNORED: coupling degree is a property of a position, "
                                "not of a substitution."),
            },
            "top_n": {"type": "integer",
                      "description": "how many surviving partners to return, default 5"},
        },
        "required": ["gene", "position"],
    },
}
TOOL = TOOL_SCHEMA


def _score_block():
    sc = _scores() or {}
    return {
        "headline": sc.get("headline_for_a_consuming_agent",
                           "not scored yet: aiscientist/skills/evo_coupling_score.json is absent"),
        "validation": sc.get("validation"),
        "test_single_look": sc.get("test_single_look"),
        "bars_fixed_before_the_statistic_was_computed": sc.get("pre_registered_bars"),
        "what_the_score_does_not_cover": sc.get("what_the_score_does_not_cover"),
    }


def call(gene: str, position: int, alt_aa: str | None = None, top_n: int = 5) -> dict:
    """Run the skill and add the three fields an agent needs that the skill does not carry."""
    try:
        out = _call(gene, position, alt_aa=alt_aa, top_n=top_n)
    except FileNotFoundError as e:
        # A missing input is never answered with a default. A silently-defaulted number is
        # indistinguishable from a real one, which is the whole error class this track exists to
        # avoid.
        return {"error": str(e), "coupling_degree": None, "top_partners": [], "null_p95": None,
                "survives_null": False, "cannot_separate": CANNOT_SEPARATE,
                "verdict": "table_missing", "confidence": "none",
                "could_not_evaluate": ["the curated coupling table is not on disk"]}
    except (ValueError, TypeError) as e:
        return {"error": f"bad arguments: {e}", "coupling_degree": None, "top_partners": [],
                "null_p95": None, "survives_null": False, "cannot_separate": CANNOT_SEPARATE,
                "verdict": None, "confidence": "none",
                "could_not_evaluate": ["the arguments did not parse"]}

    out["score"] = _score_block()
    out["use_this_number_how"] = (
        "As a reason NOT to spend an experiment, never as a reason to call a position fatal. "
        "Measured on validation, coupling degree did not clear the pre-registered detection floor, "
        "so it carries no licence to move a lethality call. If you are combining witnesses, note "
        "that this one is NOT independent of a conservation score built from the same alignments: "
        "the correction applied here mostly removes column entropy, and column entropy is what a "
        "conservation score measures, so agreement between them is one estimate reported twice "
        "(D-034).")
    out["is_test_box_target_gene"] = str(gene).strip().upper() in TEST_BOX_GENES
    return out


def _self_test():
    cases = [{"gene": "ZZZNOTAGENE", "position": 5},
             {"gene": "BAX", "position": 1, "alt_aa": "K"},
             {"gene": "BRCA2", "position": 2723, "alt_aa": "K"}]
    ok = True
    for c in cases:
        r = call(**c)
        for k in ("coupling_degree", "top_partners", "null_p95", "survives_null",
                  "cannot_separate", "verdict"):
            if k not in r:
                print(f"FAIL {c}: missing {k}")
                ok = False
        json.dumps(r)                                  # must be JSON-serialisable
        print(f"  {c['gene']}:{c['position']} -> {r.get('verdict')} "
              f"degree={r.get('coupling_degree')}")
    for k in ("name", "description", "input_schema"):
        if k not in TOOL_SCHEMA:
            print(f"FAIL: TOOL_SCHEMA missing {k}")
            ok = False
    print("ADAPTER SELF TEST PASS" if ok else "ADAPTER SELF TEST FAIL")
    return 0 if ok else 1


def main():
    if "--schema" in sys.argv:
        print(json.dumps(TOOL_SCHEMA, indent=1))
        return 0
    if "--self-test" in sys.argv:
        return _self_test()
    raw = sys.stdin.read().strip()
    if not raw:
        print(json.dumps({"error": "no JSON object on standard input",
                          "usage": 'echo \'{"gene":"BRCA2","position":2723}\' | '
                                   'python -P evo_coupling_adapter.py'}))
        return 2
    try:
        req = json.loads(raw)
    except json.JSONDecodeError as e:
        print(json.dumps({"error": f"standard input is not JSON: {e}"}))
        return 2
    if not isinstance(req, dict):
        print(json.dumps({"error": "standard input must be a JSON object"}))
        return 2
    allowed = {"gene", "position", "alt_aa", "top_n"}
    bad = sorted(set(req) - allowed)
    req = {k: v for k, v in req.items() if k in allowed}
    if "gene" not in req or "position" not in req:
        print(json.dumps({"error": "gene and position are required",
                          "ignored_keys": bad}))
        return 2
    out = call(**req)
    if bad:
        out["ignored_keys"] = bad
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
