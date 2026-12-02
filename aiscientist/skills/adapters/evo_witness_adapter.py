"""Harness adapter: exposes the two-witness audit to the sandbox's agent as one tool.

`harness/run_agent.py` wires the agent to the box's own tools over a Model Context
Protocol server and nothing else, so this adapter deliberately does not assume a
server. It exposes three things, and whichever way the harness grows it needs only
one of them:

    TOOL_SCHEMA     the JSON-schema tool definition (name, description,
                    input_schema), the shape both the Anthropic tool-use API and a
                    Model Context Protocol server take
    call(**kwargs)  the callable, returning a JSON-serialisable dict
    main()          a command-line bridge: reads one JSON object on standard input,
                    writes one JSON object on standard output, so any process can
                    call it

    echo '{"gene":"MED12","position":261,"ref_aa":"C","alt_aa":"Y"}' \
        | python -P aiscientist/skills/adapters/evo_witness_adapter.py

REAL OUTPUT of that exact command, 2026-12-02 (abridged to the decision-bearing
fields; the full object is about 60 lines):

    {"gene": "MED12", "position": 261, "ref_aa": "C", "alt_aa": "Y",
     "evolution_verdict": "tolerated_by_evolution",
     "physics_call": "physics_fatal", "physics_score": 1.8183,
     "physics_percentile": 96.4,
     "agreement": "physics_only",
     "cell": "cell1_buried_polar_introduction_but_evolution_tolerates",
     "measured_fatal_rate": {"n_rows": 238, "n_fatal": 81, "fatal_rate": 0.3403,
                             "panel_base_rate": 0.1689},
     "confidence": "low_the_two_witnesses_disagree", ...}

THE AGENT-FACING DESCRIPTION IS THE PART THAT MATTERS MOST, and it says four things
the agent will otherwise get wrong:
  1. that the evolutionary witness is WEAKER than the physics baseline where both
     answer, with the measured numbers, so the agent does not over-weight it;
  2. that `no_evolutionary_evidence` means THE ALIGNMENT IS SHALLOW HERE and not
     that the position is tolerant;
  3. that when the two witnesses disagree the measured fatal rate is attached, so
     the agent weighs the disagreement with a number instead of a hunch -- and that
     in the one cell the project's agenda singled out, the disagreement favours
     PHYSICS;
  4. that nothing here is a measurement of this cell line, and that every burial
     call is a COMPUTED label from a PREDICTED structure.
"""
from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from evo_witness import (  # noqa: E402
    CANNOT_SAY, GRID_POINT, MEASURED_SCORE, SPECIES_FLOOR, audit,
)

TOOL_NAME = "evolutionary_witness"

DESCRIPTION = """Ask vertebrate evolution and the physics baseline about the SAME amino-acid change,
and find out whether they agree, which of them has evidence behind its answer, and how often a change
in that exact situation was actually fatal in this screen.

Takes (gene, position, reference amino acid, substituted amino acid). `position` is numbered along
the sequence THIS SCREEN counts along, which is not always the UniProt canonical isoform: BRCA1 is
P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396. `ref_aa` is required and is used to
key the lookup, so a wrong reference residue returns "no row", not a wrong number.

RETURNS

  evolution_verdict  one of exactly three values:
      fatal_by_evolution        the alignment column is among the most constrained third of this
                                protein's readable columns AND this particular replacement is one
                                the family avoids there (at least four-fold rarer than background)
      tolerated_by_evolution    the column is readable and does not meet that bar
      no_evolutionary_evidence  THE ALIGNMENT IS TOO SHALLOW HERE, or absent. Returned with the
                                species count that caused it. THIS IS NOT "PROBABLY TOLERATED".
                                It is the absence of a witness. 11.4% of missense rows land here.

  physics_call       physics_fatal or physics_tolerated, from the project's own physics baseline
                     (charge, side-chain volume, hydrophobicity, burial), imported unchanged, at the
                     panel-wide budget-matched cut. physics_score and physics_percentile come with it.

  agreement          both_fatal, both_tolerated, physics_only, evolution_only, evolution_abstained

  measured_fatal_rate  the fatal rate MEASURED in that agreement cell on this 47-gene panel, WITH
                     ITS DENOMINATOR, so you can weigh a disagreement with a number.

  input_audit        when the change is a buried polar introduction, whether the burial call rests on
                     a confident predicted structure, and how deep the alignment is here.

HOW MUCH TO TRUST IT, MEASURED. Mean Matthews correlation coefficient over 119 gene-by-editor-by-cell-
line pairs, missense only, at the 5-fatal/20-total gate, from the project's own evaluator:

    the evolutionary witness, on the rows it does NOT abstain on   +0.0685
    THE PHYSICS BASELINE ON THOSE SAME ROWS                        +0.0942   <- higher
    the two combined as an unfitted equal-weight rank sum          +0.1003
    pooled ceiling                                                 +0.441

SO EVOLUTION IS THE WEAKER WITNESS. It loses by -0.0257 paired, and loses on 60 of 119 pairs against
36 wins. Do not treat fatal_by_evolution as stronger evidence than the physics call. The one place it
wins is EXPOSED residues (relative solvent accessibility >= 0.25 at pLDDT >= 70), where it scores
+0.1004 against physics's -0.0141 on 4,732 rows and 24 pairs - physics is near zero on the surface
because its terms are burial terms. That is 24 pairs and a lead, not a settled result.

WHEN THE TWO DISAGREE, THE MEASURED RATES SAY WHO TO FOLLOW, and the answer is not flattering to
evolution. Over 11,427 missense rows in the scored pairs, base fatal rate 16.89%:

    physics_fatal     + evolution says fatal        452 rows   37.39% fatal   2.21x base
    physics_fatal     + evolution says tolerated  1,478 rows   29.43% fatal   1.74x base
    physics_tolerated + evolution says fatal      1,617 rows   14.53% fatal   0.86x base
    physics_tolerated + evolution says tolerated  7,880 rows   13.85% fatal   0.82x base

Read the third row: where physics says tolerated, an evolution "fatal" call carries a fatal rate
BELOW the base rate. Evolution adds nothing there. Agreement does add something: both_fatal is 2.21x
against physics alone at 1.74x.

AND IN THE ONE CELL THIS PROJECT'S AGENDA SINGLED OUT, THE DISAGREEMENT FAVOURS PHYSICS. For a buried
polar introduction (a polar group forced into the greasy core, 2.29x enriched among fatal missense)
where evolution says tolerated: 238 rows, 34.03% fatal. Where evolution agrees it is fatal: 141 rows,
29.79% fatal. Both are far above the 16.89% base rate, and the DISAGREEMENT cell is the HIGHER of the
two. Neither proposed excuse survives the audit: the burial calls are confident (pLDDT median 91.6,
minimum 72.8) and the alignments are deeper and cleaner than the panel's (169 species and 4.1% gap
against 162 and 7.1%). So on buried polar introductions, follow physics.

WHAT IT IS COMPUTED FROM. One-to-one vertebrate orthologue protein alignments from Ensembl Compara,
fetched 2026-12-02, projected onto this screen's own residue numbering and authenticated character-
for-character against the screen's reference sequences for all 47 genes. Three statistics per column
- reweighted entropy, Jensen-Shannon divergence from the panel's own amino-acid composition, and the
substitution log-odds for the specific new residue - at one registered grid point. The depth gate is
the UNWEIGHTED count of distinct species carrying a residue in the column (floor 20), deliberately
NOT the effective sequence count, because the effective count correlates +0.885 with conservation
itself and so would delete the most conserved proteins from scoring.

WHAT IT CANNOT SAY. Nothing about THIS CELL LINE: evolution has no opinion on whether your cell has a
route around the broken protein. Nothing about whether the edit actually happened: a near-zero log
fold change is ambiguous between tolerated and never-edited at an editing-failure rate of roughly a
third, so every "tolerated" and every fatal rate above rests on a negative class known to be
contaminated. It samples only vertebrate time, is ONE alignment source measured three ways rather
than three witnesses, and carries no chemistry or geometry of its own. Every "buried" is a COMPUTED
label read off a PREDICTED AlphaFold structure filtered at pLDDT >= 70, never an observation. The
substitution log-odds is undefined for a stop-gain, because a stop signal is not an amino acid and
has no column frequency; the measured score above is missense-only on purpose.
"""

TOOL_SCHEMA = {
    "name": TOOL_NAME,
    "description": DESCRIPTION,
    "input_schema": {
        "type": "object",
        "properties": {
            "gene": {"type": "string",
                     "description": "HGNC gene symbol, for example MED12."},
            "position": {"type": "integer",
                         "description": "Residue position in the SCREEN's numbering, "
                                        "1-based."},
            "ref_aa": {"type": "string",
                       "description": "The reference (original) amino acid, one "
                                      "letter. Required: it keys the lookup, so a "
                                      "wrong value returns 'no row' rather than a "
                                      "wrong number."},
            "alt_aa": {"type": "string",
                       "description": "The substituted amino acid, one letter, or * "
                                      "for a stop-gain."},
        },
        "required": ["gene", "position", "ref_aa", "alt_aa"],
        "additionalProperties": False,
    },
}


def call(gene=None, position=None, ref_aa=None, alt_aa=None, **extra):
    """Return the audit as a JSON-serialisable dict.

    A bad argument returns an `error` object rather than raising, because an
    exception inside a tool call is read by the agent as the tool being broken, and
    it would then stop asking. A refusal it can read is more useful than a stack
    trace it cannot."""
    if extra:
        return {"error": f"unexpected arguments: {sorted(extra)}",
                "accepted": sorted(TOOL_SCHEMA["input_schema"]["properties"])}
    missing = [k for k, v in (("gene", gene), ("position", position),
                              ("ref_aa", ref_aa), ("alt_aa", alt_aa)) if v is None]
    if missing:
        return {"error": f"missing required arguments: {missing}"}
    try:
        position = int(position)
    except (TypeError, ValueError):
        return {"error": f"position {position!r} is not an integer"}
    for name, v in (("ref_aa", ref_aa), ("alt_aa", alt_aa)):
        s = str(v).strip().upper()
        if len(s) != 1 or (s not in "ACDEFGHIKLMNPQRSTVWY*"):
            return {"error": f"{name} {v!r} is not a single amino-acid letter or '*'"}
    try:
        return audit(gene, position, ref_aa, alt_aa)
    except SystemExit as e:
        # load_table raises SystemExit when the lookup table is absent. Turn it into
        # a readable refusal: the agent cannot run a build script, but the operator
        # reading the transcript can.
        return {"error": str(e),
                "fix": "build the lookup table with: python -P "
                       "aiscientist/skills/evo_witness_build_table.py"}


def tool_card():
    """A compact summary for a menu or a registry, where the full description is too
    long to show."""
    return {
        "name": TOOL_NAME,
        "one_line": "Vertebrate evolution and the physics baseline on the same "
                    "change, with their disagreement priced by a measured fatal "
                    "rate.",
        "three_valued": ["fatal_by_evolution", "tolerated_by_evolution",
                         "no_evolutionary_evidence"],
        "depth_gate": f"n_species_in_column >= {SPECIES_FLOOR}, not an effective "
                      f"sequence count",
        "grid_point": GRID_POINT,
        "measured_score": MEASURED_SCORE,
        "cannot_say": CANNOT_SAY,
    }


def main():
    """One JSON object in on standard input, one JSON object out on standard output.

    With no standard input (a terminal), print the tool card instead, so running the
    file by hand explains itself rather than hanging on a read that never ends."""
    if sys.stdin.isatty():
        print(json.dumps({"tool": TOOL_SCHEMA["name"],
                          "card": tool_card(),
                          "usage": "echo '{\"gene\":\"MED12\",\"position\":261,"
                                   "\"ref_aa\":\"C\",\"alt_aa\":\"Y\"}' | python -P "
                                   "aiscientist/skills/adapters/"
                                   "evo_witness_adapter.py"}, indent=1))
        return 0
    raw = sys.stdin.read().strip()
    if not raw:
        print(json.dumps({"error": "no JSON object on standard input"}))
        return 1
    try:
        req = json.loads(raw)
    except json.JSONDecodeError as e:
        print(json.dumps({"error": f"standard input is not JSON: {e}"}))
        return 1
    if not isinstance(req, dict):
        print(json.dumps({"error": "standard input must be a JSON OBJECT"}))
        return 1
    print(json.dumps(call(**req), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
