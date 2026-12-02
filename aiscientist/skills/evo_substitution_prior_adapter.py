#!/usr/bin/env python
r"""Harness adapter: serves evo_substitution_prior to a sandbox agent as one tool.

WHAT THE AGENT GETS. A change - gene, position, reference amino acid, substituted amino
acid - goes in; JSON comes out carrying the evolutionary prior score, the evidence depth
behind it, three different measures of whether our base editors can even make that change,
a hard flag saying whether the claim is falsifiable in this box, a confidence class drawn
from a fixed enumeration, and an explicit list of what the tool could NOT evaluate.

HOW IT PLUGS IN. harness/run_agent.py wires the agent to the sandbox over MCP
(`--mcp-config ... "mcpServers":{"lab":{...}}`), so an agent reaches a tool by name. This
file is deliberately transport-free: it exposes

    TOOL_SPEC            an MCP tool definition (name, description, inputSchema)
    handle(payload)      dict -> dict, the whole tool in one function
    handle_batch(list)   many at once, with the scored-total rule enforced across the set

so it can be mounted by any MCP server, imported by a python harness, or driven from the
command line:

    python aiscientist/skills/evo_substitution_prior_adapter.py --tool-spec
    python aiscientist/skills/evo_substitution_prior_adapter.py --gene KRAS --position 12 \
        --ref-aa G --alt-aa P
    echo '{"gene":"KRAS","position":12,"ref_aa":"G","alt_aa":"D"}' | \
        python aiscientist/skills/evo_substitution_prior_adapter.py
    python aiscientist/skills/evo_substitution_prior_adapter.py --batch changes.json
    python aiscientist/skills/evo_substitution_prior_adapter.py --selftest

THE ONE RULE THIS FILE ENFORCES IN CODE, not in prose. Q5-substitution-prior-SPEC.md
section 6 ends: "an answer with falsifiable_in_this_box = False is returned to the agent
with its flag and is NOT counted in any metric." So every answer carries
`counted_in_scored_total`, handle_batch() reports `n_excluded_from_scored_total` with the
reason for each, and an unfalsifiable answer's `score` is accompanied by
`score_is_unfalsifiable_in_this_box: true`. An agent that totals these answers cannot do so
without seeing which ones do not belong in the total.

WHAT THE CONFIDENCE FIELD IS, exactly. Not a probability. This tool offers no probability,
and that is a measured decision rather than modesty: on the validation split the default
grid point's mean missense Matthews correlation coefficient is NEGATIVE (see
MEASURED_PREDICTIVE_VALUE below), so a calibrated fatality probability derived from this
score would be a fabrication. The confidence field is one of four named classes defined by
how much measurement stands behind the substitution, and the numbers that define each class
travel with the answer.

WHAT IT CANNOT EVALUATE, returned in every answer under `could_not_evaluate`. Cell line.
Mechanism. Catalytic loss. Any substitution with no measured row in this panel, as a
calibrated claim. See the skill module's docstring for the full list and its sources.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from evo_substitution_prior import (  # noqa: E402
    AA, DEFAULT_CONFIG, PRIOR_DIR, THE_DECLARATION, Prior, calibratable,
)

TOOL_NAME = "evo_substitution_prior"

# Measured on the validation split - the 44 panel genes that are NOT ffff-proto5's three
# held-out targets - by evo_substitution_prior.py --score at the default grid point, using
# features/baseline.py's own evaluate() and mcc(). Refreshed by --refresh-measured-value.
MEASURED_PREDICTIVE_VALUE = {
    "_measure": "mean missense Matthews correlation coefficient over (gene, editor, cell "
                "line) pairs with at least 5 fatal and at least 20 total changes, at the "
                "operating point where predicted-positive count equals actual fatal count. "
                "Validation split only; ffff-proto5 never read.",
    "validation_split_mean_missense_mcc": None,
    "physics_baseline_same_rows": None,
    "n_scorable_pairs": None,
    "pooled_estimated_ceiling": 0.441,
    "measured_a375_replicate_ceiling": 0.7578,
    "_how_to_read_this": "If the value is at or below zero, this score does NOT rank fatal "
                         "changes above tolerated ones in this box and must not be used as "
                         "a fatality predictor. The reachability and falsifiability flags "
                         "in the same answer are exact combinatorial facts about the "
                         "genetic code and this guide library, and remain usable.",
    "source_file": "aiscientist/track2-evolutionary/prior/validation_score.json",
}

_SCORE_CACHE = os.path.join(PRIOR_DIR, "validation_score.json")
if os.path.isfile(_SCORE_CACHE):
    try:
        _s = json.load(open(_SCORE_CACHE, encoding="utf-8"))
        MEASURED_PREDICTIVE_VALUE.update({
            "validation_split_mean_missense_mcc":
                _s["headline"]["mean_missense_mcc_prior"],
            "physics_baseline_same_rows":
                _s["headline"]["mean_missense_mcc_physics_same_pairs"],
            "n_scorable_pairs": _s["headline"]["n_pairs"],
        })
    except (KeyError, ValueError, OSError):
        pass

CONFIDENCE_CLASSES = {
    "calibrated_two_sided": "this substitution has at least 11 distinct measured changes in "
                            "the panel AND at least one change resting on two or more "
                            "guides, so a two-sided calibration exists for it. 23 of 380.",
    "measured_one_sided": "this substitution is measured in the panel but has no change "
                          "resting on two or more guides, or fewer than 11 distinct "
                          "changes, so its calibration is one-sided. 5 of 380 are "
                          "one-sided (P->S, G->R, G->E, G->D, A->T) and A->T also sits "
                          "below the 11-change floor at 2 distinct changes.",
    "prior_only_unfalsifiable": "this substitution has no measured row in this panel, so "
                                "the number is a prior and nothing in this box can confirm "
                                "or refute it. 352 of 380 by that measure.",
    "no_evidence": "there is no alignment column at this position, or the position is not "
                   "in the screen, so there is no score at all. score is None, never 0.0.",
}

TOOL_SPEC = {
    "name": TOOL_NAME,
    "description": (
        "Evolutionary substitution prior for one amino-acid change. Answers for ALL 380 "
        "ordered substitutions from a per-position alignment profile and a published "
        "exchangeability matrix, and states whether the answer is falsifiable in this box. "
        "Use it to reason about changes the base editors CANNOT make (354 of 380 by the "
        "single-edit measure, 348 by cytosine chemistry including bystanders, 352 by "
        "'measured in this panel'): the screen can say nothing about those, and this tool "
        "says what the protein family says plus a flag that the claim is untestable here. "
        "It is NOT a fatality predictor - read measured_predictive_value in the answer "
        "before using the score to rank anything. It knows nothing about cell line or "
        "mechanism."),
    "inputSchema": {
        "type": "object",
        "properties": {
            "gene": {"type": "string", "description": "gene symbol as the screen names it"},
            "position": {"type": "integer",
                         "description": "residue number in the SCREEN's numbering. For "
                                        "BRCA1, HNRNPU, NF1 and PELP1 this is not the "
                                        "UniProt canonical numbering (D-300); the tool "
                                        "returns index_column_used so you can check."},
            "ref_aa": {"type": "string", "enum": list(AA),
                       "description": "reference amino acid, one letter. The tool REFUSES "
                                      "if this is not the screen's residue at that "
                                      "position rather than answering about another one."},
            "alt_aa": {"type": "string", "enum": list(AA),
                       "description": "substituted amino acid, one letter. '*' (stop gain) "
                                      "is out of scope and raises."},
            "source": {"type": "string", "enum": ["A", "B", "AB"],
                       "description": "A = Ensembl Compara one-to-one orthologues "
                                      "(default, 99.71% of positions covered); B = Pfam "
                                      "domain family (43.50% covered, deeper where it "
                                      "exists); AB = pooled."},
        },
        "required": ["gene", "position", "ref_aa", "alt_aa"],
    },
}

_PRIOR: dict[str, Prior] = {}


def _prior(source: str) -> Prior:
    if source not in _PRIOR:
        _PRIOR[source] = Prior({"source": source})
    return _PRIOR[source]


def _confidence(a: dict) -> tuple[str, dict]:
    if a["score"] is None:
        cls = "no_evidence"
    elif not a["falsifiable_in_this_box"]:
        cls = "prior_only_unfalsifiable"
    elif a["calibratable"]:
        cls = "calibrated_two_sided"
    else:
        cls = "measured_one_sided"
    return cls, {
        "class": cls,
        "what_the_class_means": CONFIDENCE_CLASSES[cls],
        "panel_rows_for_this_substitution": a["panel_rows"],
        "panel_distinct_changes_for_this_substitution": a["panel_distinct_changes"],
        "n_eff_in_this_alignment_column": a["n_eff"],
        "n_sequences_in_this_alignment_column": a["n_seqs"],
        "detection_floor": a["detection_floor"],
        "detection_floor_means": "the smallest frequency of a non-reference residue this "
                                 "column could have ruled out. A column with n_eff near 1 "
                                 "rules out almost nothing, so 'this position is not "
                                 "conserved' must never be written without n_eff beside it.",
        "depth_ok_at_n_eff_floor_%g" % DEFAULT_CONFIG["n_eff_floor"]: a["depth_ok"],
        "is_a_probability": False,
        "why_no_probability": "the score's measured discrimination on the validation split "
                              "is reported in measured_predictive_value; deriving a "
                              "fatality probability from a score that does not rank the "
                              "labels would be a fabrication.",
    }


def _could_not_evaluate(a: dict) -> list[str]:
    out = [
        "WHICH CELL LINE. The family alignment never saw HAP1, MELJUSO, OVCAR8, A375 or "
        "HA1E, and essentiality is a property of the cell (D-016). This score is the same "
        "number in every line, which is itself a statement about its limits.",
        "MECHANISM. A negative score says the family avoids this amino acid here. It does "
        "not say whether the protein would misfold, lose a partner or mislocalise.",
        "CATALYTIC LOSS. 0 of 3,537 measured positions in this panel touch a UniProt "
        "active-site feature (D-020), so that mechanism class is untestable in this box "
        "whatever the prior says.",
        "DIRECTION, beyond the target amino acid's overall rarity as far as the published "
        "matrix is concerned: log2(q_ij/q_ji) = log2(pi_j/pi_i) exactly for any reversible "
        "model, median 0.695 bits under LG. Every other asymmetry comes from this "
        "position's own alignment column and inherits its n_eff of %s." % a["n_eff"],
    ]
    if not a["falsifiable_in_this_box"]:
        out.insert(0, "WHETHER THIS ANSWER IS RIGHT. %s has %d measured rows in this panel "
                      "(reason: %s), so no experiment available in this box can confirm or "
                      "refute it. The answer is a prior, and the calibration measured on "
                      "the 28 substitutions that ARE measured does not transfer to it."
                      % (a["substitution"], a["panel_rows"], a["falsifiability_reason"]))
    if a["score"] is None:
        out.insert(0, "ANY SCORE AT ALL for this position: %s. score is None and is NOT "
                      "0.0, because 0.0 is a real score meaning 'as often as the "
                      "background expects'." % a["falsifiability_reason"])
    if a["score"] is not None and not a["depth_ok"]:
        out.insert(0, "CONSERVATION AT THIS POSITION with any confidence: n_eff is %s, "
                      "below the %g floor, and the detection floor is %s - this column "
                      "could not have ruled out a non-reference residue occurring at up to "
                      "%s of sequences."
                      % (a["n_eff"], DEFAULT_CONFIG["n_eff_floor"], a["detection_floor"],
                         a["detection_floor"]))
    return out


def handle(payload: dict) -> dict:
    """The whole tool. dict in, JSON-serialisable dict out. Never raises for a bad request:
    an error is returned as data, because an exception across an MCP boundary tells the
    agent nothing it can act on."""
    # A consumer that does not know this adapter's argument shape will try a list first -
    # harness/score_skills_on_val.py does exactly that, and five different shapes arrived
    # across the project's ten adapters. Accept the list rather than return an error the
    # caller cannot act on.
    if isinstance(payload, list):
        return handle_batch(payload)
    if isinstance(payload, dict) and isinstance(payload.get("changes"), list):
        return handle_batch(payload["changes"])
    if not isinstance(payload, dict):
        return {"ok": False, "error": "payload must be a JSON object with keys gene, "
                                      "position, ref_aa, alt_aa (or a list of them)"}
    missing = [k for k in ("gene", "position", "ref_aa", "alt_aa") if payload.get(k) in
               (None, "")]
    if missing:
        return {"ok": False, "error": "missing required field(s): %s" % missing,
                "tool_spec": TOOL_SPEC["inputSchema"]}
    source = str(payload.get("source", DEFAULT_CONFIG["source"]))
    if source not in ("A", "B", "AB"):
        return {"ok": False, "error": "source must be A, B or AB, got %r" % source}
    try:
        a = _prior(source).call(payload["gene"], int(payload["position"]),
                                payload["ref_aa"], payload["alt_aa"])
    except ValueError as e:
        return {"ok": False, "error": str(e), "error_kind": "refused_rather_than_guessed",
                "request": {k: payload.get(k) for k in
                            ("gene", "position", "ref_aa", "alt_aa", "source")}}
    except SystemExit as e:
        return {"ok": False, "error": "the prior is not built: run "
                                      "`python aiscientist/skills/"
                                      "evo_substitution_prior.py --build` (%s)" % e}

    cls, conf = _confidence(a)
    return {
        "ok": True,
        "tool": TOOL_NAME,
        "request": {"gene": a["gene"], "position": a["position"], "ref_aa": a["ref_aa"],
                    "alt_aa": a["alt_aa"], "source": source},
        "substitution": a["substitution"],
        # ------------------------------------------------------------------ the two numbers
        # `score` follows the CONSUMER's convention - harness/score_skills_on_val.py's
        # number_of() documents it as "higher must mean more damaging" - so it is the
        # NEGATED log-odds. `prior_log2_odds` is the raw family statistic in the direction
        # the specification defines, where more negative means the family avoids this amino
        # acid here. Both are returned under unambiguous names and neither is silent about
        # its direction.
        #
        # WHY THIS FLIP EXISTS, recorded because it was a real bug and cost a measurement.
        # The first version returned only the raw log-odds under the name `score`. The
        # project's validation scorer reads `score` first and assumes higher = worse, so it
        # ranked this skill's answers BACKWARDS and would have reported an area under the
        # receiver operating characteristic curve reflected about 0.5. The skill was
        # arithmetically right and the published number would have been wrong, which is the
        # most expensive kind of error available to a tool: one that no test of the tool's
        # own arithmetic can catch, because the error is in the contract between two files.
        "score": None if a["score"] is None else -a["score"],
        "score_direction": "HIGHER means more damaging, the convention of "
                           "harness/score_skills_on_val.py number_of(). This is the "
                           "NEGATED prior_log2_odds.",
        "prior_log2_odds": a["score"],
        "prior_log2_odds_direction": "more NEGATIVE means the family uses this amino acid "
                                     "at this position LESS often than its overall "
                                     "abundance predicts. This is the specification's "
                                     "direction and the one the skill module returns.",
        "score_kind": a["score_kind"],
        "score_is_computed_not_observed": True,
        "score_is_unfalsifiable_in_this_box": not a["falsifiable_in_this_box"],
        "counted_in_scored_total": bool(a["falsifiable_in_this_box"] and a["score"] is not None),
        "reachability": {
            "reachable_by_our_editors": a["reachable_by_our_editors"],
            "reachable_by_our_editors_incl_bystander":
                a["reachable_by_our_editors_incl_bystander"],
            "reachable_by_single_nucleotide": a["reachable_by_single_nucleotide"],
            "needs_codon_saturation": a["needs_codon_saturation"],
            "min_nucleotide_changes": a["min_nt_changes"],
            "_measure": "three different counts of 'reachable' over the 380 ordered "
                        "substitutions: 26 by one C-to-T or G-to-A edit (D-015), 32 by "
                        "cytosine chemistry allowing bystander edits in the same codon, "
                        "150 by any single nucleotide change. These are facts about the "
                        "genetic code and this guide library, not predictions.",
        },
        "falsifiable_in_this_box": a["falsifiable_in_this_box"],
        "falsifiability_reason": a["falsifiability_reason"],
        "panel_rows": a["panel_rows"],
        # ------------------------------------------------------------------- the verdict
        # DELIBERATELY NOT a fatal/tolerated call, and this is the honest answer rather
        # than a gap. The project's scorer maps any verdict containing FATAL or TOLERATED
        # to a binary prediction and everything else to "no call", and states that a skill
        # "is never credited with a lucky guess it did not make, and never punished for
        # declining". On the validation split this score's mean missense Matthews
        # correlation coefficient is NEGATIVE and its ordering is at chance, so emitting a
        # binary call would be asserting a discrimination that has been measured not to
        # exist. What this skill contributes instead is (a) the ordering number above, which
        # is threshold-free and can be measured by area under the curve, and (b) the
        # falsifiability flag, which is an exact fact rather than a prediction.
        #
        # WHAT WOULD LICENSE A BINARY VERDICT: an area under the receiver operating
        # characteristic curve meaningfully above 0.500 on a held-out set, plus a threshold
        # fitted on a set disjoint from the one it is reported on. Neither exists today.
        "verdict": ("UNFALSIFIABLE_REGION" if not a["falsifiable_in_this_box"]
                    else "NO_CALL_BY_EVOLUTIONARY_PRIOR"),
        "why_no_binary_verdict":
            "this skill declines to call fatal or tolerated. Its ordering is reported as "
            "`score` for a threshold-free measure; its measured discrimination on the "
            "validation split is in measured_predictive_value and is at chance, so a "
            "binary call would assert more than has been measured.",
        "confidence": cls,
        "confidence_detail": conf,
        "could_not_evaluate": _could_not_evaluate(a),
        "measured_predictive_value": MEASURED_PREDICTIVE_VALUE,
        "measure": a["measure"],
        "index_column_used": a["index_column_used"],
        "config": a["config"],
        "declaration": THE_DECLARATION,
    }


def handle_batch(payloads: list) -> dict:
    """Many changes at once, with the scored-total rule enforced ACROSS the set, which is
    where it actually matters: an agent summing answers one at a time will not notice that
    most of them do not belong in the sum."""
    answers = [handle(p) for p in payloads]
    counted = [a for a in answers if a.get("counted_in_scored_total")]
    excluded = [{"substitution": a.get("substitution") or a.get("request"),
                 "reason": a.get("falsifiability_reason") or a.get("error")}
                for a in answers if not a.get("counted_in_scored_total")]
    return {
        "ok": True,
        "n_requested": len(payloads),
        "n_counted_in_scored_total": len(counted),
        "n_excluded_from_scored_total": len(excluded),
        "excluded": excluded,
        "rule": "Q5-substitution-prior-SPEC.md section 6: an answer with "
                "falsifiable_in_this_box = False is returned with its flag and is NOT "
                "counted in any metric. This adapter enforces that here rather than "
                "documenting it.",
        "answers": answers,
        "declaration": THE_DECLARATION,
    }


def refresh_measured_value() -> dict:
    """Re-run the validation scoring and cache it where this adapter reads it from.
    VALIDATION SPLIT ONLY. Nothing in this path touches ffff-proto5."""
    from evo_substitution_prior import score_on_validation
    r = score_on_validation(Prior(), verbose=True)
    json.dump(r, open(_SCORE_CACHE, "w", encoding="utf-8"), indent=1, default=str)
    print("\nwritten: %s" % _SCORE_CACHE)
    return r


def selftest() -> int:
    """Four checks that the adapter's own contract holds. Prints real output."""
    fails = 0

    def ck(name, got, want):
        nonlocal fails
        ok = got == want
        fails += (not ok)
        print("  [%s] %-56s got=%s want=%s" % ("PASS" if ok else "FAIL", name, got, want))

    a = handle({"gene": "KRAS", "position": 12, "ref_aa": "G", "alt_aa": "D"})
    ck("measured substitution is counted in a scored total",
       (a["ok"], a["counted_in_scored_total"], a["falsifiability_reason"]),
       (True, True, "FALSIFIABLE"))
    b = handle({"gene": "KRAS", "position": 12, "ref_aa": "G", "alt_aa": "P"})
    ck("unreachable substitution answers but is NOT counted",
       (b["ok"], b["score"] is not None, b["counted_in_scored_total"],
        b["score_is_unfalsifiable_in_this_box"]),
       (True, True, False, True))
    c = handle({"gene": "KRAS", "position": 12, "ref_aa": "W", "alt_aa": "D"})
    ck("a wrong reference residue is refused as data, not raised",
       (c["ok"], c.get("error_kind")), (False, "refused_rather_than_guessed"))
    d = handle({"gene": "KRAS", "position": 12, "ref_aa": "G", "alt_aa": "*"})
    ck("stop gain is refused as data, not raised",
       (d["ok"], d.get("error_kind")), (False, "refused_rather_than_guessed"))
    e = handle({"gene": "KRAS", "ref_aa": "G", "alt_aa": "D"})
    ck("a missing field returns the schema rather than a traceback",
       (e["ok"], "tool_spec" in e), (False, True))
    f = handle_batch([
        {"gene": "KRAS", "position": 12, "ref_aa": "G", "alt_aa": "D"},
        {"gene": "KRAS", "position": 12, "ref_aa": "G", "alt_aa": "P"},
        {"gene": "KRAS", "position": 12, "ref_aa": "G", "alt_aa": "W"},
    ])
    ck("batch enforces the scored-total rule across the set",
       (f["n_requested"], f["n_counted_in_scored_total"],
        f["n_excluded_from_scored_total"]), (3, 1, 2))
    ck("every answer carries what it could not evaluate",
       all(len(x["could_not_evaluate"]) >= 4 for x in f["answers"] if x["ok"]), True)
    # The contract with harness/score_skills_on_val.py, which reads `score` as
    # "higher = more damaging". Getting this backwards would publish a reflected area
    # under the curve from arithmetic that is entirely correct, so it is tested.
    ck("score is the NEGATED log-odds, so higher means more damaging",
       (a["score"], a["prior_log2_odds"], a["score"] == -a["prior_log2_odds"]),
       (-0.7275, 0.7275, True))
    g = handle([{"gene": "KRAS", "position": 12, "ref_aa": "G", "alt_aa": "D"},
                {"gene": "KRAS", "position": 12, "ref_aa": "G", "alt_aa": "P"}])
    ck("handle() accepts a bare list and a {'changes': [...]} wrapper",
       (g.get("n_requested"),
        handle({"changes": [{"gene": "KRAS", "position": 12, "ref_aa": "G",
                             "alt_aa": "D"}]}).get("n_requested")), (2, 1))
    ck("no answer claims a fatal or tolerated call, because none has been earned",
       sorted({x["verdict"] for x in f["answers"] if x["ok"]}),
       ["NO_CALL_BY_EVOLUTIONARY_PRIOR", "UNFALSIFIABLE_REGION"])
    print("\n%s" % ("all adapter checks passed" if not fails
                    else "%d adapter check(s) FAILED" % fails))
    print("WHAT THIS DOES NOT COVER: it checks the adapter's contract - flags, refusals, "
          "the\n  scored-total rule - and not whether the score means anything. "
          "evo_substitution_prior.py\n  --score does that, and its answer is in "
          "measured_predictive_value in every reply.")
    return 1 if fails else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\nHOW IT PLUGS IN")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tool-spec", action="store_true", help="print the MCP tool definition")
    ap.add_argument("--gene"); ap.add_argument("--position", type=int)
    ap.add_argument("--ref-aa"); ap.add_argument("--alt-aa")
    ap.add_argument("--source", choices=["A", "B", "AB"], default=None)
    ap.add_argument("--batch", help="a JSON file holding a list of request objects")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--refresh-measured-value", action="store_true",
                    help="re-run the VALIDATION scoring and cache it for this adapter")
    a = ap.parse_args(argv)

    if a.tool_spec:
        print(json.dumps(TOOL_SPEC, indent=1))
        return 0
    if a.selftest:
        return selftest()
    if a.refresh_measured_value:
        refresh_measured_value()
        return 0
    if a.batch:
        print(json.dumps(handle_batch(json.load(open(a.batch, encoding="utf-8"))), indent=1))
        return 0
    if a.gene:
        req = {"gene": a.gene, "position": a.position, "ref_aa": a.ref_aa,
               "alt_aa": a.alt_aa}
        if a.source:
            req["source"] = a.source
        print(json.dumps(handle(req), indent=1))
        return 0
    data = sys.stdin.read().strip()
    if not data:
        ap.print_help()
        return 0
    payload = json.loads(data)
    out = handle_batch(payload) if isinstance(payload, list) else handle(payload)
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
