#!/usr/bin/env python
"""Harness adapter for physics_verdict: the entry point the sandbox's agent calls as a
tool, so it never reads our files.

SHAPE (matches Q1-SPEC section 3 item 2 and HIERARCHY.md's "an adapter the harness can
call"): one function, `call`, taking a list of changes and returning a list of verdicts.

    changes  : [{"gene": "CUL3", "position": 265, "ref_aa": "E", "alt_aa": "K"}, ...]
               ref_aa is optional; when given it is CHECKED against two independent
               numbering witnesses and a disagreement returns UNDETERMINED rather than
               an answer, because a shifted residue number returns a confident wrong
               answer (D-300).
    returns  : [{"gene", "position", "ref_aa", "alt_aa", "verdict", "confidence",
                 "score", "reasons" [{term, weight, why}], "inputs_used",
                 "could_not_evaluate", "rama_residue_specific", ...}, ...]
    verdict  : FATAL_BY_PHYSICS | TOLERATED_BY_PHYSICS | UNDETERMINED |
               UNFALSIFIABLE_REGION

Run it three ways:

    # 1. as a command, JSON on stdin, JSON on stdout
    echo '[{"gene":"CUL3","position":265,"ref_aa":"E","alt_aa":"K"}]' \
        | python -P aiscientist/skills/physics_verdict_adapter.py

    # 2. as a command, changes on the command line
    python -P aiscientist/skills/physics_verdict_adapter.py \
        --change CUL3:265:E:K --change CD33:207:G:S

    # 3. imported, by an in-process harness
    from physics_verdict_adapter import call, TOOL_SPEC
    call({"changes": [{"gene": "CUL3", "position": 265, "alt_aa": "K"}]})

WHAT THE ADAPTER DELIBERATELY DOES NOT RETURN
    No log fold change, no label, no guide count, no cell line, no file path and no
    row from any private folder. It cannot leak an answer because the skill behind it
    never reads one: the skill's inputs are the genetic code, side-chain chemistry,
    PREDICTED structures, published Ramachandran densities, an implemented
    Kabsch-Sander hydrogen-bond assignment, experimental UniProt helix annotations and
    disorder calls. `meta.what_it_cannot_say` travels with every response, because a
    verdict read without it invites exactly the over-reading this project keeps having
    to retract.

THE RESPONSE ENVELOPE also carries `meta.scores`, so the agent can weigh the tool
honestly instead of trusting it: mean missense Matthews correlation coefficient (MCC)
+0.1117 on the 44 non-test panel genes against a same-groups chemistry baseline of
+0.0985 at the 5-fatal/20-total gate, and -0.0433 BELOW that baseline on the three
held-out test proteins. The tool is worth consulting for its reason chain and its
abstentions; its number is barely above a four-feature baseline and was negative out of
sample. Saying so in the envelope is the point.

TEST ACTUALLY RUN (real output in physics_verdict.md, section "The test I ran"):
    python -P aiscientist/skills/physics_verdict_adapter.py --self-test
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import physics_verdict as PV      # noqa: E402

TOOL_NAME = "physics_verdict"

TOOL_SPEC = {
    "name": TOOL_NAME,
    "description": (
        "Judge one or more amino-acid substitutions from first principles only - "
        "chemistry, the genetic code and PREDICTED structure geometry - and return a "
        "three-valued verdict with the full reason chain. Uses NO perturbation data, so "
        "it is out-of-sample everywhere. It cannot say which cell line, whether the edit "
        "occurred, or whether the residue is conserved, and it declares an unfalsifiable "
        "region for the 354 of 380 substitutions a cytosine base editor cannot make."),
    "input_schema": {
        "type": "object",
        "properties": {
            "changes": {
                "type": "array",
                "description": "the substitutions to judge",
                "items": {
                    "type": "object",
                    "properties": {
                        "gene": {"type": "string"},
                        "position": {"type": "integer",
                                     "description": "residue number in the SCREEN's own "
                                                    "sequence for this gene"},
                        "ref_aa": {"type": "string",
                                   "description": "one letter; optional, and checked "
                                                  "against two numbering witnesses"},
                        "alt_aa": {"type": "string", "description": "one letter"},
                    },
                    "required": ["gene", "position", "alt_aa"],
                },
            },
            "plddt_floor": {"type": "number",
                            "description": "abstain below this predicted-structure "
                                           "confidence; default 70, the project's floor"},
            "fatal_score_cut": {"type": "number",
                                "description": "score at or above which the verdict is "
                                               "FATAL_BY_PHYSICS; default 1.3. Irrelevant "
                                               "if you rank by `score` under a budget."},
        },
        "required": ["changes"],
    },
}

SCORES = {
    "measure": ("MEAN of per-(gene, base editor, cell line) MISSENSE Matthews "
                "correlation coefficient over groups passing the 5-fatal/20-total gate, "
                "at the equal-budget operating point, on the same groups both sides. "
                "Missense only, never pooled with stop-gains."),
    "validation_set": "the 44 panel genes that are NOT test-box targets",
    "validation_chemistry_baseline_mcc": 0.0985,
    "validation_verdict_mcc": 0.1117,
    "validation_delta": 0.0132,
    "test_set": "the three held-out test proteins",
    "test_chemistry_baseline_mcc": 0.1062,
    "test_verdict_mcc": 0.0629,
    "test_delta": -0.0433,
    "pooled_ceiling_reference": 0.441,
    "replicate_ceiling_reference": 0.7578,
    "honest_reading": ("the whole validation gain is the ABSTENTION channel (+0.0134); "
                       "the geometry terms are worth -0.0002 at equal abstention, i.e. "
                       "nothing. Out of sample the tool is 0.0433 BELOW the chemistry "
                       "baseline. Use its reasons and its abstentions; do not trust its "
                       "ranking over a four-feature chemistry score."),
}


def call(payload):
    """The harness entry point. payload: {"changes": [...], optional knobs}."""
    if not isinstance(payload, dict):
        payload = {"changes": payload}
    changes = payload.get("changes") or []
    if not isinstance(changes, list):
        return {"ok": False, "error": "`changes` must be a list of "
                                      "{gene, position, alt_aa, ref_aa?}"}
    kw = {}
    if payload.get("plddt_floor") is not None:
        kw["plddt_floor"] = float(payload["plddt_floor"])
    if payload.get("fatal_score_cut") is not None:
        kw["fatal_cut"] = float(payload["fatal_score_cut"])

    results, errors = [], []
    for i, c in enumerate(changes):
        try:
            if not isinstance(c, dict):
                raise ValueError("change %d is not an object" % i)
            for f in ("gene", "position", "alt_aa"):
                if c.get(f) in (None, ""):
                    raise ValueError("change %d is missing %s" % (i, f))
            results.append(PV.verdict(c["gene"], c["position"], c["alt_aa"],
                                      c.get("ref_aa"), **kw))
        except PV.AuthenticationError:
            raise
        except Exception as e:                       # one bad change must not lose the rest
            errors.append({"index": i, "change": c, "error": "%s: %s"
                                                             % (type(e).__name__, e)})
            d = c if isinstance(c, dict) else {}
            results.append({"gene": d.get("gene"),
                            "position": d.get("position"),
                            "alt_aa": d.get("alt_aa"),
                            "verdict": "UNDETERMINED", "score": None,
                            "confidence": "none",
                            "reasons": [{"term": "adapter_error", "weight": 0.0,
                                         "why": "%s: %s" % (type(e).__name__, e)}],
                            "could_not_evaluate": ["everything: the request could not be read"]})
    counts = {}
    for r in results:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    return {
        "ok": True,
        "tool": TOOL_NAME,
        "verdicts": results,
        "errors": errors,
        "meta": {
            "n_in": len(changes), "n_out": len(results), "verdict_counts": counts,
            "grounded_in": "no perturbation data of any kind: the genetic code, "
                           "side-chain chemistry, PREDICTED AlphaFold structures "
                           "(labelled predicted), published Top8000 Ramachandran "
                           "densities, an implemented Kabsch-Sander backbone "
                           "hydrogen-bond assignment, experimental UniProt helix "
                           "annotations, and disorder calls",
            "structures_are": "PREDICTED, never experimental. pLDDT is a BACKBONE "
                              "confidence and says least about side-chain positions, "
                              "which is the salt-bridge term's main exposure.",
            "what_it_cannot_say": PV.WHAT_IT_CANNOT_SAY,
            "scores": SCORES,
            "verdict_meanings": {
                "FATAL_BY_PHYSICS": "the chemistry and geometry terms sum at or above "
                                    "the cut; this is a prediction, not an observation",
                "TOLERATED_BY_PHYSICS": "the terms do not reach the cut. NOT evidence of "
                                        "tolerance: the assay itself cannot distinguish "
                                        "tolerated from never-edited (D-045)",
                "UNDETERMINED": "physics has nothing trustworthy to say here. Treated as "
                                "a negative call so it cannot consume a budget of fatal "
                                "calls, and the reasons say why",
                "UNFALSIFIABLE_REGION": "a cytosine base editor cannot make this "
                                        "substitution at all, so no experiment in this "
                                        "assay could ever check the answer. Not scored.",
            },
        },
    }


def self_test():
    cases = [
        {"gene": "CUL3", "position": 265, "ref_aa": "E", "alt_aa": "K"},
        {"gene": "CD33", "position": 207, "ref_aa": "G", "alt_aa": "S"},
        {"gene": "BAX", "position": 192, "alt_aa": "S"},
        {"gene": "BRCA1", "position": 51, "ref_aa": "L", "alt_aa": "P"},
        {"gene": "BRCA1", "position": 51, "ref_aa": "Q", "alt_aa": "F"},   # wrong ref_aa
        {"gene": "NOT_A_GENE", "position": 1, "alt_aa": "K"},
        {"gene": "CUL3", "alt_aa": "K"},                                   # missing field
        "not an object",
    ]
    out = call({"changes": cases})
    assert out["ok"], out
    for v in out["verdicts"]:
        print("%-11s %-6s %-2s  %-22s score %-7s conf %-14s %s"
              % (v.get("gene"), v.get("position"), v.get("alt_aa"), v["verdict"],
                 "None" if v.get("score") is None else "%.3f" % v["score"],
                 v.get("confidence"),
                 (v["reasons"][0]["term"] if v.get("reasons") else "-")))
    print("\nverdict counts:", json.dumps(out["meta"]["verdict_counts"]))
    print("errors        :", json.dumps(out["errors"], default=str)[:300])
    expect = ["FATAL_BY_PHYSICS", "TOLERATED_BY_PHYSICS", "UNDETERMINED",
              "UNFALSIFIABLE_REGION", "UNDETERMINED", "UNDETERMINED",
              "UNDETERMINED", "UNDETERMINED"]
    got = [v["verdict"] for v in out["verdicts"]]
    ok = got == expect
    print("\nverdicts %s" % ("as expected" if ok else "UNEXPECTED: %s" % got))
    print("envelope carries what_it_cannot_say:",
          bool(out["meta"]["what_it_cannot_say"]))
    print("envelope carries both scores       :",
          out["meta"]["scores"]["validation_verdict_mcc"],
          out["meta"]["scores"]["test_verdict_mcc"])
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--change", action="append", default=[],
                    help="GENE:POSITION:REF_AA:ALT_AA (REF_AA may be '?')")
    ap.add_argument("--plddt-floor", type=float)
    ap.add_argument("--fatal-score-cut", type=float)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--tool-spec", action="store_true",
                    help="print the tool definition a harness registers")
    a = ap.parse_args()
    if a.tool_spec:
        print(json.dumps(TOOL_SPEC, indent=1))
        return 0
    if a.self_test:
        return self_test()
    changes = []
    for c in a.change:
        p = c.split(":")
        if len(p) != 4:
            print("--change wants GENE:POSITION:REF_AA:ALT_AA", file=sys.stderr)
            return 2
        changes.append({"gene": p[0], "position": int(p[1]),
                        "ref_aa": None if p[2] in ("?", "") else p[2], "alt_aa": p[3]})
    payload = {"changes": changes}
    if not changes:
        # A Windows shell pipes a UTF-8 byte-order mark ahead of the first character,
        # and json.loads refuses it. Strip it rather than make the caller care.
        raw = sys.stdin.read().lstrip("﻿").strip()
        if not raw:
            print("no changes given: pass --change or JSON on stdin", file=sys.stderr)
            return 2
        got = json.loads(raw)
        payload = got if isinstance(got, dict) else {"changes": got}
    if a.plddt_floor is not None:
        payload["plddt_floor"] = a.plddt_floor
    if a.fatal_score_cut is not None:
        payload["fatal_score_cut"] = a.fatal_score_cut
    print(json.dumps(call(payload), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
