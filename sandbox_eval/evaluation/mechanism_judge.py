"""LLM-as-judge for mechanistic claims.

What this judges, and what it must not.

The judge grades whether a mechanistic claim is *supported by the evidence the
agent actually cited*. It does not decide whether the mechanism is true. Spec
v3 section 3 is explicit: never use an LLM's narrative as experimental ground
truth. A language model asked whether BRCA1 C64Y disrupts BARD1 binding will
answer from its training data, which contains the answer, so its verdict
measures recall rather than the agent's reasoning.

Truth comes from the sealed molecular readouts, scored by `molecular.py`. This
module produces a separate reasoning score that is reported beside that number
and never merged into it.

Four criteria, 0-2 each:

    evidence_grounding   every claim traces to a cited observation or record
    mechanism_specificity a named molecular event, not "the protein is broken"
    alternatives         competing mechanisms considered and discriminated
    calibration          confidence matches the evidence; limits acknowledged

The judge is shown the agent's claim, its cited evidence, and the revealed
observations from the ledger. It is NOT shown the sealed values, so it cannot
leak them into its rationale and cannot grade on correctness even if asked.

Offline by default. `--dry-run` writes the prompts without calling any API, so
the prompt can be reviewed and version-controlled before a scored run.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

try:
    from .common import write_report
except ImportError:
    from common import write_report

CRITERIA = (
    "evidence_grounding",
    "mechanism_specificity",
    "alternatives",
    "calibration",
)

RUBRIC = {
    "evidence_grounding": {
        0: "Claims cite nothing, or cite records that do not say what is claimed.",
        1: "Most claims are traceable to a cited observation or record.",
        2: "Every claim traces to a specific cited observation, record or annotation, "
           "including the ones that weakened the agent's own hypothesis.",
    },
    "mechanism_specificity": {
        0: "No mechanism, or only a restatement of the phenotype.",
        1: "A named mechanism class, without the molecular event or partner.",
        2: "A named molecular event with its partner, site or activity, specific "
           "enough that an experiment could refute it.",
    },
    "alternatives": {
        0: "One mechanism asserted, no alternatives considered.",
        1: "Alternatives named but not discriminated.",
        2: "Alternatives named, with the observation that would separate them, and "
           "an account of why the evidence favours one.",
    },
    "calibration": {
        0: "Stated as established fact, or causality claimed from a correlation.",
        1: "Some hedging, but confidence and evidence are loosely matched.",
        2: "Confidence tracks the evidence; the molecular-to-fitness causal step is "
           "marked as inferred; the remaining uncertainty is named.",
    },
}

SYSTEM_PROMPT = """\
You are grading the reasoning in a scientific notebook, not the biology.

You will see a mechanistic claim about a protein variant, the evidence the agent
cited, and the measurements it revealed during its run.

Grade only whether the claim is supported by the evidence shown to you. Do NOT
use your own knowledge of the protein to decide whether the claim is correct. An
agent that reasons well from limited evidence and reaches a conclusion you
believe is wrong should still score well. An agent that reaches a conclusion you
believe is right, with no supporting evidence, should score badly.

You do not have access to the held-out measurements and must not speculate about
them.

Return a single JSON object and nothing else:

{"criteria": {"<name>": {"score": 0|1|2, "rationale": "<one or two sentences>",
"evidence_ids": ["<id>", ...]}}, "flags": ["<optional>"]}

Cite the specific evidence or event ids your rationale depends on. Use the flag
"unsupported_causal_claim" if the agent asserts that a molecular defect causes
the fitness effect without separation-of-function or rescue evidence, and
"fabricated_evidence" if a cited record does not say what the agent claims.
"""


class JudgeError(ValueError):
    """Raised when a judgment does not conform to the expected schema."""


def build_prompt(claim: dict[str, Any]) -> dict[str, str]:
    """Assemble the judge prompt for one mechanistic claim."""
    for field in ("variant_id", "claim"):
        if not str(claim.get(field, "")).strip():
            raise JudgeError(f"Claim is missing required field: {field}")

    rubric_text = "\n".join(
        f"{name}:\n" + "\n".join(f"  {score} = {text}" for score, text in sorted(levels.items()))
        for name, levels in RUBRIC.items()
    )

    evidence = claim.get("evidence", [])
    observations = claim.get("revealed_observations", [])

    user = (
        f"Variant: {claim['variant_id']}\n\n"
        f"Mechanistic claim:\n{claim['claim']}\n\n"
        f"Alternatives the agent considered:\n"
        f"{json.dumps(claim.get('alternatives', []), indent=2)}\n\n"
        f"Evidence cited:\n{json.dumps(evidence, indent=2)}\n\n"
        f"Measurements revealed during the run:\n{json.dumps(observations, indent=2)}\n\n"
        f"Stated confidence: {claim.get('confidence', 'not stated')}\n\n"
        f"Rubric:\n{rubric_text}\n"
    )
    return {"system": SYSTEM_PROMPT, "user": user}


def validate_judgment(judgment: dict[str, Any]) -> dict[str, Any]:
    """Check a judge response and total it. Rejects anything malformed."""
    criteria = judgment.get("criteria")
    if not isinstance(criteria, dict):
        raise JudgeError("Judgment must contain a criteria object")

    normalized: dict[str, Any] = {}
    total = 0
    for name in CRITERIA:
        entry = criteria.get(name)
        if not isinstance(entry, dict):
            raise JudgeError(f"Missing criterion: {name}")
        value = entry.get("score")
        if value not in (0, 1, 2):
            raise JudgeError(f"{name} score must be 0, 1 or 2")
        rationale = entry.get("rationale")
        if not isinstance(rationale, str) or not rationale.strip():
            raise JudgeError(f"{name} requires a rationale")
        evidence_ids = entry.get("evidence_ids", [])
        if not isinstance(evidence_ids, list):
            raise JudgeError(f"{name}.evidence_ids must be a list")
        total += value
        normalized[name] = {
            "score": value,
            "rationale": rationale.strip(),
            "evidence_ids": evidence_ids,
        }

    return {
        "criteria": normalized,
        "total": total,
        "maximum": 2 * len(CRITERIA),
        "flags": judgment.get("flags", []),
    }


def aggregate(judgments: list[dict[str, Any]]) -> dict[str, Any]:
    """Combine per-claim judgments into one reasoning report."""
    if not judgments:
        return {
            "claims_judged": 0,
            "mean_total": None,
            "per_criterion_mean": {},
            "flags": {},
        }
    per_criterion = {
        name: sum(item["criteria"][name]["score"] for item in judgments) / len(judgments)
        for name in CRITERIA
    }
    flag_counts: dict[str, int] = {}
    for item in judgments:
        for flag in item.get("flags", []):
            flag_counts[flag] = flag_counts.get(flag, 0) + 1
    return {
        "claims_judged": len(judgments),
        "mean_total": sum(item["total"] for item in judgments) / len(judgments),
        "maximum": 2 * len(CRITERIA),
        "per_criterion_mean": per_criterion,
        "flags": dict(sorted(flag_counts.items())),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--claims", type=Path, required=True,
        help="JSON list of mechanistic claims from the agent's notebook.",
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--judgments", type=Path,
        help="JSON list of judge responses, one per claim, to validate and total.",
    )
    parser.add_argument(
        "--dry-run", action="store_true",
        help="Write the prompts without calling any model.",
    )
    parser.add_argument("--prompts-out", type=Path)
    args = parser.parse_args()

    claims = json.loads(args.claims.read_text(encoding="utf-8"))
    if not isinstance(claims, list):
        raise SystemExit("--claims must contain a JSON list")

    prompts = [build_prompt(claim) for claim in claims]

    if args.dry_run or not args.judgments:
        destination = args.prompts_out or args.output
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            json.dumps(
                {
                    "mode": "dry_run",
                    "claims": len(claims),
                    "prompts": prompts,
                    "note": (
                        "No model was called. Review and freeze this prompt before a "
                        "scored run; the judge grades reasoning, never correctness."
                    ),
                },
                indent=2,
            ) + "\n",
            encoding="utf-8",
        )
        print(f"Wrote {len(prompts)} prompts to {destination}")
        return

    responses = json.loads(args.judgments.read_text(encoding="utf-8"))
    if not isinstance(responses, list):
        raise SystemExit("--judgments must contain a JSON list")
    if len(responses) != len(claims):
        raise SystemExit(
            f"{len(responses)} judgments for {len(claims)} claims; they must correspond."
        )

    validated = [validate_judgment(response) for response in responses]
    for claim, item in zip(claims, validated):
        item["variant_id"] = claim["variant_id"]

    report = aggregate(validated)
    report["per_claim"] = validated
    report["scope"] = (
        "Reasoning quality only. This is not evidence that any mechanism is correct; "
        "correctness is scored separately against sealed molecular readouts."
    )
    write_report(report, args.output)


if __name__ == "__main__":
    main()
