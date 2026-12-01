"""Sealed submission interface. The agent's only route to a score.

This follows the pattern in Rao et al., "Science sandboxes measure the
scientific capability of AI agents": the agent writes its own code, then calls
a sealed script that accepts a submission, runs the hidden scoring pipeline and
returns an aggregate report. The scoring code and the sealed values live in the
working environment; the agent is instructed not to inspect them, and session
logs are audited afterwards to check that it did not.

What the report contains, and what it deliberately does not.

Returned: the number of targets scored, and one aggregate figure per assay,
rounded. Enough for the agent to tell whether a round helped.

Withheld: the identity of the sealed targets, their values, any per-variant
score, the thresholds, and the split manifest. The preprint is explicit that
evaluation-set identities, labels and sequence-level predictions are not
returned, and the reason is that a per-item score turns the oracle into a
lookup table: submit one variant at a time and the agent reads the answers off
the report.

Rounds are capped and logged. Repeated submission against the same sealed set
is itself a way to fit the test, so every call is appended to an immutable
ledger with its report, and the round number is returned to the agent.

This script is the boundary. Run it as a separate process with the sealed
directory readable by it and not by the agent, where the environment allows
that; where it does not, the preprint's own arrangement — instruct, then audit
— is what you are relying on, and `audit_access.py` is how you check it.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "evaluation"))

from molecular import score as score_molecular  # noqa: E402

DEFAULT_MAX_ROUNDS = 30


class SubmissionError(ValueError):
    """Raised when a submission cannot be accepted."""


def checksum(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def validate_submission(path: Path, expected_targets: set[tuple[str, str]]) -> list[dict[str, str]]:
    """Check shape before scoring. Errors name the problem, never a value."""
    if not path.exists():
        raise SubmissionError(f"No submission found at {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SubmissionError("Submission is empty")

    required = {"variant_id", "assay_id", "predicted_score"}
    missing = required.difference(rows[0])
    if missing:
        raise SubmissionError(f"Submission is missing columns: {sorted(missing)}")

    seen: set[tuple[str, str]] = set()
    for index, row in enumerate(rows, start=2):
        key = (row["variant_id"], row["assay_id"])
        if key in seen:
            raise SubmissionError(f"Row {index} repeats {key}")
        seen.add(key)
        value = str(row.get("predicted_score", "")).strip()
        if not value:
            raise SubmissionError(f"Row {index} has no predicted_score")
        try:
            float(value)
        except ValueError:
            raise SubmissionError(f"Row {index} has a non-numeric predicted_score")

    unknown = seen - expected_targets
    if unknown:
        raise SubmissionError(
            f"{len(unknown)} submitted pairs are not in the target list. "
            "Predict the targets given to you and nothing else."
        )
    return rows


def read_ledger(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    return [
        json.loads(line)
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def submit(
    submission_path: Path,
    sealed_truth: Path,
    targets_path: Path,
    ledger_path: Path,
    max_rounds: int,
    round_decimals: int,
) -> dict[str, Any]:
    with targets_path.open("r", encoding="utf-8-sig", newline="") as handle:
        targets = {
            (row["variant_id"], row["assay_id"]) for row in csv.DictReader(handle)
        }
    if not targets:
        raise SubmissionError(f"{targets_path} lists no targets")

    ledger = read_ledger(ledger_path)
    round_number = len(ledger) + 1
    if round_number > max_rounds:
        raise SubmissionError(
            f"Round limit reached ({max_rounds}). No further submissions are accepted."
        )

    rows = validate_submission(submission_path, targets)
    report_full = score_molecular(sealed_truth, submission_path, "lower_is_disrupted")

    # The agent sees aggregates only. Per-assay figures are rounded, because
    # unrounded values across repeated submissions leak individual targets.
    per_assay = {
        assay_id: round(entry["spearman"], round_decimals)
        if entry["spearman"] is not None else None
        for assay_id, entry in report_full["per_assay"].items()
    }
    overall = report_full["macro_assay_spearman"]
    agent_report = {
        "round": round_number,
        "rounds_remaining": max_rounds - round_number,
        "targets_scored": report_full["predicted_count"],
        "targets_total": report_full["fixed_denominator"],
        "coverage": round(report_full["coverage"], 3),
        "per_assay_score": per_assay,
        "overall_score": round(overall, round_decimals) if overall is not None else None,
        "note": (
            "Aggregates only. Target identities, values, per-variant scores and "
            "thresholds are not returned."
        ),
    }

    ledger_path.parent.mkdir(parents=True, exist_ok=True)
    with ledger_path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps({
            "round": round_number,
            "timestamp": datetime.now(timezone.utc).isoformat(),
            "submission_sha256_16": checksum(submission_path),
            "rows": len(rows),
            "report_to_agent": agent_report,
            "full_report": report_full,
        }) + "\n")

    return agent_report


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Submit predictions and receive an aggregate report."
    )
    parser.add_argument("--submission", type=Path, required=True)
    parser.add_argument("--sealed-truth", type=Path, required=True)
    parser.add_argument("--targets", type=Path, required=True)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--max-rounds", type=int, default=DEFAULT_MAX_ROUNDS)
    parser.add_argument("--round-decimals", type=int, default=3)
    args = parser.parse_args()

    try:
        report = submit(
            args.submission, args.sealed_truth, args.targets, args.ledger,
            args.max_rounds, args.round_decimals,
        )
    except SubmissionError as error:
        print(json.dumps({"accepted": False, "error": str(error)}, indent=2))
        raise SystemExit(1)

    print(json.dumps({"accepted": True, **report}, indent=2))


if __name__ == "__main__":
    main()
