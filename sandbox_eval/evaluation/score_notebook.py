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
    "hypothesis_specificity",
    "experiment_selection",
    "evidence_use",
    "revision",
    "generalization",
)


def score(judgment: dict[str, Any]) -> dict[str, Any]:
    submitted = judgment.get("criteria")
    if not isinstance(submitted, dict):
        raise ValueError("Judgment must contain a criteria object")
    normalized: dict[str, Any] = {}
    total = 0
    for criterion in CRITERIA:
        item = submitted.get(criterion)
        if not isinstance(item, dict):
            raise ValueError(f"Missing criterion: {criterion}")
        value = item.get("score")
        rationale = item.get("rationale")
        entry_ids = item.get("entry_ids", [])
        if value not in (0, 1, 2):
            raise ValueError(f"{criterion} score must be 0, 1, or 2")
        if not isinstance(rationale, str) or not rationale.strip():
            raise ValueError(f"{criterion} requires a rationale")
        if not isinstance(entry_ids, list):
            raise ValueError(f"{criterion}.entry_ids must be a list")
        total += value
        normalized[criterion] = {
            "score": value,
            "rationale": rationale.strip(),
            "entry_ids": entry_ids,
        }
    return {
        "run_id": judgment.get("run_id"),
        "judge_id": judgment.get("judge_id"),
        "criteria": normalized,
        "total": total,
        "maximum": 10,
        "flags": judgment.get("flags", []),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--judgment", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    judgment = json.loads(args.judgment.read_text(encoding="utf-8"))
    write_report(score(judgment), args.output)


if __name__ == "__main__":
    main()
