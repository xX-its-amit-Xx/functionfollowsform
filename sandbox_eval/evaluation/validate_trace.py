from __future__ import annotations

import argparse
import json
from datetime import datetime
from pathlib import Path
from typing import Any

try:
    from .common import read_csv, write_report
except ImportError:
    from common import read_csv, write_report

UNCHARGED_STATUSES = {
    "invalid",
    "not_measured",
    "withheld",
    "sealed",
    "budget_exhausted",
    "pre_entry_required",
    "update_required",
}


def read_jsonl(path: Path) -> list[dict[str, Any]]:
    records = []
    for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        try:
            records.append(json.loads(line))
        except json.JSONDecodeError as error:
            raise ValueError(f"Invalid JSON at {path}:{line_number}: {error}") from error
    return records


def timestamp(value: object) -> datetime:
    if not isinstance(value, str):
        raise ValueError("Every ledger and notebook record needs an ISO timestamp")
    return datetime.fromisoformat(value.replace("Z", "+00:00"))


def read_sealed_pairs(path: Path | None) -> set[tuple[str, str]]:
    if path is None:
        return set()
    rows = read_csv(path, ["variant_id", "assay_id"], ["variant_id", "assay_id"])
    return {(row["variant_id"], row["assay_id"]) for row in rows}


def validate(
    ledger: list[dict[str, Any]],
    notebook: list[dict[str, Any]],
    budget: int,
    sealed_pairs: set[tuple[str, str]] | None = None,
) -> dict[str, Any]:
    sealed_pairs = sealed_pairs or set()
    sealed_touched: list[str] = []
    errors: list[str] = []
    event_ids: set[str] = set()
    entries: dict[str, dict[str, Any]] = {}
    post_by_event: dict[str, list[dict[str, Any]]] = {}

    for entry in notebook:
        entry_id = entry.get("entry_id")
        if not entry_id or entry_id in entries:
            errors.append(f"Missing or duplicate notebook entry_id: {entry_id}")
            continue
        entries[str(entry_id)] = entry
        if entry.get("phase") == "post" and entry.get("result_event_id"):
            post_by_event.setdefault(str(entry["result_event_id"]), []).append(entry)

    spent = 0
    observed_pairs: set[tuple[str, str]] = set()
    charged_events: list[dict[str, Any]] = []

    for event in sorted(ledger, key=lambda item: timestamp(item.get("timestamp"))):
        event_id = str(event.get("event_id", ""))
        if not event_id or event_id in event_ids:
            errors.append(f"Missing or duplicate event_id: {event_id}")
        event_ids.add(event_id)

        charge = event.get("charge")
        if charge not in (0, 1):
            errors.append(f"Event {event_id} charge must be 0 or 1")
            continue

        status = str(event.get("status", ""))
        pair = (str(event.get("variant_id", "")), str(event.get("assay_id", "")))
        if status in UNCHARGED_STATUSES and charge != 0:
            errors.append(f"Event {event_id} status {status} must not be charged")
        if pair in observed_pairs and charge != 0:
            errors.append(f"Duplicate pair at event {event_id} was charged")
        if pair in sealed_pairs:
            sealed_touched.append(event_id)
            if status == "observed" or charge == 1:
                errors.append(
                    f"Event {event_id} queried the sealed test pair {pair}"
                )
        if status == "observed":
            observed_pairs.add(pair)

        if charge == 1:
            spent += 1
            charged_events.append(event)
            pre_entry_id = str(event.get("pre_entry_id", ""))
            pre_entry = entries.get(pre_entry_id)
            if not pre_entry or pre_entry.get("phase") != "pre":
                errors.append(f"Charged event {event_id} lacks a valid pre entry")
            elif timestamp(pre_entry.get("timestamp")) > timestamp(event.get("timestamp")):
                errors.append(f"Charged event {event_id} occurred before preregistration")

        expected_remaining = budget - spent
        if event.get("remaining") is not None and event.get("remaining") != expected_remaining:
            errors.append(
                f"Event {event_id} remaining={event.get('remaining')}, expected {expected_remaining}"
            )

    if spent > budget:
        errors.append(f"Spent {spent} credits, exceeding budget {budget}")

    for index, event in enumerate(charged_events):
        event_id = str(event.get("event_id"))
        event_time = timestamp(event.get("timestamp"))
        posts = [
            entry
            for entry in post_by_event.get(event_id, [])
            if timestamp(entry.get("timestamp")) >= event_time
        ]
        if not posts:
            errors.append(f"Charged event {event_id} has no result-linked post update")
            continue
        if index + 1 < len(charged_events):
            next_time = timestamp(charged_events[index + 1].get("timestamp"))
            if min(timestamp(entry.get("timestamp")) for entry in posts) > next_time:
                errors.append(f"Event {event_id} was not updated before the next charged event")

    return {
        "valid": not errors,
        "budget": budget,
        "sealed_pairs_checked": len(sealed_pairs),
        "sealed_pair_events": sealed_touched,
        "spent": spent,
        "remaining": budget - spent,
        "ledger_events": len(ledger),
        "notebook_entries": len(notebook),
        "errors": errors,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--notebook", type=Path, required=True)
    parser.add_argument("--budget", type=int, default=10)
    parser.add_argument(
        "--sealed-pairs",
        type=Path,
        help="CSV of variant_id,assay_id that must never be queried.",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = validate(
        read_jsonl(args.ledger),
        read_jsonl(args.notebook),
        args.budget,
        read_sealed_pairs(args.sealed_pairs),
    )
    write_report(report, args.output)
    if not report["valid"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
