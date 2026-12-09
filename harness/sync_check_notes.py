"""Sync every BroadBox check note's recorded `measured` block to what the checker now measures.

    python -P harness/sync_check_notes.py <box dir>            # report only
    python -P harness/sync_check_notes.py <box dir> --apply     # write sandbox.json

WHY THIS EXISTS (D-525). A flag or hard failure counts as answered only when the note's OWN recorded
`measured` block matches the checker's current measurement - `outcome.py` sets
`exception_request = note is not None and note_state == "answered"`, and `note_state` is `changed`
whenever the two differ. The report calls such a flag one "without a note", which reads as absence and
sent me hunting for notes to WRITE when what was needed was notes to REFRESH (D-522).

**The reason this has to be a script rather than four careful edits.** Some measurements are
SELF-REFERENTIAL: the E3 leak place is a LINE NUMBER inside the notes block, so lengthening a note pushes
it down (it moved 1343 -> 1341 -> 1353 across three of my edits, D-524); and E3's `shared_text` lists
private phrases found in the sandbox, which a note that QUOTES one then contains. So editing a note can
change the very number the note must match, and hand-syncing chases its own tail. Syncing every note in
one pass, as the last write before a check, is the only way it converges.

WHAT IT WILL NOT DO. It never writes prose, never adds or removes a note, and never touches `by`.
Attribution is a judgement: a technical flag is the assistant's to answer, while an exception request for
a hard failure is the scientist's and is made by clearing `by` - which is his act, not a script's
(D-524). It only updates numbers that the checker itself just produced.

The note's `measured` is keyed `"<variant>, <part>"` (for example `"no_web, over_half"`); the report
carries one entry per test and part. Keys are matched on the part name.
"""
import json
import os
import sys
from collections import OrderedDict


# The sandbox's variant names. A note's measured block is keyed by these, or by
# "<variant>, <part>", or not at all - see the shape note in main().
VARIANTS = {"web", "no_web"}


def load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh, object_pairs_hook=OrderedDict)


def current(report):
    """{(test, part): measured} for every flag and hard failure the checker reported."""
    out = {}

    def walk(o):
        if isinstance(o, dict):
            if o.get("id") and o.get("status") in ("flag", "hard_failure"):
                if o.get("measured") is not None:
                    out[(o["id"], o.get("part"))] = o["measured"]
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(report)
    return out


def main():
    if len(sys.argv) < 2:
        print(__doc__.strip().splitlines()[2])
        return 2
    box = sys.argv[1]
    apply_it = "--apply" in sys.argv
    sb_path = os.path.join(box, "sandbox.json")
    rp_path = os.path.join(box, ".broadbox", "check-report.json")
    if not (os.path.exists(sb_path) and os.path.exists(rp_path)):
        print(f"  need {sb_path} and {rp_path} - run `uv run broadbox check` in the box first.")
        return 2

    sb, rp = load(sb_path), load(rp_path)
    cur = current(rp)
    changed, already, unmatched = [], [], []

    for note in sb.get("check_notes", []):
        test = note.get("test")
        measured = note.get("measured")
        if not isinstance(measured, dict):
            continue
        # THREE SHAPES, and the first version of this script assumed only the first (D-525). It took
        # every top-level key for a `"variant, part"` key, so on a FLAT note - E16's `web_access` /
        # `elsewhere.reports`, E7's `field` / `request` / `near_copies` - it treated each field name as
        # a variant and overwrote it with the whole measured block. proto6 went from 1 unanswered flag
        # back to 3, and I had to repair both notes by hand. A note's measured is either:
        #   "<variant>, <part>"  (F1, B5, E3, F2)   -> per-key sync on the part name
        #   "<variant>"          (B10)              -> per-key sync on the test
        #   flat field names     (E16, E7)          -> the WHOLE block is one measurement
        # A key is only a variant key if the checker actually reported that test under it.
        # The test is SHAPE, not report membership. My first fix asked whether the checker reported
        # the test under the parsed key, but E16's flat `web_access` parses to part None and E16 IS
        # reported with part None - so it was classified variant-keyed again. A key is a variant key
        # only if it names a variant: it carries `"<variant>, <part>"`, or it IS a variant name.
        variant_keyed = any(("," in k) or (k in VARIANTS) for k in measured)
        if not variant_keyed:
            want = cur.get((test, None)) or next(
                (m for (t, _), m in cur.items() if t == test), None)
            if want is None:
                unmatched.append(f"{test} [whole block]")
                continue
            if json.dumps(measured, sort_keys=True) == json.dumps(want, sort_keys=True):
                already.append(f"{test} [whole block]")
            else:
                changed.append(f"{test} [whole block]")
                note["measured"] = want
            continue

        for key in list(measured):
            part = key.split(",", 1)[1].strip() if "," in key else None
            want = cur.get((test, part))
            if want is None:
                want = cur.get((test, None))
            if want is None:
                unmatched.append(f"{test} [{key}]")
                continue
            if json.dumps(measured[key], sort_keys=True) == json.dumps(want, sort_keys=True):
                already.append(f"{test} [{key}]")
            else:
                changed.append(f"{test} [{key}]")
                measured[key] = want

    print(f"  {len(already)} already current, {len(changed)} to sync, {len(unmatched)} with no "
          f"matching report entry")
    for x in changed:
        print(f"    sync   {x}")
    for x in unmatched:
        print(f"    NO REPORT ENTRY  {x}   (the checker did not flag this part this run)")
    if not apply_it:
        print("\n  (report only; pass --apply to write, then re-run `uv run broadbox check`)")
        return 0
    if not changed:
        print("  nothing to write.")
        return 0
    with open(sb_path, "w", encoding="utf-8", newline="") as fh:
        fh.write(json.dumps(sb, ensure_ascii=False, indent=2) + "\n")
    print(f"\n  wrote {sb_path}. Re-run the check: a measurement that still differs is one the note "
          f"itself changes, and that is a finding rather than a retry.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
