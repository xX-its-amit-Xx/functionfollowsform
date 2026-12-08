"""Is a retracted claim sitting LIVE in the records that drive the work?

WHY (D-470). `sync.sh`'s retracted-claim guard greps `dashboard/public/*.html` and nothing else. At tick
471 `aiscientist/BACKLOG.md` was found carrying *"the box's own prose is the one that is wrong"* - the
exact framing D-324 reversed - as a LIVE open item, 147 ticks after the archive had corrected it. A
retracted claim on the dashboard misinforms a reader; one in the backlog MISDIRECTS WORK, which is
worse, and nothing was watching for it.

THE HARD PART, AND WHY THIS IS NOT A WIDER GLOB. The records must be able to QUOTE a retracted claim -
that is how a correction records what was once believed, and erasing it would hide that it was believed
at all. So a guard that simply greps the records fires on the correction itself. This project has
already shipped that bug once (D-328: a sentinel that fired on the fix), and `RETRACTED-CLAIMS.tsv`'s
own header warns about it.

So this distinguishes a live claim from a quoted dead one, by the rule recorded as my default in
BACKLOG.md:

  A hit is DEAD (fine) when the markdown list item containing it begins `- [x]` or `- [~]`,
  or when a `RETRACTED` / `was wrong` / `corrected` / `reversed` / `backwards` marker appears in that
  item before the hit.
  A hit anywhere else is LIVE, and gets flagged.

    python -P harness/check_retracted_in_records.py

Read-only. Exit 1 if any live hit is found.

WHAT IT CANNOT DO, stated because "0 live hits" must not be read as more than it is: it cannot tell
whether a sentence is a retracted claim unless that exact wording is in RETRACTED-CLAIMS.tsv, and it
cannot judge a paraphrase. The sentinel file is a hand-maintained list, so this guard's coverage is
exactly as good as that list - which is why the OTHER half of the sync guard (flagging retractions in
DECISIONS.md that have no sentinel at all) is the part that keeps the list honest.
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TSV = os.path.join(ROOT, "aiscientist", "RETRACTED-CLAIMS.tsv")
# the records that direct work, as opposed to the published artifacts the shell guard already covers
RECORDS = ["STATE.md", "BRAIN.md", os.path.join("aiscientist", "BACKLOG.md")]

DEAD_ITEM = re.compile(r"^\s*-\s*\[[x~]\]", re.I)
# The marker list must match the vocabulary THIS PROJECT ACTUALLY WRITES, or the guard cries wolf and
# trains its author to ignore it. D-470 filed "a RETRACTED: marker" as the default; the records then
# said WITHDRAWN everywhere, and at tick 490 the guard flagged three correctly-marked dead claims as
# live. Adding the words in use is the fix. Narrowing what counts as dead would not be: that would let
# a live claim pass by accident, which is the failure this guard exists to prevent.
DEAD_MARK = re.compile(
    r"\bRETRACTED\b|\bWITHDRAWN\b|\bwithdrew\b|\bdo not revive\b|\bwas wrong\b|\bcorrected\b"
    r"|\breversed\b|\bbackwards\b", re.I)


def sentinels():
    """(decision_id, phrase) pairs from the hand-maintained sentinel file."""
    out = []
    if not os.path.exists(TSV):
        return out
    for line in open(TSV, encoding="utf-8"):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[0].strip() and parts[1].strip():
            out.append((parts[0].strip(), parts[1].strip()))
    return out


def item_block(lines, i):
    """The markdown list item containing line i: walk back to its `- ` bullet, forward to the next."""
    start = i
    while start > 0 and not re.match(r"^\s*-\s", lines[start]):
        if not lines[start].strip():      # a blank line ends an item
            start += 1
            break
        start -= 1
    end = i + 1
    while end < len(lines) and not re.match(r"^\s*-\s", lines[end]) and lines[end].strip():
        end += 1
    return start, end


def main():
    pairs = sentinels()
    if not pairs:
        print("  no sentinels in RETRACTED-CLAIMS.tsv - nothing to check.")
        return 0

    live, dead = [], 0
    for rel in RECORDS:
        path = os.path.join(ROOT, rel)
        if not os.path.exists(path):
            continue
        lines = open(path, encoding="utf-8").read().split("\n")
        for i, line in enumerate(lines):
            for did, phrase in pairs:
                if phrase not in line:
                    continue
                s, e = item_block(lines, i)
                head = lines[s] if s < len(lines) else ""
                before = " ".join(lines[s:i + 1])
                if DEAD_ITEM.match(head) or DEAD_MARK.search(before):
                    dead += 1
                else:
                    live.append((rel, i + 1, did, phrase))

    print(f"  {len(pairs)} sentinels x {len(RECORDS)} record files: "
          f"{len(live)} LIVE, {dead} quoted inside a closed or marked-retracted item")
    if not live:
        print("  no retracted claim is stated as live in the records.")
        return 0
    print()
    for rel, ln, did, phrase in live:
        print(f"  RETRACTED CLAIM STATED AS LIVE  {rel}:{ln}  ({did})")
        print(f"    \"{phrase[:100]}\"")
    print(f"\n  {len(live)} live. A retracted claim on the dashboard misinforms a reader; one here")
    print("  misdirects work. Mark the item [x], or add a RETRACTED marker before the quote.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
