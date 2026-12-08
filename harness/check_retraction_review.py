"""Has every retraction in DECISIONS.md been reviewed for a sentinel?

WHY THIS IS A STANDALONE SCRIPT (D-472). This logic already existed - inside `sync.sh`. It is the half
of the retracted-claim machinery that keeps `aiscientist/RETRACTED-CLAIMS.tsv` honest: the sentinel list
is hand-maintained, so something has to notice when a correction lands in the archive and no sentinel
follows it.

It never fired, for a structural reason. `sync.sh` runs only on a deploy, and D: has been full since
2026-12-06, so it had not run for 226 ticks. Its watermark still read D-327 while the archive had
reached D-471 - 144 decisions unreviewed - and in that gap the list went under-specified unnoticed: at
tick 471 a retracted claim sat LIVE in the backlog for 147 ticks, and at tick 472 the sentinel that
should have caught it turned out not to match its wording.

So: a guard that can only run when a deploy succeeds is not a guard against anything that blocks
deploys. This runs every tick, like `check_live_matches_repo.py` and `check_retracted_in_records.py`.

TWO CHECKS, and the second is the one whose absence caused the failure:

  1. Correction-flavoured entries past the watermark with no sentinel and no exemption.
  2. WHETHER THE WATERMARK ITSELF IS STALE. The old guard asked "anything unreviewed past the
     watermark?" and nothing asked "is the watermark anywhere near the present?" A watermark 144
     decisions behind answers check 1 cheerfully while reviewing nothing, which is exactly what
     happened. Staleness is reported as a number, so it cannot be quietly true.

    python -P harness/check_retraction_review.py

Read-only. Exit 1 if anything is unreviewed or the watermark is stale beyond the threshold.

WHAT IT CANNOT DO. It matches HEADINGS by keyword, so a correction whose heading avoids every keyword
is invisible to it, and it cannot tell whether a sentinel's wording actually covers the claim - the
failure of tick 472, where "stated labelling rule is wrong" did not match "the box's own prose is the
one that is wrong". It flags work to be done by hand; it does not do that work.
"""
import io
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TSV = os.path.join(ROOT, "aiscientist", "RETRACTED-CLAIMS.tsv")
DEC = os.path.join(ROOT, "DECISIONS.md")
# how far behind the newest decision the watermark may sit before it is called stale. 25 is about a
# day's ticks in this project: far enough not to nag, near enough that 144 could never happen again.
STALE_AFTER = 25
KEYWORDS = re.compile(
    r"retract|corrected|overstated|was wrong|backwards|too strong|wrong by|withdrew|withdrawn|"
    r"deflat|misstated|reversed", re.I)


def main():
    if not (os.path.exists(TSV) and os.path.exists(DEC)):
        print("  RETRACTED-CLAIMS.tsv or DECISIONS.md missing - nothing to check.")
        return 0
    tsv = io.open(TSV, encoding="utf-8").read()
    m = re.search(r"REVIEWED-THROUGH.D-(\d+)", tsv)
    if not m:
        print("  no REVIEWED-THROUGH watermark in RETRACTED-CLAIMS.tsv - add one.")
        return 1
    wm = int(m.group(1))
    # a decision is "reviewed" if it has a sentinel row OR an exemption, commented or not
    covered = set(re.findall(r"^(?:#\s*)?(?:EXEMPT\t)?D-(\d+[a-z]?)\t", tsv, re.M))

    dec = io.open(DEC, encoding="utf-8").read()
    heads = re.findall(r"^## D-(\d+[a-z]?) \([^)]*\): (.+)$", dec, re.M)
    numeric = [int(i) for i, _h in heads if re.match(r"^\d+$", i)]
    newest = max(numeric) if numeric else 0

    unreviewed = [(i, h) for i, h in heads
                  if re.match(r"^\d+$", i) and int(i) > wm
                  and KEYWORDS.search(h) and i not in covered]

    behind = newest - wm
    print(f"  watermark REVIEWED-THROUGH D-{wm}; newest entry D-{newest}; "
          f"{len(covered)} ids carry a sentinel or exemption")
    bad = 0

    # check 2 first: a stale watermark makes check 1 meaningless, so it is the louder failure
    if behind > STALE_AFTER:
        print(f"  WATERMARK IS STALE: {behind} decisions behind the newest (threshold {STALE_AFTER}).")
        print(f"    Triage D-{wm+1}..D-{newest} for retractions, add a sentinel or an EXEMPT row for")
        print("    each, then advance the watermark. A watermark far behind answers the check below")
        print("    cheerfully while reviewing nothing - that is how 144 decisions went unreviewed.")
        bad += 1
    else:
        print(f"  watermark is {behind} decisions behind - within the {STALE_AFTER} threshold.")

    if unreviewed:
        print(f"  {len(unreviewed)} CORRECTION-FLAVOURED ENTRIES PAST THE WATERMARK WITH NO ROW:")
        for i, h in unreviewed:
            print(f"    D-{i}  {' '.join(h.split())[:110]}")
        print("    Each needs a sentinel (the retracted wording) or an EXEMPT row saying why not.")
        bad += len(unreviewed)
    else:
        print("  no unreviewed correction-flavoured entries past the watermark.")

    if bad:
        print("\n  A hand-maintained sentinel list only stays honest if something counts what is")
        print("  missing from it. This script is that something, and it must not depend on a deploy.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
