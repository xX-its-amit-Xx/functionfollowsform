"""Is a retracted claim sitting LIVE in the records that drive the work, or in a box we ship?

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

So this distinguishes a live claim from a quoted dead one:

  A hit is DEAD (fine) when the markdown list item containing it begins `- [x]` or `- [~]`,
  or when a `RETRACTED` / `was wrong` / `corrected` / `reversed` / `backwards` marker appears in that
  block before the hit.
  A hit anywhere else is LIVE, and gets flagged.

    python -P harness/check_retracted_in_records.py

Read-only. Exit 1 if any live hit is found.

================================================================================================
REBUILT AT D-509 (tick 540), after proving the previous version could not see the thing it exists
to catch. Two defects, both measured rather than suspected:

**1. IT MATCHED ONE LINE AT A TIME.** The old test was `if phrase not in line`. These records and the
boxes' `instructions.md` are HARD-WRAPPED prose, so any sentinel longer than a few words straddles a
line break and was invisible. This is not hypothetical: at `HEAD~16` the D-501 sentinel *"two of them
carry independent functional-assay data you can buy"* was present in the committed validation-box
instructions - a claim retracted as FALSE and shipped in a box other people are evaluated on - and a
literal match found NOTHING while a whitespace-normalised match found it. **Every "0 LIVE" this guard
has ever printed was weaker evidence than it read as.** Matching now happens on a block whose
whitespace has been collapsed, so a line break cannot hide a phrase.

**2. IT COULD NOT SEE THE BOXES AT ALL.** Neither this script nor the shell guard scanned
`starter/sandboxes/*/instructions.md`, `SPECIFICATION.md` or their committed mirrors - the one artifact
other people are evaluated on, and exactly where a wrong claim of mine lived for ten ticks (D-508).
Those files are now covered.

**AND THE REASON COVERING THEM NEEDED A SCOPE COLUMN, which is the design problem D-470 flagged.**
Extending coverage naively produces four immediate hits, in `ffff-proto5` and `ffff-proto6` and their
mirrors, all of the D-501 sentinel. Those are NOT errors. D-501's row retracts that sentence *for the
validation box's genes* - EEF2, NF1 and FBXO42 carry no assay rows - whereas the test boxes are scored
on BRCA1 and HNRNPU, which the assay menu does hold. (Whether the sentence is true there is not
something this script, or I, have verified; what is established is that D-501's row scopes the
retraction to the validation box.) A guard that cried wolf four times on every run would train its
author to ignore it, which is how D-328 happened. So a sentinel row may carry an optional fourth
column `SCOPE:<substring>`, and is then checked only against paths containing that substring.

WHAT IT STILL CANNOT DO, stated because "0 live hits" must not be read as more than it is: it cannot
tell whether a sentence is a retracted claim unless that wording is in `RETRACTED-CLAIMS.tsv`, and it
cannot judge a PARAPHRASE - whitespace is now normalised, but a reworded claim still passes. Nor can it
catch a retracted NUMBER that appears without its surrounding phrase: D-508's `1251`/`1482` sit
legitimately in `uniprot_features.json` as canonical coordinates, and only the prose CLAIM that they
are screen numbering was wrong, which no substring can distinguish. The sentinel file is
hand-maintained, so this guard's coverage is exactly as good as that list - which is why the OTHER half
of the sync guard (flagging retractions in DECISIONS.md that have no sentinel at all) is the part that
keeps the list honest.
"""
import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TSV = os.path.join(ROOT, "aiscientist", "RETRACTED-CLAIMS.tsv")

# The records that direct work, as opposed to the published artifacts the shell guard already covers.
RECORDS = ["STATE.md", "BRAIN.md", os.path.join("aiscientist", "BACKLOG.md")]

# THE PUBLISHED PAGES JOIN THE SAME CHECK AT D-545, and the reason is a warning I had been reading
# past. `sync.sh` carried its OWN page check: a flattened grep for each sentinel over
# dashboard/public/*.html with no notion of a retraction marker. Panel 08 IS the correction archive -
# quoting withdrawn claims is its whole purpose - so that check printed "RETRACTED CLAIM REPUBLISHED"
# on EVERY run, and I stopped seeing it. A guard that fires on correct content trains its reader to
# ignore it, which is D-328 exactly. One guard with block-level marker awareness beats two with
# different rules.
PAGES = [os.path.join("dashboard", "public", "slider.html"),
         os.path.join("dashboard", "public", "terms.html"),
         os.path.join("dashboard", "public", "index.html")]

# THE SKILLS JOIN AT D-546, because a whole directory of live contracts was outside every check and
# the triage walked straight into the consequence: eight skill files still asserted "ffff-val does not
# exist yet" - a present-tense claim about the box this project is scored on, true when written and
# stale for 450 ticks. A skill is read to be ACTED ON, so a false present-tense statement in one is
# worse than the same sentence in a tick report.
# NOT the `.txt` captures in that directory: `evo_coupling_TEST.txt` says in its own first lines that
# it is a transcript of tests as they ran, with a capture timestamp. A dated log is not edited after
# the fact (the rule this project applies to its own tick reports), so it is left as written and named
# in D-546 instead. Same for the dated analysis outputs under `aiscientist/track1-firstprinciples/`.
SKILL_GLOBS = [os.path.join("aiscientist", "skills", "*.md"),
               os.path.join("aiscientist", "skills", "*.py"),
               os.path.join("aiscientist", "skills", "*.json")]

# The boxes themselves (D-509). A record that misdirects work is bad; a box that states a retracted
# claim is worse, because it is what other people are evaluated against.
BOX_GLOBS = [
    os.path.join("starter", "sandboxes", "*", "instructions.md"),
    os.path.join("starter", "sandboxes", "*", "SPECIFICATION.md"),
    os.path.join("sandboxes", "*", "instructions.md"),
    os.path.join("sandboxes", "*", "SPECIFICATION.md"),
]

DEAD_ITEM = re.compile(r"^\s*-\s*\[[x~]\]", re.I)
# The marker list must match the vocabulary THIS PROJECT ACTUALLY WRITES, or the guard cries wolf and
# trains its author to ignore it. D-470 filed "a RETRACTED: marker" as the default; the records then
# said WITHDRAWN everywhere, and at tick 490 the guard flagged three correctly-marked dead claims as
# live. Adding the words in use is the fix. Narrowing what counts as dead would not be: that would let
# a live claim pass by accident, which is the failure this guard exists to prevent.
DEAD_MARK = re.compile(
    r"\bRETRACTED\b|\bWITHDRAWN\b|\bwithdrew\b|\bdo not revive\b|\bwas wrong\b|\bcorrected\b"
    r"|\breversed\b|\bbackwards\b|\bERRATUM\b", re.I)


def flat(s):
    """Collapse every run of whitespace to one space. The whole point of D-509."""
    return re.sub(r"\s+", " ", s)


def sentinels():
    """(decision_id, phrase, scope) from the hand-maintained sentinel file.

    An optional fourth column `SCOPE:<substring>` limits a sentinel to paths containing <substring>."""
    out = []
    if not os.path.exists(TSV):
        return out
    for line in open(TSV, encoding="utf-8"):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[0].strip() and parts[1].strip():
            scope = None
            for p in parts[2:]:
                m = re.match(r"\s*SCOPE:(\S+)", p)
                if m:
                    scope = m.group(1)
            out.append((parts[0].strip(), parts[1].strip(), scope))
    return out


def blocks(lines):
    """Split into (start_index, [lines]) blocks: a markdown list item, or a blank-line paragraph.

    Matching happens per block rather than per line so a hard wrap cannot hide a phrase, while the
    block still carries the checkbox and marker context that tells live from dead."""
    out, cur, start = [], [], 0
    for i, line in enumerate(lines):
        starts_item = re.match(r"^\s*-\s", line) is not None
        if (starts_item or not line.strip()) and cur:
            out.append((start, cur))
            cur, start = [], i
        if not line.strip():
            cur = []
            start = i + 1
            continue
        if not cur:
            start = i
        cur.append(line)
    if cur:
        out.append((start, cur))
    return out


def html_blocks(text):
    """(line number, [text]) per paragraph, for the published pages.

    The markdown splitter keys on blank lines, which a built page does not use the same way - a whole
    panel can be one line. A paragraph is the right block here because it is the unit a reader takes
    in and the unit a quote gets lifted from, so a retraction marker counts only when it sits in the
    SAME paragraph as the claim.
    """
    out = []
    for m in re.finditer(r"<p\b[^>]*>(.*?)</p>", text, re.S):
        out.append((text[:m.start()].count("\n") + 1, [m.group(1)]))
    return out


def targets():
    files = [r for r in RECORDS + PAGES if os.path.exists(os.path.join(ROOT, r))]
    for g in SKILL_GLOBS:
        for p in sorted(glob.glob(os.path.join(ROOT, g))):
            files.append(os.path.relpath(p, ROOT))
    for g in BOX_GLOBS:
        for p in sorted(glob.glob(os.path.join(ROOT, g))):
            files.append(os.path.relpath(p, ROOT))
    return files


def main():
    pairs = sentinels()
    if not pairs:
        print("  no sentinels in RETRACTED-CLAIMS.tsv - nothing to check.")
        return 0
    files = targets()

    live, dead, skipped = [], 0, 0
    for rel in files:
        text = open(os.path.join(ROOT, rel), encoding="utf-8").read()
        units = html_blocks(text) if rel.endswith(".html") else blocks(text.split("\n"))
        for start, blk in units:
            hay = flat(" ".join(blk))
            for did, phrase, scope in pairs:
                if scope and scope not in rel.replace("\\", "/"):
                    continue
                if flat(phrase) not in hay:
                    continue
                if DEAD_ITEM.match(blk[0]) or DEAD_MARK.search(hay):
                    dead += 1
                else:
                    live.append((rel, start + 1, did, phrase))
    for did, phrase, scope in pairs:
        if scope:
            skipped += 1

    npages = len([f for f in files if f.endswith(".html")])
    nskills = len([f for f in files if f.replace("\\", "/").startswith("aiscientist/skills/")])
    nboxes = len(files) - len(RECORDS) - npages - nskills
    print(f"  {len(pairs)} sentinels x {len(files)} files ({len(RECORDS)} records + {npages} "
          f"published pages + {nskills} skill contracts + {nboxes} box files): {len(live)} LIVE, "
          f"{dead} quoted inside a closed or marked-retracted block")
    if skipped:
        print(f"    {skipped} sentinel(s) carry a SCOPE and were checked only against their own box")
    if not live:
        print("  no retracted claim is stated as live in the records or in any box.")
        return 0
    print()
    for rel, ln, did, phrase in live:
        print(f"  RETRACTED CLAIM STATED AS LIVE  {rel}:{ln}  ({did})")
        print(f"    \"{phrase[:100]}\"")
    print(f"\n  {len(live)} live. A retracted claim on the dashboard misinforms a reader; one in the")
    print("  records misdirects work; one in a BOX is what other people are evaluated against.")
    print("  Mark the item [x], add a RETRACTED marker before the quote, or fix the box.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
