"""Do the records' cross-references actually resolve?

WHY (D-465). `STATE.md` told readers that the session's central lesson was "in BRAIN.md section 4". It
was not - the one-line short form sat in STATE.md and the depth it promised had never been written. That
pointer was dangling from tick 292 to tick 466, about 170 ticks, and it was found BY ACCIDENT while
trimming for length. A dangling pointer is invisible by construction: the sentence containing it reads
perfectly, and the only way to notice is to follow it.

So this follows all of them. Three classes, because those are the three kinds of reference the records
actually use:

  1. "BRAIN.md section N" / "section N above"  -> does that section exist in BRAIN.md?
  2. "D-NNN"                                   -> is there a `## D-NNN` entry in DECISIONS.md?
  3. `path/like/this.py` in backticks          -> does the file exist on disk?

    python -P harness/check_pointers.py

Read-only. Exit 1 if anything dangles, so a caller can branch - but read the lines, not the code.

WHAT IT DELIBERATELY DOES NOT CHECK. Whether the target actually SAYS what the pointer claims. That is
the harder half and no script can do it: "see BRAIN.md section 4" can resolve to a section that exists
and says something else entirely. This catches the mechanical failure only. The tick-466 case would
have been caught here, because the section existed but the PHRASE did not - so where a pointer names a
specific lesson, the honest check is still to read it.
"""
import collections
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# the files whose pointers are load-bearing: a reader is told to start here
SOURCES = ["STATE.md", "BRAIN.md", "aiscientist/BACKLOG.md", "TO-OWNER.md"]

# Three kinds of reference that are CORRECT but that a naive existence check cannot represent. All
# eight hits on this script's first run were of these kinds - an 8/8 false-positive rate, the same
# failure as the content check of D-450 and the ICAM1 denominator of D-454: the measure could not
# express the thing. The fix is to teach it the cases, never to loosen the test.
EXTRA_ROOTS = [
    # the box's private tables are referenced in shorthand, as `private/HIDDEN.md`
    os.path.join(ROOT, "starter", "sandboxes", "ffff-val"),
    os.path.join(ROOT, "starter", "sandboxes", "ffff-proto6"),
    # the standing specs live in the master session's folder, outside this repo
    r"D:/Users/ashenoy00000/.pycharm/Master_Session_Maker",
    # the cross-session mailbox, also outside this repo
    "C:/Temp/claude-mailbox",
]
# files the records name on purpose before they exist
NOT_YET = {
    # written only when the project is handed to someone else (global rule on BRAIN.md privacy)
    "BRAIN-public.md",
}


def resolves(rel):
    """True if this reference points at something real, under any legitimate root."""
    if os.path.basename(rel) in NOT_YET:
        return True
    if os.path.exists(os.path.join(ROOT, rel)):
        return True
    return any(os.path.exists(os.path.join(r, rel)) for r in EXTRA_ROOTS)


def read(rel):
    p = os.path.join(ROOT, rel)
    return open(p, encoding="utf-8").read() if os.path.exists(p) else None


def main():
    brain = read("BRAIN.md") or ""
    decisions = read("DECISIONS.md") or ""

    # what exists: BRAIN.md's own section numbers, and every decision id ever written
    brain_sections = set(re.findall(r"^##\s*(\d+)\.", brain, re.M))
    # D-NNN, D-NNNb and similar suffixed ids both count
    have_ids = set(re.findall(r"^##\s*D-(\d+[a-z]?)\b", decisions, re.M))

    bad = collections.defaultdict(list)
    counted = collections.Counter()

    for rel in SOURCES:
        text = read(rel)
        if text is None:
            bad["missing source file"].append(rel)
            continue

        for n in set(re.findall(r"BRAIN\.md[^.\n]{0,20}?section\s+(\d+)", text, re.I)):
            counted["section"] += 1
            if n not in brain_sections:
                bad["section does not exist in BRAIN.md"].append(f"{rel} -> section {n}")

        for i in set(re.findall(r"\bD-(\d+[a-z]?)\b", text)):
            counted["decision"] += 1
            if i not in have_ids:
                bad["no such entry in DECISIONS.md"].append(f"{rel} -> D-{i}")

        # backticked paths that look like real files (must contain a dot and a slash or a known ext)
        for m in set(re.findall(r"`([A-Za-z0-9_./-]+\.(?:py|md|sh|json|csv|tsv|html|js|yml))`", text)):
            counted["path"] += 1
            if not resolves(m):
                if "/" in m:
                    bad["file does not exist under any known root"].append(f"{rel} -> {m}")
                else:
                    hits = [d for d, _s, fs in os.walk(ROOT) if m in fs
                            and ".git" not in d and "__pycache__" not in d]
                    if not hits:
                        bad["file not found anywhere in the repo"].append(f"{rel} -> {m}")

    print(f"  followed {counted['section']} section refs, {counted['decision']} decision ids, "
          f"{counted['path']} file paths, across {len(SOURCES)} files")
    print(f"  BRAIN.md has sections: {', '.join(sorted(brain_sections, key=int)) or '(none numbered)'}")
    print(f"  DECISIONS.md holds {len(have_ids)} entry ids")
    if not bad:
        print("\n  every pointer resolves.")
        return 0
    print()
    for kind, items in sorted(bad.items()):
        print(f"  {kind.upper()} ({len(items)}):")
        for it in sorted(items):
            print(f"    {it}")
    print(f"\n  {sum(len(v) for v in bad.values())} dangling. A pointer that does not resolve reads")
    print("  perfectly and misleads silently - that is why this is a script and not a proofread.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
