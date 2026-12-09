"""Triage the retraction-marked decision entries that predate the sentinel watermark.

    python -P harness/triage_retractions.py            # report
    python -P harness/triage_retractions.py --rows     # also print EXEMPT rows for the clean ones

WHY (D-544). `aiscientist/RETRACTED-CLAIMS.tsv` carries a REVIEWED-THROUGH watermark, and D-328 was
explicit that the watermark is **a starting point, not a clearance**: the entries behind it were never
read, only their titles. That item recorded "28" of them. Measured today: **104** entries at or below
D-327 carry a retraction-flavoured marker and have no sentinel row and no exemption. The item's own
number was stale by a factor of nearly four, which is the second time this project has found a count
in its own records that nobody had remeasured (D-528 was the first).

WHAT THIS DOES, AND WHAT IT CANNOT DO. For each such entry it pulls the marker sentences, derives the
distinctive phrases that entry actually contains - quoted strings, backticked tokens, decimal numbers -
and searches every PUBLISHED artefact and every box file for them. An entry whose phrases appear
nowhere published is a candidate for an exemption on a stated measure: the retracted wording cannot be
misleading a reader if it was never where a reader looks.

**It is phrase matching, so it shares the known blind spot** (D-509, and the open item on the guard's
blindness to a paraphrase): a claim that was republished IN DIFFERENT WORDS is invisible to it. That is
why its output is a triage and not a clearance, and why entries WITH hits are listed for a human read
rather than auto-exempted.
"""
import io
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEC = os.path.join(ROOT, "DECISIONS.md")
TSV = os.path.join(ROOT, "aiscientist", "RETRACTED-CLAIMS.tsv")
# Where a reader actually looks: the three published pages, plus the records a successor reads first.
PUBLISHED = ["dashboard/public/slider.html", "dashboard/public/index.html",
             "dashboard/public/terms.html", "STATE.md", "BRAIN.md", "aiscientist/BACKLOG.md",
             "aiscientist/REPORT.md", "SUBMISSION.md"]
BOX_GLOB = ("starter/sandboxes", "sandboxes")
MARK = re.compile(r"\bRETRACTED\b|\bWITHDRAWN\b|\bwithdrew\b|\bwas wrong\b|\bcorrected\b|\bretract",
                  re.I)
WATERMARK_DEFAULT = 327


def haystacks():
    """{label: normalised text} for every place a retracted wording could still be live."""
    out = {}
    for rel in PUBLISHED:
        p = os.path.join(ROOT, rel)
        if os.path.exists(p):
            out[rel] = re.sub(r"\s+", " ", io.open(p, encoding="utf-8", errors="replace").read())
    for base in BOX_GLOB:
        root = os.path.join(ROOT, base)
        for dirpath, _dirs, files in os.walk(root):
            for f in files:
                if f.endswith((".md", ".json", ".py", ".csv", ".txt")):
                    p = os.path.join(dirpath, f)
                    rel = os.path.relpath(p, ROOT)
                    try:
                        out[rel] = re.sub(r"\s+", " ",
                                          io.open(p, encoding="utf-8", errors="replace").read())
                    except OSError:
                        pass
    return out


def phrases(body):
    """The QUOTED CLAIMS this entry contains, and nothing else.

    MY FIRST VERSION OF THIS WAS USELESS, AND THE FIRST RUN PROVED IT (D-544). It also harvested every
    backticked token and every decimal number, so it matched `submit`, `tolerated`,
    `harness/run_agent.py` and `0.3513` against data files and panel text - and reported 85 of 104
    entries as "needs a human read" on hits like a four-decimal number appearing somewhere in a CSV.
    **A measure that flags almost everything is as useless as one that flags nothing**, which is
    D-470's lesson about blunt sentinels arriving by a different route.

    A retracted CLAIM is a sentence, not a token. So this takes only quoted strings of at least 25
    characters - long enough to be a claim rather than a name - and nothing else. An entry with no
    quoted claim yields nothing and is reported as unmeasurable rather than as clean.
    """
    out = set()
    for m in re.finditer("[“\"]([^”\"]{25,200})[”\"]", body):
        out.add(m.group(1).strip())
    return {p for p in out if not p.startswith("D-")}


def main():
    want_rows = "--rows" in sys.argv
    wm = WATERMARK_DEFAULT
    dec = io.open(DEC, encoding="utf-8").read()
    tsv = io.open(TSV, encoding="utf-8").read()
    covered = set(re.findall(r"^(?:#\s*)?(?:EXEMPT\t)?D-(\d+[a-z]?)\t", tsv, re.M))

    parts = re.split(r"^## D-(\d+[a-z]?) ", dec, flags=re.M)
    entries = {parts[i]: parts[i + 1] for i in range(1, len(parts) - 1, 2)}
    todo = [(k, v) for k, v in entries.items()
            if re.match(r"^\d+$", k) and int(k) <= wm and k not in covered and MARK.search(v)]
    todo.sort(key=lambda kv: int(kv[0]))
    print(f"  {len(todo)} retraction-marked entries at or below D-{wm} with no row")

    hay = haystacks()
    print(f"  searching {len(hay)} files: {len(PUBLISHED)} records and pages, the rest box files")
    clean, hits = [], []
    for k, body in todo:
        ph = phrases(body)
        found = []
        for p in ph:
            needle = re.sub(r"\s+", " ", p)
            for label, text in hay.items():
                if needle and needle in text:
                    found.append((p, label))
                    break
        (hits if found else clean).append((k, len(ph), found))

    print(f"\n  {len(clean)} entries whose distinctive phrases appear in NO published artefact or box "
          f"file")
    print(f"  {len(hits)} entries with at least one phrase still present - these need a human read")
    for k, n, found in hits:
        shown = "; ".join(f"{p[:46]!r} in {lab}" for p, lab in found[:2])
        print(f"    D-{k}  {n} phrases, {len(found)} present: {shown}")
    noph = [k for k, n, f in clean if n == 0]
    if noph:
        print(f"\n  of the clean ones, {len(noph)} contained no distinctive phrase at all, so the "
              f"search could not even be attempted: D-{', D-'.join(noph)}")
        print("  Those are NOT cleared by this run - a measure that had nothing to measure says "
              "nothing.")
    if want_rows:
        print("\n# --- EXEMPT rows for the entries with a phrase and no hit anywhere ---")
        for k, n, _f in clean:
            if n == 0:
                continue
            print(f"# EXEMPT\tD-{k}\tbulk triage at D-544: this entry's {n} quoted claims (quoted "
                  f"strings of 25 characters or more, which is the shape of a retracted CLAIM rather "
                  f"than of a field name) appear in NO published page, no record a successor reads "
                  f"first, and no box file - searched {len(hay)} files. "
                  f"The retracted wording cannot mislead a reader from somewhere nobody looks. PHRASE "
                  f"MATCHING ONLY: a claim republished in different words would be invisible to this "
                  f"check, which is the open blind spot D-509 named.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
