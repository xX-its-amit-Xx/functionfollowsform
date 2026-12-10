"""A card for every component of the project, built from the files themselves.

    python -P dashboard/build_components.py          # writes dashboard/data/components.json
    python -P dashboard/build_components.py --report # prints the counts and the uncarded list

WHY (D-558). `dashboard-spec.md` section 8 asks for the DEPTH test: "every component of the project has
a card: each file, script, dataset, model, parameter, figure and result ... what it is, what it does, why
it is this and not the alternative, and where it sits in the whole", and - the part that makes it
checkable - "the build lists the project's files and reports any with no card; that count goes to 0 or
the exceptions are named."

HOW, AND WHY NOT BY HAND. There are 1,596 tracked files. A hand-written card set for those would be
stale within a week, which is the failure this project has now found five times in one week (a figure
corrected in one place and left standing in another). So the cards are GENERATED FROM THE FILES: a
Python module's card body is its own module docstring, a record's card body is its own first paragraph,
a data file's card body is its own top-level shape. A card can then never drift from the thing it
describes, because it IS the thing's own words. The cost is that a file with no docstring has no card,
and that is exactly the number the spec wants reported rather than hidden.

WHAT IS EXEMPT, AND WHY - stated here because an exemption list is where this kind of check goes to die:
  * generated outputs and logs (`*.log`, `*.jsonl` run captures, `dashboard/public/figures/*`): a dated
    capture is not edited after the fact, so it cannot carry a card written later. It is listed with its
    date and size instead.
  * the boxes' own bulk data rows (`*.csv`, `*.fasta`, the per-case `*.json` under a sandbox): these are
    MEASUREMENTS, and their card is the dataset card of the box they belong to, one level up. A card per
    CSV row-file would be 137 cards saying the same sentence.
  * binary assets (`*.png`, `*.gif`, `*.sqlite*`): described by the page that embeds them.
Everything else - every script, every guard, every test, every record, every schema - is expected to
carry its own description, and the uncarded count is printed every run.
"""
import io
import json
import os
import re
import subprocess
import sys
from datetime import date

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "dashboard", "data", "components.json")

# (group, why this group exists in the project, path test)
GROUPS = [
    ("Guards", "Scripts that can fail the build. Each one exists because a specific defect reached a "
               "published page or a box once, and the guard is what makes that defect impossible to "
               "ship twice.",
     lambda p: re.match(r"harness/check_", p)),
    ("Harness", "Everything that builds, scores, audits or inspects. This is where the project's own "
                "measurements come from, so a number on any page traces to a file here.",
     lambda p: p.startswith("harness/")),
    ("Dashboard", "The published pages and their builders. The pages are data-driven: a builder reads a "
                  "JSON file and writes HTML, so the page cannot say something the data does not.",
     lambda p: p.startswith("dashboard/")),
    ("Tests", "The ratchets. Several of these assert EQUALITY with measured reality rather than an "
              "inequality, so a test fails when the project gets better as well as when it gets worse - "
              "which is what stops a ceiling from quietly becoming a floor.",
     lambda p: p.startswith("tests/")),
    ("Skill contracts", "What an agent is told it may do, in the box's own vocabulary. These are read to "
                        "be ACTED ON, so a false present-tense sentence in one is worse than the same "
                        "sentence in a report.",
     lambda p: p.startswith("aiscientist/skills/")),
    ("Records", "The project's memory: decisions with what was rejected and why, the backlog, the tick "
                "log, the retraction ledger. A record that misdirects work is worse than a wrong page, "
                "because a page misinforms a reader while a record misdirects the next tick.",
     lambda p: p.endswith(".md") or p.endswith(".tsv")),
    ("Sandboxes", "The instruments. Each box is what an agent is evaluated against, so its text and its "
                  "archive hash are its identity: changing either changes what a score means.",
     lambda p: p.startswith(("starter/sandboxes/", "sandboxes/"))),
    ("Research units", "Counted literature, one file per question, each source carrying how it was "
                       "actually read. These are inputs to the pages, never sources for each other.",
     lambda p: p.startswith("research/")),
]
EXEMPT = [
    (lambda p: p.endswith((".log", ".jsonl")), "dated run capture; not edited after the fact"),
    (lambda p: p.endswith((".png", ".gif", ".sqlite", ".sqlite-wal", ".sqlite-shm")),
     "binary asset; described by the page that embeds it"),
    (lambda p: p.endswith((".csv", ".csv.gz", ".fasta", ".gz")),
     "bulk measurement rows; the card is the box's dataset card"),
    (lambda p: re.search(r"(starter/)?sandboxes/[^/]+/(private|examples|rubrics)/", p),
     "per-case data inside a box; the card is the box one level up"),
    (lambda p: p.endswith(".txt"), "captured transcript or fixture text"),
]
ROLE = [
    (r"^harness/check_", "a guard: it can fail the build"),
    (r"^harness/build_", "a builder: it writes a box or a dataset"),
    (r"^harness/score_", "a scorer: it turns skill output into a number"),
    (r"^dashboard/build_", "a page builder: data in, HTML out"),
    (r"^tests/", "a ratchet: it pins a measured fact"),
    (r"^aiscientist/skills/", "a contract an agent reads and acts on"),
    (r"^(starter/)?sandboxes/", "part of an instrument others are evaluated on"),
    (r"^research/", "counted literature, with read methods"),
]


def tracked():
    out = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True)
    return [p for p in out.stdout.splitlines() if p.strip()]


def first_para(text, limit=600):
    t = re.sub(r"\s+", " ", text).strip()
    return t[:limit]


def describe(path):
    """The file's OWN words, or None. Never a sentence written here about a file."""
    full = os.path.join(ROOT, path)
    try:
        if path.endswith(".py"):
            src = io.open(full, encoding="utf-8", errors="replace").read()
            # THE STRING PREFIX MATTERS, AND LEAVING IT OUT COST ME A FALSE FINDING (D-559).
            # A Python string literal may carry a prefix - r, u, b, f, rb, br and their uppercase
            # forms - and `r"""..."""` is still the module docstring. The first version of this
            # regex matched only a bare triple quote, so every file whose docstring is a RAW
            # string read as having NO docstring. Nine were skill contracts, and I published
            # "nine live skill contracts that say nothing about themselves" on that basis. Each
            # carries 20 to 100 lines of its own documentation, terms spelled out, with a stated
            # verdict vocabulary. The defect was in the measure, not in the files.
            # The prefix class is taken from the Python Language Reference's own grammar, read FULL
            # 2026-12-10 (docs.python.org/3/reference/lexical_analysis.html, HTTP 200): the rule is
            # `stringprefix: <("r" | "u" | "b" | "br" | "rb"), case-insensitive>`, and the prefixes
            # section adds `f` (formatted) and `t` (template, which current Python allows and my
            # first fix omitted). Two characters is the longest legal combination, so {0,2} is the
            # bound the grammar gives rather than a guess.
            m = re.match(r'\s*(?:#[^\n]*\n)*\s*[rRuUbBfFtT]{0,2}("""|\'\'\')(.*?)\1', src, re.S)
            return first_para(m.group(2)) if m else None
        if path.endswith((".md", ".tsv")):
            lines = io.open(full, encoding="utf-8", errors="replace").read().split("\n")
            body = [l for l in lines if l.strip() and not l.lstrip().startswith("#")]
            head = next((l.lstrip("# ").strip() for l in lines if l.lstrip().startswith("#")), "")
            if path.endswith(".tsv"):
                head = next((l.lstrip("# ").strip() for l in lines if l.startswith("#")), "")
                return first_para(head) or None
            return first_para((head + ". " + (body[0] if body else "")).strip(". ")) or None
        if path.endswith(".json"):
            d = json.load(io.open(full, encoding="utf-8", errors="replace"))
            if isinstance(d, dict):
                for k in ("_what", "what", "_why", "depth1", "description"):
                    if isinstance(d.get(k), str):
                        return first_para(d[k])
                return "Keys: " + ", ".join(list(d)[:14]) or None
            if isinstance(d, list) and d:
                k = list(d[0]) if isinstance(d[0], dict) else []
                return f"{len(d)} records; fields: " + ", ".join(map(str, k[:12]))
            return None
    except Exception as e:                                     # a file we cannot read is not a card
        return None
    return None


def role(path):
    for pat, r in ROLE:
        if re.search(pat, path):
            return r
    return "project-level"


def main():
    files = tracked()
    groups, seen = {}, set()
    for name, why, test in GROUPS:
        groups[name] = {"group": name, "why_it_exists": why, "files": []}
    other = {"group": "Other", "why_it_exists": "Files that match no group test above. A growing count "
                                                "here means the grouping is wrong, not that the files "
                                                "are odd.", "files": []}
    exempt, uncarded = [], []
    for p in files:
        reason = next((r for t, r in EXEMPT if t(p)), None)
        if reason:
            exempt.append({"path": p, "why": reason})
            continue
        what = describe(p)
        rec = {"path": p, "kind": os.path.splitext(p)[1].lstrip(".") or "file",
               "bytes": os.path.getsize(os.path.join(ROOT, p)) if os.path.exists(os.path.join(ROOT, p)) else 0,
               "where_it_sits": role(p), "what": what}
        if not what:
            uncarded.append(p)
        placed = False
        for name, _why, test in GROUPS:
            if test(p) and p not in seen:
                groups[name]["files"].append(rec)
                seen.add(p)
                placed = True
                break
        if not placed:
            other["files"].append(rec)
    out = {
        "generated": str(date.today()),
        "totals": {"tracked": len(files), "carded": sum(len(g["files"]) for g in groups.values()) +
                   len(other["files"]) - len(uncarded), "uncarded": len(uncarded),
                   "exempt": len(exempt)},
        "groups": [g for g in list(groups.values()) + [other] if g["files"]],
        "uncarded": sorted(uncarded),
        "exempt_reasons": sorted({e["why"] for e in exempt}),
        "exempt_count_by_reason": {r: sum(1 for e in exempt if e["why"] == r)
                                   for r in sorted({e["why"] for e in exempt})},
    }
    io.open(OUT, "w", encoding="utf-8", newline="").write(json.dumps(out, indent=1) + "\n")
    t = out["totals"]
    print(f"  {t['tracked']} tracked files: {t['carded']} carry their own description, "
          f"{t['uncarded']} do NOT, {t['exempt']} exempt with a stated reason")
    for r, n in out["exempt_count_by_reason"].items():
        print(f"    exempt {n:4d}  {r}")
    if "--report" in sys.argv:
        for p in out["uncarded"]:
            print(f"    UNCARDED  {p}")
    print(f"  wrote {os.path.relpath(OUT, ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
