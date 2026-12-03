"""Sweep every string an agent reads for the defect class found by hand in D-137.

    python -P harness/audit_agent_text.py [box]

WHY. In tick 74 one field - the `web` variant's `web_access.reason` - held three defects at once: it
contradicted itself ("NOT the default any more" and then "THE DEFAULT"), it made the same argument
twice in different words, and it was truncated mid-word. All three came from ONE editing habit: text
was PREPENDED and the claim it replaced was never deleted, and whatever wrote it then cut the result
off. That habit has been applied to agent-visible text dozens of times across this session, so finding
these one at a time by eye is the wrong method.

WHAT IS MECHANICALLY DETECTABLE, and what is not. Truncation is: a field that an author finished ends
on sentence punctuation, so one ending mid-word almost never does. Duplication is: the prepend bug
leaves two near-identical sentences in one field. CONTRADICTION IS NOT mechanically detectable, and
this script does not pretend to find it - but duplication is the FINGERPRINT of the edit that causes
it, so the two travel together. Every hit is printed for a person to read, and nothing is changed.

A clean run is evidence about this defect class only. It says nothing about whether the text is TRUE.
"""
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Fields an agent can read. `note`/`measured` in check_notes go to the core team, not the agent.
SKIP_KEYS = {"note", "measured", "by", "test", "variant"}
ENDERS = ('.', '!', '?', ':', ')', ']', '"', "'", '`', '>')


def strings(obj, path="", out=None, in_notes=False):
    if out is None:
        out = []
    if isinstance(obj, dict):
        notes = in_notes or "check_notes" in path
        for k, v in obj.items():
            if notes and k in SKIP_KEYS:
                continue
            strings(v, f"{path}.{k}" if path else k, out, notes)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            strings(v, f"{path}[{i}]", out, in_notes)
    elif isinstance(obj, str) and len(obj) >= 80:
        out.append((path, obj))
    return out


def sentences(t):
    return [s.strip() for s in re.split(r'(?<=[.!?])\s+', t) if len(s.strip()) >= 25]


def dup_pairs(t):
    """Near-identical sentence pairs: the fingerprint of prepend-without-delete."""
    ss = sentences(t)
    hits = []
    for i in range(len(ss)):
        for j in range(i + 1, len(ss)):
            a = set(re.findall(r'[a-z]{4,}', ss[i].lower()))
            b = set(re.findall(r'[a-z]{4,}', ss[j].lower()))
            if len(a) < 5 or len(b) < 5:
                continue
            shared = len(a & b) / min(len(a), len(b))
            if shared >= 0.6:
                hits.append((round(shared, 2), ss[i][:90], ss[j][:90]))
    return hits


def main():
    box = sys.argv[1] if len(sys.argv) > 1 else "ffff-proto6"
    bd = os.path.join(ROOT, "starter", "sandboxes", box)
    items = []
    sj = os.path.join(bd, "sandbox.json")
    if os.path.isfile(sj):
        items += strings(json.load(open(sj, encoding="utf-8")))
    md = os.path.join(bd, "instructions.md")
    if os.path.isfile(md):
        items.append(("instructions.md", open(md, encoding="utf-8").read()))
    print(f"{box}: {len(items)} agent-readable strings of 80+ characters\n")

    trunc = [(p, t) for p, t in items if not t.rstrip().endswith(ENDERS)]
    print(f"1. TRUNCATION - does not end on sentence punctuation: {len(trunc)}")
    for p, t in trunc:
        print(f"   {p}  ({len(t)} chars)\n     ...{t.rstrip()[-70:]!r}")

    nd = 0
    print(f"\n2. NEAR-DUPLICATE SENTENCES within one field (prepend-without-delete fingerprint):")
    for p, t in items:
        for sh, a, b in dup_pairs(t):
            nd += 1
            print(f"   {p}  overlap {sh}\n     A: {a}\n     B: {b}")
    if not nd:
        print("   none")

    print(f"\n{len(trunc)} truncated, {nd} duplicate pairs. Nothing was changed; read each hit.")
    print("Contradiction is NOT tested for - it cannot be - but duplication is the fingerprint of")
    print("the edit that produces it, so a clean run here makes one much less likely.")
    return 1 if (trunc or nd) else 0


if __name__ == "__main__":
    sys.exit(main())
