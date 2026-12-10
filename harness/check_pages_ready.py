"""Is the asset set ready to be a Cloudflare PAGES site - measured, not assumed? Nothing is published.

    python -P harness/check_pages_ready.py            # report; exit 1 if anything would break or leak
    python -P harness/check_pages_ready.py --verbose  # list every asset

WHY (D-561). Part 5 of this project's own definition of done is a Cloudflare **Pages** site, and that
item has sat open since D-482. It is the only remaining item that is a BUILD rather than a decision, and
his 2026-12-10 answers removed the thing that framed it: there is no submission any more, and the goal
is to publish the box so other people can run their own agents in it (D-560). A stranger-facing site is
now the point of the project rather than part 5 of a deliverable.

**THIS SCRIPT DEPLOYS NOTHING, AND THAT IS DELIBERATE.** A new public URL is one of the few acts this
session never takes on its own, and the one content question that gates it - whether the shortcut's rule
and its 0.87 score may appear publicly - currently has TWO OPPOSITE ANSWERS from the owner on the same
day (D-560), so the conservative state is held. What can be done without publishing anything is
everything else: prove the asset set fits the platform, prove every internal link resolves, and prove
nothing held-out or answer-key-shaped is in the set. Then the deploy is one command whenever he says.

THE PLATFORM LIMITS, read FULL today rather than carried from a note. `developers.cloudflare.com/pages/
platform/limits/` fetched 2026-12-10 (HTTP 200, 131,986 bytes), a host whose own robots file signals
`ai-input=yes, ai-train=yes` and `Allow: /` for that path, so reading it is the channel the provider
offers. Verbatim from that page: "Cloudflare Pages sites can contain up to 20,000 files on the Free
plan." and "The maximum file size for a single Cloudflare Pages site asset is 25 MiB." It also states
what our own record never had: **500 builds per month on Free, 1 build at a time, and builds time out
after 20 minutes**. The project's earlier note on these numbers was tagged SECONDHAND from 2026-11-28;
this replaces it with a direct read, which is the project's own rule about a better read replacing a
weaker one openly.

WHAT IT CANNOT TELL YOU, said plainly so a pass is not read as more than it is: it does not render the
pages (there is no layout engine here), so it cannot see a visual break; it cannot test Pages' own
extensionless routing without deploying, so that rule is quoted from the docs and the asset names are
checked against it rather than exercised; and it only knows a leak by the patterns it is given, so a
held-out value in a shape nobody listed would pass.
"""
import io
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PUBLIC = os.path.join(ROOT, "dashboard", "public")

# Read FULL from developers.cloudflare.com/pages/platform/limits/ on 2026-12-10 (HTTP 200).
FILE_CEILING_FREE = 20000
ASSET_BYTES_MAX = 25 * 1024 * 1024          # 25 MiB, the page's own words
BUILDS_PER_MONTH_FREE = 500

# Strings that must never be in a public asset. The first two are the answer key the owner's own
# reading says must stay private while the question is open (D-475, D-560); the rest are held-out
# artefacts that live under a box's `private/` and have no business in a published directory.
MUST_NOT_APPEAR = [
    ("0.8662", "the shortcut's score - an answer key while D-475 is unresolved"),
    ("+0.87", "the same figure, rounded"),
    ("fatal iff one guide", "the shortcut's rule, same reason"),
    ("fatal if and only if one guide", "the shortcut's rule, spelled out"),
    ("n_guides == 1", "the shortcut's rule written as code"),
]
# A NAME IS NOT A VALUE, and mixing the two would make this guard cry wolf (D-328, D-545). These are
# the names of held-out FILES. Publishing `HIDDEN.md` tells a reader such a file exists, which the box's
# own documentation already does; it publishes no measurement. So they are reported and do not fail the
# run, and the distinction is written here rather than left to whoever reads the output.
NAMES_ONLY = [
    ("HIDDEN.md", "a held-out file's name; no value of its own"),
    ("lfc_by_guide", "a held-out table's name; no value of its own"),
]
HREF = re.compile(r'(?:href|src)\s*=\s*["\']([^"\'#?]+)', re.I)


def assets():
    out = []
    for dirpath, _dirs, files in os.walk(PUBLIC):
        for f in files:
            p = os.path.join(dirpath, f)
            out.append((os.path.relpath(p, PUBLIC).replace("\\", "/"), os.path.getsize(p)))
    return sorted(out)


def main():
    verbose = "--verbose" in sys.argv
    a = assets()
    names = {p for p, _ in a}
    total = sum(s for _, s in a)
    biggest = max(a, key=lambda x: x[1]) if a else ("-", 0)

    print(f"  {len(a)} assets, {total / 1048576:.2f} MiB total, biggest {biggest[0]} at "
          f"{biggest[1] / 1048576:.2f} MiB")
    print(f"  platform (read FULL 2026-12-10): {FILE_CEILING_FREE:,} files, 25 MiB per asset, "
          f"{BUILDS_PER_MONTH_FREE} builds/month on Free")

    fails = []
    if len(a) > FILE_CEILING_FREE:
        fails.append(f"{len(a)} assets is over the {FILE_CEILING_FREE:,}-file ceiling")
    for p, s in a:
        if s > ASSET_BYTES_MAX:
            fails.append(f"{p} is {s / 1048576:.1f} MiB, over the 25 MiB per-asset limit")

    # Every internal link must land on a real file. Pages serves `/slider` from `slider.html`, so an
    # extensionless link is checked against that rule rather than treated as a miss.
    missing, checked = [], 0
    for p, _s in a:
        if not p.endswith(".html"):
            continue
        text = io.open(os.path.join(PUBLIC, p), encoding="utf-8", errors="replace").read()
        for raw in HREF.findall(text):
            if raw.startswith(("http://", "https://", "mailto:", "data:", "//")):
                continue
            checked += 1
            rel = raw.lstrip("/")
            if rel in ("", "index.html"):
                rel = "index.html"
            if rel in names or (rel + ".html") in names or (rel.rstrip("/") + "/index.html") in names:
                continue
            missing.append((p, raw))
    print(f"  internal links: {checked} checked, {len(missing)} not landing on an asset")
    for p, raw in missing[:12]:
        print(f"    MISSING  {p} -> {raw}")
    if missing:
        fails.append(f"{len(missing)} internal link(s) do not resolve to a published file")

    leaks, named = [], []
    for p, _s in a:
        text = io.open(os.path.join(PUBLIC, p), encoding="utf-8", errors="replace").read()
        for needle, why in MUST_NOT_APPEAR:
            if needle in text:
                leaks.append((p, needle, why))
        for needle, why in NAMES_ONLY:
            if needle in text:
                named.append((p, needle, why))
    if named:
        print(f"  file NAMES present ({len(named)}) - reported, not a failure:")
        for p, needle, why in named[:6]:
            print(f"    name only   {p}  \"{needle}\"  - {why}")
    print(f"  withheld-string check: {len(MUST_NOT_APPEAR)} patterns x {len(a)} assets, "
          f"{len(leaks)} hits")
    for p, needle, why in leaks:
        print(f"    WOULD LEAK  {p}  \"{needle}\"  - {why}")
    if leaks:
        fails.append(f"{len(leaks)} withheld string(s) present in the publishable set")

    if verbose:
        for p, s in a:
            print(f"    {s:>9,}  {p}")

    print()
    if fails:
        for f in fails:
            print(f"  NOT READY: {f}")
        return 1
    print("  READY TO PUBLISH AS A PAGES SITE, by these three measures: it fits the platform, every")
    print("  internal link lands, and no withheld string is in the set. NOTHING WAS DEPLOYED - the new")
    print("  public URL is the owner's call, and the D-475 content question has two opposite answers")
    print("  from him on the same day (D-560), so the conservative state is held.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
