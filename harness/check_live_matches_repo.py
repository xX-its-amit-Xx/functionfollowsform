"""Does the live dashboard actually match what is in the repository?

WHY THIS EXISTS (D-449). The build stamp cannot answer that question, and it reads as though it can.
`sync.sh` writes the stamp as a hash of the page's content AT BUILD TIME, so between builds the stamp
in a repo file does not hash the file it sits in. At tick 449 the live and repo stamps were identical -
`build:3a855623e56a` both - while the two files differed by 4,820 bytes and one entire panel, because
panel 13 had been added without a build. I printed both stamps, saw them equal, and very nearly
reported it as "in sync".

That was the third time this one instrument misled me, each time by a different mechanism:
  - D-322: "deploy verified live" stood proxy for "the findings are published" - true line, unchanged
    content, 21 ticks before anyone noticed.
  - D-331: I asserted the stamp was "a fresh value per build". It is a content hash. And the deploy
    check fetches /slider only, so index.html has never been verified at all.
  - D-449: matching stamps stood proxy for "live matches repo", which they cannot express.

So this compares CONTENT, which is what the question is actually about, and says plainly when it
cannot tell. It touches nothing: no build, no deploy, no writes. Run it any time.

    python -P harness/check_live_matches_repo.py

Exit code is 0 when every page matches, 1 when any differs or could not be fetched - so a caller can
branch on it, but read the printed lines rather than the code alone (the project's own rule, from
sync.sh's wrapper-exit-code lesson).
"""
import os
import sys
import urllib.error
import urllib.request

BASE = "https://ffff-dev-dashboard.ashenoy000.workers.dev"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# (label, live path, repo file, a marker that should appear in both)
PAGES = [
    ("slider", "/slider", "dashboard/public/slider.html", 'data-k="0"'),
    ("landing", "/", "dashboard/public/index.html", "<h1>"),
    # ADDED D-511. A page this check does not know about is a page that can rot while the summary line
    # says "all pages match the repository" - the same shape as D-509, where a guard's clean report was
    # narrower than it read as. The marker is the frontier heading, because that is the part of this page
    # that MUST survive: a terms page that loses its frontier table reads as finished.
    ("terms", "/terms", "dashboard/public/terms.html", "The frontier, counted"),
]
TIMEOUT = 30


def fetch(path):
    # cache-buster: the Worker and any CDN in front of it must not answer from cache, or this
    # compares the repo against a stale copy and reports a difference that is not there.
    url = f"{BASE}{path}{'&' if '?' in path else '?'}cb=checklive"
    req = urllib.request.Request(url, headers={"User-Agent": "functionfollowsform-synccheck"})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
        return r.status, r.read().decode("utf-8", "replace")


def main():
    bad = 0
    for label, path, rel, marker in PAGES:
        local_path = os.path.join(ROOT, rel)
        if not os.path.exists(local_path):
            print(f"  {label:<8} repo file missing: {rel}")
            bad += 1
            continue
        local = open(local_path, encoding="utf-8").read()
        try:
            status, live = fetch(path)
        except (urllib.error.URLError, urllib.error.HTTPError, OSError) as e:
            print(f"  {label:<8} COULD NOT FETCH {path}: {e}. "
                  f"No conclusion - this is not evidence the page is wrong.")
            bad += 1
            continue
        if status != 200:
            print(f"  {label:<8} HTTP {status} from {path} - no conclusion.")
            bad += 1
            continue
        if marker not in live:
            print(f"  {label:<8} live page served but {marker!r} absent - it may not be our page.")
            bad += 1
            continue

        # Normalise line endings before comparing. NOT a loosening: the deployed copy of a page can
        # carry CRLF where the working tree has LF (git's autocrlf, and the build touching one file and
        # not another), and that is not a content difference for HTML served over HTTP. On this check's
        # first run it reported the landing page as DIFFERS by exactly 152 characters - which turned out
        # to be one per line across 152 identical lines. A check that fires on a difference nobody cares
        # about gets ignored, which is the failure mode of D-327's careless sentinel in reverse.
        # splitlines() splits on CR, LF and CRLF alike, so rejoining with one newline normalises all
        # three without a single escape sequence in the source. That is deliberate: writing those
        # escapes through a shell heredoc is exactly what broke this file a moment ago, which is the
        # tick-220 lesson - remove the thing being escaped rather than counting escape levels.
        norm = lambda t: chr(10).join(t.splitlines()).strip()
        live, local = norm(live), norm(local)
        same = live == local
        dl, dr = len(live), len(local)
        if same:
            print(f"  {label:<8} MATCHES   live {dl:,} bytes == repo {dr:,}")
            continue

        bad += 1
        print(f"  {label:<8} DIFFERS   live {dl:,} bytes vs repo {dr:,}  ({dr - dl:+,})")
        # Name what the repo has that the live page lacks, which is the usual direction and the
        # thing a reader wants: an authored-but-undeployed panel.
        import re
        live_k = set(re.findall(r'data-k="(\d+)"', live))
        repo_k = set(re.findall(r'data-k="(\d+)"', local))
        only_repo = sorted(repo_k - live_k, key=int)
        only_live = sorted(live_k - repo_k, key=int)
        if only_repo:
            print(f"           panels in the repo but NOT live: {', '.join(only_repo)}"
                  f"  <-- authored, not deployed")
        if only_live:
            print(f"           panels live but NOT in the repo: {', '.join(only_live)}"
                  f"  <-- live page is ahead; investigate")
        if not only_repo and not only_live:
            print("           same panel set; the difference is inside a panel or outside them.")

    print()
    if bad:
        print(f"  {bad} of {len(PAGES)} pages do not match or could not be checked.")
        print("  The build stamp CANNOT tell you this (D-449): it is written at build time, so between")
        print("  builds a repo file carries the hash of its own older content and compares equal to a")
        print("  live page it no longer matches.")
    else:
        print(f"  all {len(PAGES)} pages match the repository.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
