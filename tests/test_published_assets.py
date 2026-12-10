"""The published asset set must not carry the answer key, and the ratchet must stay honest.

WHY (D-561). For 86 ticks `dashboard/public/status.json` carried the free shortcut's rule and its score,
because `dashboard/build_status.py` copies EVERY `DECISIONS.md` entry verbatim and the landing page
fetches that file. It was publicly reachable the whole time - including inside the decision entry that
asserted the rule and the number were "0 hits on the dashboard". **That claim measured the three HTML
pages and called the result the site.** The project's own rule says a zero is a property of the measure,
and this is that failure committed by the person who wrote the rule down.

These tests exist so the leak cannot come back by a route nobody is watching: a new tab, a new data
file, a new page. They test the PUBLISHED DIRECTORY, not the pages.
"""
import io
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PUBLIC = os.path.join(ROOT, "dashboard", "public")
sys.path.insert(0, os.path.join(ROOT, "harness"))
import check_pages_ready as P  # the one list, so the test and the guard cannot drift apart


def published():
    for dirpath, _dirs, files in os.walk(PUBLIC):
        for f in files:
            p = os.path.join(dirpath, f)
            yield (os.path.relpath(p, PUBLIC).replace("\\", "/"),
                   io.open(p, encoding="utf-8", errors="replace").read())


def test_no_withheld_string_is_in_any_published_asset():
    hits = [(rel, needle) for rel, text in published()
            for needle, _why in P.MUST_NOT_APPEAR if needle in text]
    assert not hits, (
        "the answer key is in the publishable set: "
        + "; ".join(f"{r} carries {n!r}" for r, n in hits)
        + ". The record keeps the truth; the published copy carries a marker. Rebuild with "
          "python -P dashboard/build_status.py, which redacts on the way out."
    )


def test_the_redaction_marker_is_actually_present():
    """A pass above could also mean the builder never ran. Prove the substitution happened.

    This is the two-sided form the project settled on at D-542: an absence is evidence only when the
    thing that should be present IS present. If `status.json` had simply lost its decisions, the first
    test would pass and nothing would be published - a false green.
    """
    status = os.path.join(PUBLIC, "status.json")
    text = io.open(status, encoding="utf-8", errors="replace").read()
    assert "[WITHHELD:" in text, (
        "status.json carries no redaction marker, so either the builder has not run since D-561 or the "
        "decisions that discuss the shortcut have gone missing. Both are defects.")
    assert text.count("0.8662") == 0
    assert "D-475" in text, "the marker should name the decision that explains the withholding"


def test_the_guard_itself_still_fails_on_a_planted_leak():
    """Mutation test: plant the score in a temporary published file and require a non-zero exit.

    A guard nobody has seen fail is a guard nobody knows works (D-322).
    """
    planted = os.path.join(PUBLIC, "_mutation_test_leak.json")
    io.open(planted, "w", encoding="utf-8").write('{"planted": "0.8662"}\n')
    try:
        r = subprocess.run([sys.executable, "-P", os.path.join("harness", "check_pages_ready.py")],
                           cwd=ROOT, capture_output=True, text=True)
        assert r.returncode == 1, "the guard passed a planted answer key"
        assert "WOULD LEAK" in r.stdout
    finally:
        os.remove(planted)


def test_every_asset_fits_the_platform_limits_read_from_the_docs():
    for rel, _text in published():
        size = os.path.getsize(os.path.join(PUBLIC, rel))
        assert size <= P.ASSET_BYTES_MAX, f"{rel} is over the 25 MiB per-asset Pages limit"
    assert len(list(published())) <= P.FILE_CEILING_FREE
