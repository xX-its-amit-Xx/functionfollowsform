"""The deep-clickable terms page must be addressable, honest about its gaps, and regenerable.

WHY (D-511). `dashboard/public/terms.html` is the first surface built against
`router/specs/deep-clickable.md`. The spec's load-bearing demands are testable, and the ones that are
testable are exactly the ones a page quietly stops meeting:

  * section 2, every token an anchor: a link that goes nowhere is worse than no link.
  * section 3, "it must never bluff": an unanswered anchor renders as "not yet explained" and stays
    clickable. A page that silently omits what it cannot explain reads as complete.
  * section 3, the frontier is "visible to us and countable": so the count on the page must equal the
    real number of unanswered layers, not a number someone typed once.
  * dashboard-spec, phone-first and no network call.

AND ONE THAT IS ABOUT HOW IT IS MAINTAINED, not about the spec. The page is GENERATED from
`dashboard/data/vocabulary.json` by `dashboard/build_terms.py`. If anyone edits the HTML by hand the two
diverge, and the next rebuild silently reverts their work - which is D-324's "two files, one truth, no
check" waiting to happen again. So one test regenerates the page and asserts the committed bytes match.
"""
import html
import importlib.util
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "dashboard" / "public" / "terms.html"
DATA = ROOT / "dashboard" / "data" / "vocabulary.json"
BUILDER = ROOT / "dashboard" / "build_terms.py"

if not (PAGE.exists() and DATA.exists() and BUILDER.exists()):
    pytest.skip("needs the generated terms page, its data and its builder",
                allow_module_level=True)

T = PAGE.read_text(encoding="utf-8")
V = json.loads(DATA.read_text(encoding="utf-8"))
TERMS = list(V["tier1_consequence"]) + list(V["tier2_mechanism"])


def _builder():
    spec = importlib.util.spec_from_file_location("build_terms", BUILDER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_every_term_in_the_box_has_an_addressable_card():
    """A term the box scores on and the page cannot be linked to is a hole in the funnel."""
    missing = [t for t in TERMS if f'id="t-{t.replace("_", "-")}"' not in T]
    assert not missing, f"terms with no addressable card: {missing}"


def test_every_id_is_unique():
    """Duplicate ids make deep links ambiguous and `:target` highlight the wrong card."""
    ids = re.findall(r'id="([^"]+)"', T)
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    assert not dupes, f"duplicate ids: {dupes}"


def test_no_internal_link_dangles():
    """Section 2's whole point: an anchor that resolves to nothing is a dead end."""
    ids = set(re.findall(r'id="([^"]+)"', T))
    hrefs = set(re.findall(r'href="#([^"]+)"', T))
    assert not (hrefs - ids), f"links with no target: {sorted(hrefs - ids)[:8]}"


def test_terms_link_to_each_other():
    """Token-level clickability is the spec's section 2. If no card links to another card the page is a
    list of definitions, which is what the spec says it must not be."""
    cross = len(re.findall(r'href="#t-[a-z0-9-]+"', T))
    assert cross >= len(TERMS), (
        f"only {cross} term-to-term links for {len(TERMS)} terms - the cards are not cross-linked")


def test_it_never_bluffs():
    """Section 3, in the spec's own words. Every unanswered layer must SAY so, in those words, and must
    still be a disclosure the reader can open - not an omission."""
    mod = _builder()
    _, frontier, answered, total = mod.build()
    assert frontier, "no frontier rows at all - either the page is finished or the check is broken"
    assert T.count(mod.NOT_YET) >= len(frontier), (
        f"{len(frontier)} unanswered layers but only {T.count(mod.NOT_YET)} "
        f'"{mod.NOT_YET}" markers on the page')
    # every frontier layer id must exist as an openable disclosure
    for _, _, _, lid in frontier:
        assert f'id="{lid}"' in T, f"frontier layer {lid} is not on the page as an anchor"


def test_the_frontier_count_on_the_page_is_the_real_count():
    """A hand-typed count is a claim that rots. The number shown must be derived from the data."""
    mod = _builder()
    _, frontier, answered, total = mod.build()
    assert f"<b>{answered} of {total}</b>" in T, (
        f"the page does not state the real answered count ({answered} of {total})")
    assert f"<b>{len(frontier)}</b>" in T, f"the page does not state the real frontier count"
    rows = len(re.findall(r"<tr><td><a href", T))
    assert rows == len(frontier), f"frontier table has {rows} rows but there are {len(frontier)} gaps"


def test_the_page_is_regenerable_and_matches_its_generator():
    """If the HTML is hand-edited it diverges from the data, and the next build reverts the edit."""
    mod = _builder()
    page, _, _, _ = mod.build()
    assert page == T, ("dashboard/public/terms.html differs from what build_terms.py produces. "
                       "Edit the data or the generator, then rebuild - never the HTML.")


def test_it_works_with_no_script_and_no_network():
    """dashboard-spec: the page's own text works with no network call. Navigation is plain fragment
    links, which is also what makes the browser Back button work (HTML Standard, navigate to a
    fragment, appends a session history entry under push handling)."""
    assert "<script" not in T.lower(), "the page must not need scripting"

    # CORRECTED at D-512. This read `assert T.count("https://") <= 2`, which conflated two different
    # things and failed the moment real citations landed. An OUTBOUND LINK a reader may click is not a
    # resource the page fetches, and DOI links are REQUIRED by this project's citation rules - so the
    # blunt count would have pushed me to strip citations to satisfy a test. The requirement is that
    # the page LOADS nothing external; what it links to is a separate matter.
    for bad in ("http://", "fetch(", 'src="//', "<iframe", "@import", "<link rel=\"stylesheet\""):
        assert bad not in T, f"page loads an external resource: {bad}"
    loaded = re.findall(r'(?:src|data-src)="(https?://[^"]+)"', T)
    assert not loaded, f"page loads from an external host: {loaded[:3]}"
    # every external link must be a citation target, not a dependency
    links = set(re.findall(r'href="(https?://[^"]+)"', T))
    non_doi = sorted(u for u in links if not u.startswith("https://doi.org/"))
    assert not non_doi, f"external links that are not DOI citations: {non_doi[:3]}"


def test_phone_first_no_fixed_pixel_column():
    """dashboard-spec is phone-first; D-482 recorded fixed 900px figures as one of the slider's gaps."""
    fixed = re.findall(r"(?:max-)?width:\s*(\d{3,})px", T)
    wide = [f for f in fixed if int(f) > 480]
    assert not wide, f"fixed pixel widths over 480px: {wide}"


def test_the_page_carries_no_held_out_answer():
    """It states it is not an answer key, so that has to be true. Same check as the glossary data."""
    meta = ROOT / "starter" / "sandboxes" / "ffff-val" / "private" / "case_meta.json"
    if not meta.exists():
        pytest.skip("validation box's private case table is not present")
        return
    cases = json.loads(meta.read_text(encoding="utf-8"))["cases"]
    leaked = [c for c in cases if c in T]
    assert not leaked, f"held-out case ids on the page: {leaked[:5]}"
    vals = {f"{c['lfc']:.4f}" for c in cases.values()
            if isinstance(c.get("lfc"), (int, float))}
    hits = sorted(v for v in vals if v in T)
    assert not hits, f"held-out measurements on the page: {hits[:5]}"


# ------------------------------------------------------------------ citation discipline (D-512)
# The project's own rule: how a source was read travels with every claim built on it, and a claim may be
# called verified only if something was read FULL, PART or SCAN for the passage it rests on. That rule has
# been enforced by hand in prose for 500 ticks. On a generated page it can be asserted.
CARDS = ROOT / "dashboard" / "data" / "cards.json"
VALID_READ = {"FULL", "PART", "ABSTRACT", "SCAN", "SUMMARY", "SECONDHAND",
              "DATABASE-RECORD", "OWN-COMPUTATION", "NOT-OPENED"}


def _card_sources():
    if not CARDS.exists():
        return []
    data = json.loads(CARDS.read_text(encoding="utf-8"))
    out = []
    for term, layers in data.items():
        if term.startswith("_"):
            continue
        for n, entry in layers.items():
            for s in entry.get("sources", []):
                out.append((term, n, s))
    return out


def test_every_source_carries_a_valid_read_method():
    """An untagged source is the failure the read-method rule exists to prevent: a claim whose strength
    cannot be judged. A typo'd tag is the same thing wearing a label."""
    bad = [(t, n, s.get("read")) for t, n, s in _card_sources() if s.get("read") not in VALID_READ]
    assert not bad, f"sources with a missing or invalid read method: {bad}"


def test_every_published_source_has_an_identifier():
    """Anything we did not compute ourselves must be findable by a reader. OWN-COMPUTATION is exempt
    because there is no DOI for our own screen - and it is tagged as ours precisely so nobody mistakes
    it for published work."""
    missing = [(t, n, s["cite"][:50]) for t, n, s in _card_sources()
               if s["read"] != "OWN-COMPUTATION" and not s.get("doi")]
    assert not missing, f"cited sources with no DOI: {missing}"


def test_a_filled_card_rests_on_at_least_one_full_read():
    """`teach-it`: a finding specific to one paper can never be stronger than the read of that paper. A
    card whose every source is an ABSTRACT is not a verified card, however many sources it lists."""
    terms = {t for t, _, _ in _card_sources()}
    for term in terms:
        reads = {s["read"] for t, _, s in _card_sources() if t == term}
        assert reads & {"FULL", "PART", "SCAN"}, (
            f"card '{term}' has no source read FULL, PART or SCAN - it cannot carry a verified claim")


def test_the_read_method_is_visible_on_the_page_not_only_in_the_data():
    """The tag has to travel to the reader. A read method recorded in a data file and dropped by the
    renderer is the exact failure of 2026-11-17: the admission sat in a source note and never reached
    the synthesis a person reads."""
    for term, n, s in _card_sources():
        assert f'>{s["read"]}<' in T, f"read method {s['read']} never rendered on the page"
    for term, n, s in _card_sources():
        if s.get("doi"):
            assert f'https://doi.org/{s["doi"]}' in T, f"DOI {s['doi']} not linked on the page"


def test_pubmed_attribution_is_on_the_page():
    """The PubMed terms require attribution wherever its metadata is used, and this page uses it."""
    assert "PubMed" in T, "PubMed attribution missing from a page built on its records"


def test_the_licence_and_attribution_travel_with_the_page():
    """The tier-one names are CC-BY 4.0 from Monarch's DisMech. Attribution must be ON the page, not
    only in the data file it was generated from."""
    assert "CC-BY 4.0" in T and "Monarch" in T, "licence or attribution missing from the page"


def test_every_card_leaves_its_shallowest_line_outside_the_disclosures():
    """D-507: a closed disclosure's contents are specified as unreachable by find-in-page. The spec
    REQUIRES the layers collapsed, so the mitigation is that each card's name and kid line sit outside
    any disclosure and stay searchable. This asserts the mitigation rather than trusting it."""
    cards = re.findall(r'<article class="card" id="[^"]+">(.*?)</article>', T, re.S)
    assert len(cards) == len(TERMS), f"{len(cards)} cards for {len(TERMS)} terms"
    for c in cards:
        before = c.split("<details", 1)[0]
        assert '<p class="kid">' in before, "a card's kid line is inside a disclosure, so it is not findable"
        assert "<h3" in before, "a card's name is inside a disclosure"
