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
    list of definitions, which is what the spec says it must not be.

    REWRITTEN AT D-513, BECAUSE THE FIRST VERSION PASSED FOR THE WRONG REASON. It counted every
    `href="#t-..."` on the whole page and asserted the total was at least the number of terms. That held
    at 84 while the true number of card-to-card edges was ZERO: 70 of the 84 were frontier-table rows
    and 14 were each card's own self-link. The page was 14 dead ends and the test said it was linked.
    The crawler the spec asked for is what found it. A measure that counts anchors ANYWHERE cannot
    represent "this card leads somewhere else", so this now walks each card's own body and requires an
    edge to a DIFFERENT card - the same error shape as tick 496's loose substring match."""
    cards = re.findall(r'<article class="card" id="([^"]+)">', T)
    assert cards, "no cards found"
    edges = 0
    linked_cards = 0
    for cid in cards:
        i = T.index(f'<article class="card" id="{cid}">')
        body = T[i:T.index("</article>", i)]
        out = {t for t in re.findall(r'href="#(t-[a-z0-9-]+)"', body)
               if t != cid and t in cards}
        edges += len(out)
        linked_cards += 1 if out else 0
    assert edges > 0, "ZERO card-to-card links: every card is a dead end"
    assert linked_cards >= len(cards) // 2, (
        f"only {linked_cards} of {len(cards)} cards link to another card")


def test_it_never_bluffs():
    """Section 3, in the spec's own words. Every unanswered layer must SAY so, in those words, and must
    still be a disclosure the reader can open - not an omission.

    REWRITTEN AT D-542 (tick 574), BECAUSE THIS TEST FAILED BY SUCCEEDING. Its first line asserted
    `frontier` was non-empty, with the comment "either the page is finished or the check is broken" -
    and at this tick the page became finished: 84 of 84 layers answered, 0 frontier rows. A test that
    fails when the work is done is a test that will be deleted in a hurry by whoever is in a hurry.
    What it should assert is that the frontier table is TRUE, in both directions: every unanswered
    layer is declared and openable, and when there are no unanswered layers, every layer really is
    answered. That is strictly stronger than requiring rows to exist."""
    mod = _builder()
    _, frontier, answered, total = mod.build()
    if frontier:
        assert T.count(mod.NOT_YET) >= len(frontier), (
            f"{len(frontier)} unanswered layers but only {T.count(mod.NOT_YET)} "
            f'"{mod.NOT_YET}" markers on the page')
        # every frontier layer id must exist as an openable disclosure
        for _, _, _, lid in frontier:
            assert f'id="{lid}"' in T, f"frontier layer {lid} is not on the page as an anchor"
    else:
        assert answered == total, (
            f"no frontier rows but only {answered} of {total} layers answered - the frontier table is "
            f"lying, which is the one thing section 3 forbids")
        # Count the MARKERS, not the page's own sentence explaining what the marker means. The
        # renderer emits a real marker as <em class="ny">; the lede names the words while describing
        # the convention. The first version of this branch counted the words and failed on the
        # explanation - a test that cannot tell a label from a description of the label.
        # `class="ny"` is ALSO the floor badge ("floor - an everyday primitive"), 56 of them on this
        # page, so counting the class alone is wrong too. A real unanswered-layer marker is that
        # class with the marker words as its content.
        import re as _re
        real = len(_re.findall(r'class="ny">' + _re.escape(mod.NOT_YET), T))
        assert real == 0, (
            f'{real} unanswered-layer markers on a page whose every layer is answered')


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
    """If the HTML is hand-edited it diverges from the data, and the next build reverts the edit.

    Rebuilt with the live crawl numbers (D-513), because the page now publishes them. This doubles as
    the convergence check the two-pass build relies on: if the published numbers disagreed with a fresh
    crawl of the page they sit on, the regenerated bytes would differ and this would fail."""
    mod = _builder()
    page, _, _, _ = mod.build(mod.crawl_stats())
    assert page == T, ("dashboard/public/terms.html differs from what build_terms.py produces. "
                       "Edit the data or the generator, then rebuild with --with-crawl - never the HTML.")


def test_the_published_closure_numbers_match_a_fresh_crawl():
    """dashboard-spec line 271: "Ship the numbers with the dashboard." A shipped number that has
    drifted from the thing it measures is worse than no number, so this recrawls and compares."""
    mod = _builder()
    stats = mod.crawl_stats()
    for key, label in (("cards", "cards"), ("terms", "terms of art on the page"),
                       ("unresolved_terms", "unresolved terms"),
                       ("dead_end_cards", "dead-end cards"),
                       ("unreachable_cards", "unreachable cards"),
                       ("deepest_chain", "deepest chain")):
        assert f"<tr><td>{label}</td><td><b>{stats[key]}</b>" in T, (
            f"the page does not publish the current {label} ({stats[key]})")


# Closure (D-513, updated D-516). dashboard-spec line 271 requires three numbers to be 0 before
# shipping. ALL THREE ARE NOW 0, so all three are asserted as REQUIREMENTS rather than fenced as
# tolerated violations - a met requirement recorded as a ratchet is a bar quietly lowered. The
# unresolved ceiling went 33 -> 0 at D-516 by explaining 26 terms as floors, resolving one adjective
# through an alias, resolving a whole variant notation through one node, and de-shouting three ALL-CAPS
# words of my own that the detector was right to flag.
UNRESOLVED_TERMS_CEILING = 0


def test_no_card_is_a_dead_end():
    """dashboard-spec: "no card is a dead end: each one contains at least one further clickable term,
    so a reader can always go on." This was 8 of 14 until D-513 gave each one a true sibling contrast.
    It is 0 now, so it is asserted outright rather than fenced - a met requirement should not be
    recorded as a tolerated violation."""
    mod = _builder()
    stats = mod.crawl_stats()
    assert stats["dead_end_cards"] == 0, (
        f"{stats['dead_end_cards']} dead-end cards: {stats['dead_end_list']}")


def test_every_card_is_reachable():
    """dashboard-spec: "every card is reachable from the front page.\""""
    mod = _builder()
    stats = mod.crawl_stats()
    assert stats["unreachable_cards"] == 0, (
        f"{stats['unreachable_cards']} unreachable cards: {stats['unreachable_list']}")


def test_unresolved_terms_only_ever_falls():
    """The one closure number not yet 0. The spec's real target is 0; this ceiling records how far
    short the page still is, and may only be lowered - never raised to accommodate new jargon."""
    mod = _builder()
    stats = mod.crawl_stats()
    assert stats["unresolved_terms"] <= UNRESOLVED_TERMS_CEILING, (
        f"unresolved terms rose to {stats['unresolved_terms']}, past the "
        f"{UNRESOLVED_TERMS_CEILING} ceiling. The spec's target is 0. Explain the term or do not "
        f"introduce it; do not raise this. New: {stats['unresolved_list'][:8]}")
    assert stats["unresolved_terms"] == UNRESOLVED_TERMS_CEILING, (
        f"unresolved terms is {stats['unresolved_terms']} but the ceiling says "
        f"{UNRESOLVED_TERMS_CEILING}. If you improved the page, lower it in this commit.")


def test_the_figure_shows_the_numbers_its_own_data_holds():
    """dashboard-spec: "Real data only. Every number traceable to a named source, cited under the
    figure." A chart whose bars disagree with the prose beside them is D-324's two-files-one-truth with
    a picture on top, and a reader trusts a picture more than a sentence."""
    data = json.loads(CARDS.read_text(encoding="utf-8"))
    figs = [(t, n, layer["figure"]) for t, layers in data.items() if not t.startswith("_")
            and isinstance(layers, dict)
            for n, layer in layers.items() if n.isdigit() and isinstance(layer, dict)
            and layer.get("figure")]
    assert figs, "no figure in cards.json - this test is pointless if it never runs"
    for term, n, fig in figs:
        for s in fig["series"]:
            for v in s["values"]:
                assert f">{v}<" in T, f"{term} layer {n}: figure value {v} is not rendered on the page"
            assert s["label"] in T, f"{term} layer {n}: series label '{s['label']}' missing"
        for g in fig["groups"]:
            assert g in T, f"{term} layer {n}: group label '{g}' missing"
        assert fig["unit"] in T, f"{term} layer {n}: the figure's units are not on the page"


def test_every_figure_scales_and_is_described():
    """Phone-first, and sourced: CSS Images 3 section 4.3.1 says that when only one dimension is
    specified the other is computed from the natural aspect ratio - which a viewBox supplies. So a
    viewBox with no fixed pixel width scales on a phone with no media query. A fixed pixel width
    attribute would defeat that, which is the defect D-482 recorded against the slider's figures."""
    for m in re.finditer(r"<svg[^>]*>", T):
        tag = m.group(0)
        assert "viewBox=" in tag, f"svg with no viewBox cannot scale: {tag[:80]}"
        assert not re.search(r'width="\d+"', tag), f"svg with a fixed pixel width: {tag[:80]}"
        assert 'role="img"' in tag and "aria-label=" in tag, (
            f"svg with no accessible name - a figure a screen reader cannot announce: {tag[:80]}")
    for fig in re.findall(r"<figure[^>]*>(.*?)</figure>", T, re.S):
        assert "<figcaption" in fig, "a figure with no caption"
        assert 'class="fsrc"' in fig, "a figure with no citation under it"


FLOORS = ROOT / "dashboard" / "data" / "floors.json"


def _floors():
    if not FLOORS.exists():
        return {}
    return {k: v for k, v in json.loads(FLOORS.read_text(encoding="utf-8")).items()
            if not k.startswith("_") and isinstance(v, dict)}


def test_the_human_readable_crawl_report_actually_runs():
    """ADDED AT D-517 BECAUSE 90 TESTS PASSED OVER A CRASH IN IT.

    Every test here reaches the crawler through `crawl_stats()`, which runs it with `--json` and
    returns before the printing code. So when a conditional in the human-readable report referenced a
    name that did not exist in that scope, the whole suite stayed green while the report a PERSON reads
    died with a NameError. The tested path and the used path were different paths. This runs the one a
    person uses."""
    import io
    import contextlib
    import importlib.util
    import sys as _sys
    path = ROOT / "harness" / "crawl_terms.py"
    spec = importlib.util.spec_from_file_location("crawl_terms_report", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    saved, _sys.argv[:] = _sys.argv[:], ["crawl_terms"]        # NO --json: the printing path
    try:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = mod.main()
        out = buf.getvalue()
    finally:
        _sys.argv[:] = saved
    assert rc == 0, "the report exited non-zero"
    for needed in ("cards", "UNRESOLVED terms", "DEAD-END cards", "UNREACHABLE cards",
                   "deepest chain"):
        assert needed in out, f"the report no longer prints '{needed}'"
    assert "yardstick" in out, (
        "the report must still say what 0 does NOT mean - a bare 0 reads stronger than it is")


def test_every_floor_declares_which_kind_of_ending_it_is():
    """deep-clickable section 8 permits exactly two floors - an everyday primitive, or an open
    question - and says both are "honest endings that the page states plainly". A terminal node that
    does not say it is terminal reads as an unfinished card."""
    bad = {k: v.get("floor") for k, v in _floors().items()
           if v.get("floor") not in ("primitive", "open_question")}
    assert not bad, f"floors with no declared kind: {bad}"
    for k, v in _floors().items():
        assert v.get("kid", "").strip(), f"floor '{k}' has no plain-words sentence"
        assert v.get("why", "").strip(), f"floor '{k}' never says why it matters here"
        assert "floor &mdash;" in T or "floor —" in T, "the page does not mark its floors as floors"


def test_floors_are_not_counted_as_card_frontier():
    """A floor is where the chain ENDS. Demanding six layers of one would be the circularity section 8
    warns against, and would inflate the frontier with rows nobody intends to fill. So the frontier
    must stay exactly len(cards) x 5 unanswered layers, untouched by how many floors exist."""
    mod = _builder()
    _, frontier, answered, total = mod.build(mod.crawl_stats())
    assert total == len(TERMS) * 6, (
        f"the layer total is {total} for {len(TERMS)} scored terms - floors have leaked into it")
    assert len(_floors()) > 0, "no floors to check"


def test_no_floor_is_explained_with_an_unexplained_term():
    """The spec names this defect outright: "a term defined with another undefined term". With
    unresolved terms at 0 this holds transitively, but assert it directly - the floors are where the
    temptation is greatest, because a short definition is the easiest place to lean on jargon."""
    mod = _builder()
    stats = mod.crawl_stats()
    assert stats["unresolved_terms"] == 0, (
        f"{stats['unresolved_terms']} unexplained terms remain, so some floor or card leans on one: "
        f"{stats['unresolved_list'][:8]}")


def test_the_three_must_be_zero_numbers_are_labelled_honestly():
    """The spec says unresolved terms, dead-end cards and unreachable cards must be 0 before shipping.
    They are not all 0. The page must say so rather than present the figures neutrally - a page that
    hides its own score is the bluff the deep-clickable spec forbids, one level up."""
    mod = _builder()
    stats = mod.crawl_stats()
    for key in ("unresolved_terms", "dead_end_cards", "unreachable_cards"):
        if stats[key]:
            assert "must be 0" in T, f"{key} is {stats[key]} and the page does not flag it"
    assert "upper bound" in T, (
        "the unresolved count has a known false-positive mode and the page must say so")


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
    """Every (term, layer, source) triple in cards.json.

    Only NUMBERED keys are layers. D-513 added a `related` key holding one sentence of sibling
    contrast, which is a string rather than a layer dict - the first version of this helper called
    .get() on it and four tests broke. A key that is not a digit is not a layer."""
    if not CARDS.exists():
        return []
    data = json.loads(CARDS.read_text(encoding="utf-8"))
    out = []
    for term, layers in data.items():
        if term.startswith("_") or not isinstance(layers, dict):
            continue
        for n, entry in layers.items():
            if not n.isdigit() or not isinstance(entry, dict):
                continue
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
    it for published work.

    WIDENED AT D-517, AND THE TEST WAS TOO NARROW RATHER THAN THE SOURCE BEING UNDER-CITED. It demanded
    a DOI of anything not OWN-COMPUTATION, and failed the moment a DATABASE-RECORD source landed: a
    UniProt entry has no DOI, its identifier is its accession, and `Q13608` is every bit as chaseable as
    a DOI. The requirement was always "an identifier a reader can follow", and I had written "a DOI" -
    the same conflation as the `https://` count that would have pushed me to strip citations (D-512).
    A DATABASE-RECORD still has to NAME its record, which is what is asserted instead."""
    missing, unnamed = [], []
    for t, n, s in _card_sources():
        if s["read"] == "OWN-COMPUTATION":
            continue
        if s["read"] == "DATABASE-RECORD":
            # must name an accession or record id in the citation itself
            if not re.search(r"\b[A-Z][0-9][A-Z0-9]{3,}\b|\baccession\b", s["cite"]):
                unnamed.append((t, n, s["cite"][:60]))
            continue
        if not s.get("doi"):
            missing.append((t, n, s["cite"][:50]))
    assert not missing, f"cited papers with no DOI: {missing}"
    assert not unnamed, f"database records that do not name the record they came from: {unnamed}"


def test_a_filled_card_rests_on_at_least_one_full_read():
    """`teach-it`: a finding specific to one paper can never be stronger than the read of that paper. A
    card whose every source is an ABSTRACT is not a verified card, however many sources it lists."""
    # WIDENED AT D-517 to include DATABASE-RECORD, and the distinction matters rather than being a
    # convenience. `teach-it` names FULL / PART / SCAN as the primary reads OF A PAPER, because an
    # abstract cannot support what a paper omitted. A DATABASE-RECORD is a different object: reading
    # UniProt's own entry for Q13608 field by field IS the primary read for a fact that entry states,
    # and the splicing card's structural claim rests on exactly that. ABSTRACT, SUMMARY and SECONDHAND
    # stay excluded, because each is someone else's account of the thing rather than the thing.
    PRIMARY = {"FULL", "PART", "SCAN", "DATABASE-RECORD"}
    terms = {t for t, _, _ in _card_sources()}
    for term in terms:
        reads = {s["read"] for t, _, s in _card_sources() if t == term}
        assert reads & PRIMARY, (
            f"card '{term}' has no source read FULL, PART, SCAN or DATABASE-RECORD - it rests only on "
            f"someone else's account of its sources ({sorted(reads)}) and cannot carry a verified claim")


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


# ---------------------------------------------------------------------------------------------------
# D-531. The card renderer escaped the HTML its authors wrote, so `<b>` reached the reader as the
# literal characters `<b>` and `&mdash;` as `&amp;mdash;`. THREE FINISHED CARDS SHIPPED THAT WAY FOR
# 20 TICKS - 153 escaped bold tags and 9 escaped italics on the live page - and every test in this
# file passed throughout, because they all checked structure, citations and closure. None of them
# looked at whether the markup RENDERED. These two do, and the second is what makes it safe to stop
# escaping: the blocks are trusted only because a test says what they may contain.
ESCAPED_MARKUP = ("&lt;b&gt;", "&lt;/b&gt;", "&lt;i&gt;", "&lt;em&gt;", "&lt;details",
                  "&lt;summary", "&lt;p&gt;", "&lt;div", "&lt;a ", "&amp;mdash;", "&amp;ldquo;",
                  "&amp;rdquo;", "&amp;nbsp;")
ALLOWED_TAGS = {"b", "i", "em", "strong", "code", "a", "details", "summary", "div", "p", "br", "span",
                # sup/sub added at D-536, when a P value of 1.7 x 10^-9 needed an exponent and this
                # test refused it. Widened deliberately rather than worked around: both are
                # presentational inline elements with no scripting surface and no effect on the
                # document's block structure, which is what the whitelist exists to protect. The
                # alternative was writing exponents as prose on a page full of them.
                "sup", "sub"}


def test_authored_markup_reaches_the_reader_as_markup():
    found = {s: T.count(s) for s in ESCAPED_MARKUP if s in T}
    assert not found, (
        f"escaped markup is visible on the page: {found}. The reader sees the angle brackets.")


def test_card_blocks_contain_only_a_whitelist_of_tags_and_no_handlers():
    """The safety half of not escaping. The blocks are our own file, so the risk is not an attacker -
    it is a stray tag that breaks the page's structure, or a copied-in script. Both are cheap to
    forbid outright."""
    raw = CARDS.read_text(encoding="utf-8")
    assert "<script" not in raw.lower() and "javascript:" not in raw.lower(), (
        "a script or a javascript: URL in the card data, which is now rendered unescaped")
    assert not re.search(r'\son[a-z]+\s*=', raw), "an inline event handler in the card data"
    data = json.loads(raw)
    for term, card in data.items():
        if term.startswith("_") or not isinstance(card, dict):
            continue
        for key, body in card.items():
            if not isinstance(body, dict):
                continue
            for b in body.get("blocks", []):
                for tag in re.findall(r"</?([a-zA-Z][a-zA-Z0-9]*)", b):
                    assert tag.lower() in ALLOWED_TAGS, (
                        f"{term} layer {key} uses <{tag}>, which is not in the card whitelist")
