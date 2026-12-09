"""The two content pages must actually reach each other, and every link must land.

WHY THIS EXISTS (D-529). `deep-clickable.md` asks for a site that is circular - every term of art
opens its own card, no card is a dead end. The CARD page reached that at D-516: 0 unresolved terms,
0 dead ends, 0 unreachable. The SLIDER had never been measured the same way, and the number was
stark: 221,459 bytes, 507 paragraphs, and exactly ONE `<a href>` in the whole file - a DOI. The card
page carried zero links back. Closure had been measured WITHIN one page and never BETWEEN the two,
so the site was a star with the landing page at its centre, not a graph.

These tests are the between-pages half. They fail if a link points at an id that does not exist,
which is the only way a reader finds out otherwise.
"""
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SLIDER = os.path.join(ROOT, "dashboard", "public", "slider.html")
TERMS = os.path.join(ROOT, "dashboard", "public", "terms.html")

# Floors, not targets: a term-link count may rise freely, and a fall means prose was rewritten and
# the links went with it - which is a thing to look at, not a thing to forbid silently.
SLIDER_TO_TERMS_FLOOR = 36
TERMS_TO_SLIDER_FLOOR = 6


def read(p):
    return open(p, encoding="utf-8").read()


def ids(html):
    return set(re.findall(r'\sid="([^"]+)"', html))


def test_every_slider_link_into_the_card_page_lands():
    targets = re.findall(r'href="/terms#([^"]+)"', read(SLIDER))
    missing = sorted(set(targets) - ids(read(TERMS)))
    assert not missing, f"slider links to card-page ids that do not exist: {missing}"
    assert len(targets) >= SLIDER_TO_TERMS_FLOOR, (
        f"only {len(targets)} term links in the slider, floor is {SLIDER_TO_TERMS_FLOOR}")


def test_every_card_page_link_into_the_slider_lands():
    html = read(TERMS)
    targets = re.findall(r'href="/slider#([^"]+)"', html)
    missing = sorted(set(targets) - ids(read(SLIDER)))
    assert not missing, f"card page links to slider ids that do not exist: {missing}"
    all_links = re.findall(r'href="/slider[^"]*"', html)
    assert len(all_links) >= TERMS_TO_SLIDER_FLOOR, (
        f"only {len(all_links)} links back to the slider, floor is {TERMS_TO_SLIDER_FLOOR}")


def test_every_panel_is_addressable_and_its_id_matches_its_index():
    html = read(SLIDER)
    panels = re.findall(r'<section class="panel[^"]*" id="(p\d\d)" data-k="(\d+)">', html)
    assert len(panels) == len(re.findall(r'<section class="panel', html)), (
        "a panel has no id, so it has no address")
    for pid, k in panels:
        assert pid == f"p{int(k):02d}", f"panel id {pid} does not match data-k={k}"


def test_no_term_link_sits_inside_another_link():
    """A nested <a> is invalid and the inner one is unreachable - the D-504 defect, one level up."""
    html = read(SLIDER)
    depth, worst = 0, 0
    for m in re.finditer(r"<(/?)a\b", html):
        depth = depth - 1 if m.group(1) else depth + 1
        worst = max(worst, depth)
        assert depth >= 0, "an </a> with no opening <a>"
    assert depth == 0, "unbalanced <a> tags in the slider"
    assert worst <= 1, "an <a> nested inside another <a>"


def test_the_slider_offers_the_card_page_from_every_panel():
    """9 of 15 panels contain a linkable term, so the standing link is what connects the other 6."""
    assert 'class="toterms" href="/terms"' in read(SLIDER), (
        "the slider's chrome must link to the card page, or six panels have no way there")


# ---------------------------------------------------------------------------------------------------
# D-543. At D-529 the slider gained 36 term links, and the measurement alongside them was that only 22
# of the 44 addressable cards are NAMED anywhere in its prose - so 22 were reachable from the slider
# only through the standing "every term, as a card" link in its chrome. Prose mentions cannot be
# invented; an index can be written. Panel 14 now carries one line per MECHANISM card, which is the
# set the box actually scores, so each of those 14 is one click from the deck. The floors stay
# reachable from the card page, which is where a reader meets them.
def test_every_mechanism_card_is_one_click_from_the_slider():
    slider, terms = read(SLIDER), read(TERMS)
    mech = set(re.findall(r'<article class="card" id="(t-[a-z0-9-]+)">', terms))
    assert len(mech) >= 14, f"only {len(mech)} mechanism cards found on the card page"
    linked = set(re.findall(r'href="/terms#(t-[a-z0-9-]+)"', slider))
    missing = sorted(mech - linked)
    assert not missing, (
        f"{len(missing)} mechanism cards are not linked from the slider at all: {missing}")
