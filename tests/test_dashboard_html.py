"""No published paragraph may contain a block-level element.

WHY (D-504). This is the generalised form of D-487, and the generalisation is the whole lesson.

D-487 recorded that "a `<p class="src">` in panel 08 wraps an entire `<figure>`". At tick 535 I went to
fix it and measured the file for a `<figure>` inside a `<p>`: **zero**, in the working tree and in all 40
commits that had touched `slider.html`. By that measure the item was about a defect that had never
existed, and the honest-looking move was to close it.

The defect was real. It was a `<table>`.

The `<figure>` START TAG HAD BEEN DESTROYED - the file held `...reports of itself.4rem 0 0;padding:0">`,
the tail of a `<figure style="margin:1` that was gone, rendering as literal visible characters on the
deployed page - leaving an orphaned `<figcaption>` and a `<table>` as direct children of the paragraph.
So searching for the element named in the item could not possibly find it: the element's own text was
what had been deleted. The measure was right and the conclusion would have been the opposite of the truth.

What found it was asking the house question - **what can this measure NOT represent?** - and picking the
second measure to cover exactly that, rather than running the same kind of measure again. A search for one
tag name cannot represent "a paragraph containing something that is not phrasing content". That second
measure returned 1 hit, at `slider.html:614`, with 19,622 words before the `</p>` - which is why the
word-count figure in D-487 was right while its element name was wrong.

THE NORMATIVE BASIS, read FULL from the page bytes (plain `curl` of
https://html.spec.whatwg.org/multipage/grouping-content.html on 2026-12-08; its robots file bars only
/commit-snapshots/ and /review-drafts/, and the page carries no AI-ingestion notice):

  - Sec 4.4.1, the `p` element. Content model: phrasing content. A `table` or `figcaption` inside a
    paragraph is therefore invalid, not merely ugly.
  - Sec 4.4.1, "Tag omission in text/html". A `p` element's end tag may be omitted when the element is
    immediately followed by one of a listed set, and that set NAMES `figcaption`, `figure`, `table`,
    `div`, `ol`, `ul`, `p`, `pre`, `section` and more. This is the mechanism: a conforming parser closes
    the paragraph BEFORE the block element. The source said one 21,458-word paragraph; the DOM had a
    paragraph plus siblings. Nothing warned anybody, because both are valid-looking text.
  - Sec 4.4.12, the `figure` element, and Sec 4.4.13, `figcaption`. A figure takes at most ONE figcaption,
    and a figcaption is allowed only as the first or last child of a figure. **Reading this changed the
    fix**: panel 08 had two captions around its table, and without Sec 4.4.13 I would have restored both as
    `<figcaption>` inside the restored `<figure>` and built a second invalid structure while believing I
    had repaired the first. The shipped shape is one `figcaption`, then the `table`, then a `<p>` for the
    trailing note - the spec's first alternative exactly.

WHAT THIS TEST IS FOR. The one-off repair is worth one tick; the check is worth every tick after it. A
defect that lives in the gap between what a page's source says and what a browser builds cannot be seen by
reading the source, and this project's deploy path compares bytes, not trees. So the rule is asserted
instead of remembered.

It deliberately checks the GENERAL rule (no block-level element inside a paragraph) rather than the
specific tag that happened to be found, because the specific tag is what made D-487 un-closable for 48
ticks.
"""
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PUBLIC = ROOT / "dashboard" / "public"

# Every element that closes an open <p> per the HTML Standard's Sec 4.4.1 tag-omission list, plus the
# table-internal and list-internal elements that can only appear under one of them. Kept as the spec's
# list rather than a guess: an element added here must be justified from Sec 4.4.1.
BLOCK = [
    "address", "article", "aside", "blockquote", "details", "dialog", "div", "dl", "dt", "dd",
    "fieldset", "figcaption", "figure", "footer", "form", "h1", "h2", "h3", "h4", "h5", "h6",
    "header", "hgroup", "hr", "main", "menu", "nav", "ol", "p", "pre", "search", "section",
    "table", "thead", "tbody", "tfoot", "tr", "th", "td", "ul", "li",
]
BLOCK_RE = re.compile(r"<(" + "|".join(BLOCK) + r")\b", re.I)

PAGES = sorted(p for p in PUBLIC.rglob("*.html")) if PUBLIC.exists() else []

if not PAGES:
    pytest.skip("no built dashboard pages to check", allow_module_level=True)


def _paragraph_spans(text):
    """Yield (line_number, inner_html) for every <p ...> ... </p> in source order."""
    for m in re.finditer(r"<p\b[^>]*>", text):
        start = m.end()
        end = text.find("</p>", start)
        yield text[: m.start()].count("\n") + 1, (text[start:end] if end != -1 else None)


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_no_paragraph_contains_a_block_level_element(page):
    """The D-487 defect, asserted generally. See this module's docstring for the spec citations."""
    text = page.read_text(encoding="utf-8")
    offenders = []
    for line, inner in _paragraph_spans(text):
        if inner is None:
            continue
        found = sorted({m.group(1).lower() for m in BLOCK_RE.finditer(inner)})
        if found:
            offenders.append(f"{page.name}:{line} contains {found} "
                             f"({len(inner.split())} words before its </p>)")
    assert not offenders, (
        "a paragraph contains a block-level element. Per the HTML Standard Sec 4.4.1 a conforming parser "
        "CLOSES the paragraph before that element, so the rendered page does not match this source and "
        "no per-block measurement on it means anything:\n  " + "\n  ".join(offenders))


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_every_paragraph_is_closed(page):
    """An unclosed <p> is the same defect with the evidence removed: there is no </p> to measure to."""
    unclosed = [line for line, inner in _paragraph_spans(page.read_text(encoding="utf-8"))
                if inner is None]
    assert not unclosed, f"{page.name}: <p> opened and never closed at line(s) {unclosed}"


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_figure_and_figcaption_tags_balance(page):
    """D-487's figure vanished START TAG FIRST, so counting only close tags would have read as clean.

    Both directions are checked for both elements. An orphaned `</figure>` is a different bug from an
    orphaned `<figure>`, and this file held two orphaned `<figcaption>`s with no `<figure>` at all."""
    t = page.read_text(encoding="utf-8")
    for tag in ("figure", "figcaption"):
        opens = len(re.findall(r"<" + tag + r"\b", t))
        closes = t.count("</" + tag + ">")
        assert opens == closes, (
            f"{page.name}: {opens} <{tag}> against {closes} </{tag}>. D-487's figure lost its START tag "
            f"and left its attributes rendering as visible text, so an imbalance here is not cosmetic.")


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_a_figure_holds_at_most_one_figcaption(page):
    """HTML Standard Sec 4.4.12 and Sec 4.4.13: one figcaption, and only as a figure's first or last child.

    This is the assertion that changed the D-487 repair rather than merely confirming it."""
    t = page.read_text(encoding="utf-8")
    bad = []
    for m in re.finditer(r"<figure\b[^>]*>", t):
        end = t.find("</figure>", m.end())
        if end == -1:
            continue
        inner = t[m.end():end]
        n = len(re.findall(r"<figcaption\b", inner))
        if n > 1:
            bad.append(f"{page.name}:{t[:m.start()].count(chr(10)) + 1} has {n} figcaptions")
        if n == 1:
            children = [g.group(1).lower() for g in
                        re.finditer(r"<(figcaption|table|p|div|img|ul|ol|pre|blockquote|svg|canvas)\b",
                                    inner)]
            if children and "figcaption" in children and children[0] != "figcaption" \
                    and children[-1] != "figcaption":
                bad.append(f"{page.name}:{t[:m.start()].count(chr(10)) + 1} figcaption is neither "
                           f"first nor last child (order: {children})")
    assert not bad, "figure/figcaption content model violated (Sec 4.4.12, Sec 4.4.13):\n  " + "\n  ".join(bad)


# --------------------------------------------------------- the 80-word paragraph rule (D-505)
# `router/specs/dashboard-spec.md`, section "Low verbosity", read FULL rather than by heading:
# **"One idea per block. No paragraph over 80 words."** It is a page-wide rule, not something scoped
# to the glossary's `body` depth - which is what I checked BEFORE restructuring 19,153 words, because
# building to an assumed requirement is how tick 494 wasted a vocabulary file.
#
# THIS IS A RATCHET, NOT A CONFORMANCE TEST, AND THE DIFFERENCE IS THE POINT.
# The page does not conform: 1 paragraph is still over the limit (24 when this was written).
# Asserting conformance would fail
# today, so the choice is between deleting the rule and locking in the ground already taken. These
# ceilings are the measured state after D-505, and they may only ever go DOWN. A number here is a
# violation that has been fenced, never a target to fill up to.
#
# WHY WORDS-IN-EXCESS IS THE HEADLINE AND THE COUNT IS NOT.
# D-505 split one 19,153-word paragraph into 382 blocks. 17 of those pieces are still over 80, so the
# COUNT of offending paragraphs went UP, 8 to 24, while total words over the limit fell 20,281 to 1,729
# - a 91.5% reduction - and the worst single paragraph fell from 19,153 words to 493. A test watching
# only the count would have called a 91.5% improvement a regression. Pick the measure that tracks the
# harm, then state the one that looks bad anyway.
# Lowered at D-506 (tick 537) from 493 / 1,729 / 24, after splitting the 7 remaining whole
# multi-sentence paragraphs. The ratchet turning is the only way these numbers may move.
# Lowered again at D-528 (tick 561) from 329 / 540 / 18, and THE PREMISE THAT HAD PARKED THAT ITEM FOR
# 24 TICKS WAS FALSE. D-506 recorded that "17 are single sentences longer than 80 words", so a
# sentence split could not help and only rewording would. Measured: ZERO of the 18 were single
# sentences - they held 2 to 19 sentences each, and only 2 contained a sentence over 80 words. The fix
# was the reflow D-506 itself called mechanical and safe: 18 paragraphs became 40, not one word
# changed, added or removed. What remains is one 87-word SENTENCE, which is the editor's job.
WORST_PARAGRAPH_CEILING = 87
EXCESS_WORDS_CEILING = 7
OVER_LIMIT_COUNT_CEILING = 1


def _paragraph_word_counts(text):
    import html as _html
    out = []
    for line, inner in _paragraph_spans(text):
        if inner is None:
            continue
        out.append((line, len(_html.unescape(re.sub(r"<[^>]+>", " ", inner)).split())))
    return out


def test_paragraph_length_ratchet_never_loosens():
    """The spec's limit is 80. These ceilings record how far short of it the page still is."""
    counts = []
    for page in PAGES:
        counts.extend(_paragraph_word_counts(page.read_text(encoding="utf-8")))
    assert counts, "no paragraphs found to measure"
    over = [(ln, w) for ln, w in counts if w > 80]
    worst = max(w for _, w in counts)
    excess = sum(w - 80 for _, w in over)

    assert worst <= WORST_PARAGRAPH_CEILING, (
        f"the longest paragraph grew to {worst} words, past the {WORST_PARAGRAPH_CEILING}-word ceiling. "
        f"The spec's actual limit is 80 (dashboard-spec.md, 'Low verbosity'). Split it; do not raise this.")
    assert excess <= EXCESS_WORDS_CEILING, (
        f"words over the 80-word limit grew to {excess:,}, past the {EXCESS_WORDS_CEILING:,} ceiling. "
        f"This is the measure that tracks the harm - raising it undoes D-505.")
    assert len(over) <= OVER_LIMIT_COUNT_CEILING, (
        f"{len(over)} paragraphs exceed 80 words, past the {OVER_LIMIT_COUNT_CEILING} ceiling. "
        f"Longest offenders: {sorted(over, key=lambda x: -x[1])[:5]}")


def test_the_ratchet_is_actually_tight():
    """A ceiling far above the real value is a test that passes for years while the page rots.

    So this asserts the ceilings are still CLOSE to measured reality. If a legitimate improvement makes
    them slack, the fix is to lower them in the same commit - which is the ratchet turning, and the only
    way these numbers are allowed to move."""
    counts = []
    for page in PAGES:
        counts.extend(_paragraph_word_counts(page.read_text(encoding="utf-8")))
    over = [w for _, w in counts if w > 80]
    worst, excess = max(w for _, w in counts), sum(w - 80 for w in over)
    assert worst == WORST_PARAGRAPH_CEILING, (
        f"worst paragraph is {worst} but the ceiling says {WORST_PARAGRAPH_CEILING}. If you improved the "
        f"page, lower the ceiling to {worst} in this commit.")
    assert excess == EXCESS_WORDS_CEILING, (
        f"excess words is {excess:,} but the ceiling says {EXCESS_WORDS_CEILING:,}. If you improved the "
        f"page, lower the ceiling to {excess:,} in this commit.")


def test_no_leaked_attribute_text_is_rendered_as_content():
    """The signature of how D-487's figure died: a destroyed start tag leaves its attribute tail as text.

    `...reports of itself.4rem 0 0;padding:0">` sat on the deployed page as literal visible characters.
    A reader would have seen it; no check did. This looks for CSS-declaration syntax in text position -
    outside any tag - which is what that wreckage always looks like.

    FIRST VERSION WAS WRONG, in the way this project keeps being wrong: it stripped every tag and searched
    what was left, which put the entire contents of each `<style>` block into "text position" and flagged
    twelve perfectly correct rules in `index.html`. CSS in a stylesheet is not CSS leaking onto the page.
    The element bodies that are DATA rather than markup have to come out before the question is asked -
    the same error shape as tick 499's `<p` detector matching `<path>` and `<polygon>`."""
    for page in PAGES:
        t = page.read_text(encoding="utf-8")
        # <style> and <script> bodies are data, not markup: their text is never rendered as content
        t = re.sub(r"<(style|script)\b[^>]*>.*?</\1>", "", t, flags=re.S | re.I)
        # strip every well-formed tag; what remains is text the browser renders
        rendered = re.sub(r"<[^>]*>", "", t)
        hits = re.findall(r"[0-9a-z%.\-]+\s*(?:rem|px|em)?\s*;\s*(?:padding|margin|color|font|width)\s*:",
                          rendered, re.I)
        assert not hits, (
            f"{page.name}: CSS declaration syntax appears in TEXT position, which is the signature of a "
            f"destroyed start tag leaking its attributes onto the page: {hits[:4]}")
