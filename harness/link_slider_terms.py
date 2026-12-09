"""Make the slider's terms of art clickable into the card page, once per term per panel.

    python -P harness/link_slider_terms.py            # report only
    python -P harness/link_slider_terms.py --apply     # write dashboard/public/slider.html

WHY (D-529). `deep-clickable.md` asks for a site that is circular: every term of art opens its own
card, and no page is a dead end. The card page reached that state at D-516 (0 unresolved, 0 dead ends).
**The slider did not, and the measurement is blunt: 221,459 bytes, 507 paragraphs, and exactly ONE
`<a href>` in the whole file - a DOI.** The card page carried zero links back. So the site was a star
with the landing page at the centre, not a graph: its two content pages never referred to each other.

WHAT IT LINKS, AND WHY NOT MORE. Only the 44 terms that are ADDRESSABLE on the card page - every
`<article class="card">` id, cards and floors alike - so a link can never point at a card that does not
exist. First occurrence per panel only: a page where every instance of "exon" is blue is harder to read,
not easier, and the second link adds no destination.

WHERE IT WILL NOT TOUCH. Inside an existing `<a>`, inside `<svg>` (figure labels are positioned text,
and an anchor there moves nothing but breaks the layout), inside `<script>`, `<style>`, `<code>`,
`<h2>`/`<h3>` headings, and inside any tag's attributes. It also refuses to write unless the page's
whole word sequence is byte-identical before and after, which is the same guard
`split_long_paragraphs.py` carries - the one that makes a bulk edit of someone's prose checkable.

A NOTE ON ONE TERM. `unexplained` is a card, and it is also an ordinary English adjective; four of its
occurrences in the slider are the plain word. It is excluded by name rather than linked wrongly.
"""
import html
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SLIDER = os.path.join(ROOT, "dashboard", "public", "slider.html")
TERMS = os.path.join(ROOT, "dashboard", "public", "terms.html")
FLOORS = os.path.join(ROOT, "dashboard", "data", "floors.json")

# A card that is also an ordinary English word. Linking the adjective would send a reader to a card
# about a category they were not reading about.
EXCLUDE = {"unexplained"}
# Regions whose text is never linked, with the reason in the docstring above.
SKIP_ELEMENTS = ("svg", "script", "style", "a", "code", "h2", "h3", "title")


def addressable():
    """{display term: anchor id} for every card on the card page, plus floor aliases."""
    t = open(TERMS, encoding="utf-8").read()
    out = {}
    for m in re.finditer(r'<article class="card[^"]*" id="((?:t|f)-[a-z0-9-]+)"><?\s*'
                         r'(?:\n)?<h3><a href="#\1" class="self">([^<]+)</a>', t):
        out[html.unescape(m.group(2)).strip()] = m.group(1)
    # the same aliases the crawler uses, so prose that writes the adjective still resolves
    if os.path.exists(FLOORS):
        aliases = json.load(open(FLOORS, encoding="utf-8")).get("_aliases", {})
        for name, alts in aliases.items():
            if not isinstance(alts, list):
                continue
            for term, anchor in list(out.items()):
                if term.lower() == name.lower():
                    for a in alts:
                        out.setdefault(a, anchor)
    return {k: v for k, v in out.items() if k.lower() not in EXCLUDE}


def pattern(term):
    """Whitespace, hyphen and underscore are interchangeable between words (the D-513 bug)."""
    body = r"[\s_-]+".join(re.escape(w) for w in term.split())
    return re.compile(r"(?<![\w-])" + body + r"(?![\w-])", re.I)


def linkable_spans(fragment):
    """[(start, end)] of the text positions in fragment that may be linked."""
    spans, depth, pos, open_at = [], 0, 0, None
    for m in re.finditer(r"<(/?)([a-zA-Z][a-zA-Z0-9]*)\b[^>]*?(/?)>", fragment):
        name = m.group(2).lower()
        if depth == 0 and pos < m.start():
            spans.append((pos, m.start()))
        pos = m.end()
        if name in SKIP_ELEMENTS and not m.group(3):
            if m.group(1):
                depth = max(0, depth - 1)
                if depth == 0:
                    open_at = None
            else:
                depth += 1
                open_at = open_at or m.start()
        if depth > 0:
            pos = m.end()
    if depth == 0 and pos < len(fragment):
        spans.append((pos, len(fragment)))
    return [(a, b) for a, b in spans if b > a]


def link_panel(fragment, terms, used):
    """Link the first unused occurrence of each term inside fragment. Returns (new fragment, [terms])."""
    edits, done = [], []
    for term, anchor in sorted(terms.items(), key=lambda kv: -len(kv[0])):
        if term.lower() in used:
            continue
        hit = None
        for a, b in linkable_spans(fragment):
            m = pattern(term).search(fragment, a, b)
            if m and not any(not (m.end() <= s or m.start() >= e) for s, e, _ in edits):
                hit = m
                break
        if hit:
            edits.append((hit.start(), hit.end(), anchor))
            done.append(term)
            used.add(term.lower())
    out, last = [], 0
    for s, e, anchor in sorted(edits):
        out.append(fragment[last:s])
        out.append(f'<a class="tlink" href="/terms#{anchor}">{fragment[s:e]}</a>')
        last = e
    out.append(fragment[last:])
    return "".join(out), done


def main():
    apply_it = "--apply" in sys.argv
    src = open(SLIDER, encoding="utf-8").read()
    terms = addressable()
    print(f"  {len(terms)} addressable terms on the card page")

    panels = list(re.finditer(r'<section class="panel[^"]*" data-k="(\d+)">', src))
    print(f"  {len(panels)} panels")
    out, last, total, used_global = [], 0, 0, set()
    for i, m in enumerate(panels):
        start = m.end()
        end = panels[i + 1].start() if i + 1 < len(panels) else src.find('<div id="deck"', start)
        if end < 0:
            end = len(src)
        body = src[start:end]
        new, done = link_panel(body, terms, set())
        total += len(done)
        used_global |= {d.lower() for d in done}
        if done:
            print(f"    panel {m.group(1)}: {len(done)} linked - {', '.join(sorted(done))}")
        out.append(src[last:start])
        out.append(new)
        last = end
    out.append(src[last:])
    new_src = "".join(out)

    # CHARACTERS, not words - and the first version of this check got that wrong. Wrapping `HAP1,` as
    # `<a ...>HAP1</a>,` leaves the text identical but splits one token into two, because stripping a
    # tag leaves whitespace where the tag was. A token comparison called that a changed page and
    # refused to write. Comparing the stripped text with ALL whitespace removed is both immune to
    # re-tokenisation and stricter about what matters: not one character of the author's text may move.
    def charseq(s):
        return re.sub(r"\s+", "", html.unescape(re.sub(r"<[^>]+>", " ", s)))
    if charseq(src) != charseq(new_src):
        print("  REFUSED: the page's text changed, character for character. Nothing written.")
        return 2
    never = sorted(t for t in terms if t.lower() not in used_global)
    print(f"  {total} links added across {len(panels)} panels; "
          f"{len(terms) - len(never)} of {len(terms)} terms appear in the slider at all")
    print(f"    never mentioned in the slider ({len(never)}): {', '.join(never)}")
    print("  text identical character for character: yes")
    if not apply_it:
        print("\n  (report only; pass --apply to write)")
        return 0
    open(SLIDER, "w", encoding="utf-8", newline="").write(new_src)
    print(f"  wrote {SLIDER}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
