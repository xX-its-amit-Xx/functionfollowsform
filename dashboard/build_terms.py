"""Generate dashboard/public/terms.html - the first deep-clickable surface, with its frontier counted.

    python -P dashboard/build_terms.py            # writes dashboard/public/terms.html
    python -P dashboard/build_terms.py --report   # prints the frontier count and writes nothing

WHY THIS EXISTS AND WHY IT IS NOT A GLOSSARY (D-511).
Part 5 of the deliverable is a deep-clickable site (D-482). Its hard part was never the deployment -
`wrangler.jsonc` is four lines - it is content at depth with sourced terms. `dashboard/data/vocabulary.json`
has held that content as DATA since tick 494, tested against the box, and nothing rendered it.

**Then reading `router/specs/deep-clickable.md` section 9 IN FULL changed what this had to be.** I had
planned a three-depth glossary page from the kid/tldr/body fields. The spec does not ask for a glossary. It
asks for a CARD with SIX layers - plain definition; real fetched examples WITH their contrasts and read
methods; the general trend as a distribution from a dataset; the outliers and the mechanism that puts them
there; the strange and the generalisable, including a principle that shows up somewhere else entirely; and a
test on an unknown case the card has not shown. Our data covers layer 1 and part of layer 5. **Shipping it
as a glossary and calling it spec-compliant would have been the exact failure of the last several ticks:
building to a requirement I had assumed from headings.**

SO THE PAGE IS BUILT THE WAY THE SPEC ITSELF SAYS AN UNFINISHED ONE SHOULD BE. Section 3: *"the page is
never finished; it has a frontier"*, *"every anchor the page does not yet answer is a frontier row, visible
to us and countable"*, and *"it must never bluff. An unanswered anchor renders as 'not yet explained' and
stays clickable."* So every layer we cannot fill says so, in those words, and the page carries its own
frontier table with the count. **The gap is measured on the page rather than asserted in a record.**

HOW EACH LAYER IS JUDGED, stated here because a generous mapping would flatter the count:
  1 plain definition            ANSWERED from `kid` + `tldr` + `body`
  2 real cited examples         FRONTIER. `ours` is one example and it is OUR OWN finding, not several
                                named instances from the literature with their contrasts and read methods.
  3 the general trend           FRONTIER. Needs a distribution computed from a named dataset.
  4 outliers and why            FRONTIER.
  5 strange and generalisable   FRONTIER, and this is the judgement call. `connotation` and `context` give
                                what the term signals and why it matters here, which is close - but the
                                spec wants the principle underneath AND a second place it appears, and we
                                have neither. Counted as unanswered deliberately: a half-filled layer
                                scored as full is how a frontier count stops being worth having.
  6 test on an unknown          FRONTIER.

NAVIGATION IS BUILT ON THE FRAGMENT, AND THAT IS A SOURCED DECISION, NOT A HABIT. The specs require deep
links to a node AND a working back button. The HTML Standard's "navigate to a fragment" algorithm fires a
push/replace navigate event with isSameDocument true and, under "push" handling, increments the history
index and appends a session history entry before finalizing a same-document navigation - so Back traverses
a fragment change. A JavaScript-only toggle creates no history entry, and Back would leave the page instead
of closing the card. Read FULL from
https://html.spec.whatwg.org/multipage/browsing-the-web.html on 2026-12-09 (plain curl; host recorded as a
working channel at D-504; no AI-ingestion notice).

ONE TENSION DECLARED RATHER THAN HIDDEN. D-507 established that a closed disclosure's contents are
specified as unreachable by find-in-page, and used a scroll region on panel 08 for that reason. Here the
spec DIRECTLY REQUIRES each layer to be *"collapsed by default, opens inline under the thing tapped and
closes on the same tap"*, so disclosures are what it asks for. The cost is real and the mitigation is that
every card's name, kid line and tldr line stay OUTSIDE the disclosure and therefore stay searchable, as
does the whole frontier table. A direct requirement outranks my inference; the cost is recorded, not
silently accepted.

No network call: the vocabulary is inlined at build time, per the dashboard spec's offline rule.
"""
import html
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "dashboard", "data", "vocabulary.json")
CARDS = os.path.join(ROOT, "dashboard", "data", "cards.json")
FLOORS = os.path.join(ROOT, "dashboard", "data", "floors.json")
OUT = os.path.join(ROOT, "dashboard", "public", "terms.html")

TIERS = [("tier1_consequence", "Tier one - what the change DID to the protein"),
         ("tier2_mechanism", "Tier two - HOW it did it")]

LAYERS = [
    (1, "Plain definition", "A sentence or two a layperson could repeat."),
    (2, "Real examples, cited, and how they differ",
     "Several named instances from the literature, each with its source and read method, and the "
     "contrasts between them. The differences are the content; a list is not."),
    (3, "The general trend", "What most cases look like, as a distribution computed from a named dataset."),
    (4, "The outliers, and why", "The cases off the trend, each with the mechanism that puts it there."),
    (5, "The strange and the generalisable",
     "What is counter-intuitive here, the principle underneath it, and one other place that same "
     "principle shows up."),
    (6, "Test yourself on an unknown",
     "A case this card has NOT shown, posed as a question, needing layers 3 to 5 together to answer."),
]

NOT_YET = "not yet explained"


def slug(name):
    return "t-" + re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")


def pretty(name):
    return name.replace("_", " ")


def esc(s):
    return html.escape(s, quote=False)


def link_terms(text, all_names, self_name):
    """Token-level clickability: any OTHER term's name appearing in this text becomes an anchor.

    Longest names first so `dominant_negative_or_toxic_gain` is not eaten by `dominant_negative`. Matching
    is on the human-readable form, case-insensitive, at word boundaries, and each name is linked once -
    a paragraph that links the same word six times is noise, not navigation.

    CARD TEXT IS AUTHORED HTML AND IS NO LONGER ESCAPED (D-531). This function used to run `esc()` over
    the whole block, so every `<b>` an author wrote in `cards.json` reached the reader as the literal
    characters `<b>`, and `&mdash;` as `&amp;mdash;`. **Three finished cards shipped that way for 20
    ticks** - 153 escaped bold tags on the live page - because every test here checked structure,
    citations and closure, and none checked whether the markup RENDERED. The blocks are our own file,
    not user input; `tests/test_terms_page.py` now asserts a tag whitelist on that file and zero
    escaped tags on the page, which is the pair of checks that makes not escaping safe.

    One consequence: with live markup, a term name can occur INSIDE a tag (`href="#t-loss-of-function"`).
    Linking there would produce broken HTML, so matches inside a tag are skipped."""
    out = text
    done = set()
    for name in sorted(all_names, key=len, reverse=True):
        if name == self_name or name in done:
            continue
        # D-513: this matched only the space form, `loss of function`, while the prose almost always
        # writes `loss-of-function`. The result was ZERO card-to-card links on the whole page - every
        # card a dead end - and the crawler the spec asked for is what found it. Separators are now
        # interchangeable: space, hyphen or underscore.
        human = r"[\s_-]+".join(re.escape(w) for w in pretty(name).split())
        # `>` was in this lookbehind to keep a link out of a tag, back when the text arrived escaped.
        # With live markup (D-531) that guard became a bug: a term written immediately after `<b>` is
        # preceded by `>`, so EVERY bold lead-in term went unlinked and four cards became dead ends
        # again - the D-513 failure, by a different route. The tag-span check below is the real guard.
        pat = re.compile(r"(?<![\w-])(" + human + r")(?![\w-])", re.I)
        tags = [(t.start(), t.end()) for t in re.finditer(r"<[^>]*>", out)]
        m = next((x for x in pat.finditer(out)
                  if not any(a <= x.start() < b for a, b in tags)), None)
        if not m:
            continue
        out = out[:m.start()] + f'<a href="#{slug(name)}">{m.group(1)}</a>' + out[m.end():]
        done.add(name)
    return out


def read_tag(read):
    """A source's read method, rendered so it travels with the claim rather than sitting in a footnote.

    `teach-it`: a finding specific to one paper can never be stronger than the read of that paper, so a
    FULL read and an ABSTRACT read must not look the same on the page."""
    strong = read in ("FULL", "PART", "SCAN", "OWN-COMPUTATION")
    cls = "read strong" if strong else "read weak"
    return f'<span class="{cls}">{esc(read)}</span>'


def figure_svg(fig, sources):
    """Draw a grouped bar chart as inline SVG, from the numbers in `cards.json`.

    WHY GENERATED RATHER THAN DRAWN (D-514). `dashboard-spec.md`: *"Prefer a diagram, chart or small
    interactive to prose wherever the content allows it"*, and *"Real data only. Every number traceable
    to a named source, cited under the figure."* A hand-drawn SVG would hold a second copy of the
    numbers that could drift from the prose beside it - D-324's two-files-one-truth. So the bars are
    computed from the same JSON the sentences are, and a test asserts the rendered labels match it.

    NO FIXED WIDTH, A viewBox, AND NO HEIGHT ATTRIBUTE, which is deliberate and sourced. CSS Images
    Module Level 3 section 4.3.1: *"If the specified size is only a width or height (but not both) then
    the concrete object size is given that specified width or height. The other dimension is calculated
    as follows: If the object has a natural aspect ratio, the missing dimension of the concrete object
    size is calculated using that aspect ratio and the present dimension."* A viewBox supplies that
    ratio, so width:100% plus height:auto scales the figure on a phone without any media query.
    Colours come from the page's CSS variables so it works in both themes."""
    groups, series = fig["groups"], fig["series"]
    vmax = max(v for s in series for v in s["values"])
    top = (int(vmax) + 1) if vmax == int(vmax) else (int(vmax) + 1)
    W, H, PAD_L, PAD_B, PAD_T = 320, 190, 34, 46, 14
    plot_w, plot_h = W - PAD_L - 8, H - PAD_B - PAD_T
    gw = plot_w / len(groups)
    bw = gw / (len(series) + 1)
    bars, labels = [], []
    fills = ["var(--accent)", "var(--dim)"]
    for gi, g in enumerate(groups):
        for si, s in enumerate(series):
            v = s["values"][gi]
            h = plot_h * v / top
            x = PAD_L + gi * gw + bw * (si + 0.5)
            y = PAD_T + plot_h - h
            bars.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bw:.1f}" height="{h:.1f}" '
                        f'fill="{fills[si % 2]}" rx="1.5"/>')
            bars.append(f'<text x="{x + bw / 2:.1f}" y="{y - 3:.1f}" text-anchor="middle" '
                        f'font-size="8.5" fill="currentColor">{v}</text>')
        labels.append(f'<text x="{PAD_L + gi * gw + gw / 2:.1f}" y="{H - PAD_B + 13:.1f}" '
                      f'text-anchor="middle" font-size="8.5" fill="currentColor">{esc(g)}</text>')
    ticks = []
    for k in range(top + 1):
        y = PAD_T + plot_h - plot_h * k / top
        ticks.append(f'<line x1="{PAD_L}" y1="{y:.1f}" x2="{W - 8}" y2="{y:.1f}" '
                     f'stroke="var(--line)" stroke-width="0.5"/>')
        ticks.append(f'<text x="{PAD_L - 4}" y="{y + 3:.1f}" text-anchor="end" font-size="7.5" '
                     f'fill="var(--dim)">{k}</text>')
    legend = "".join(
        f'<rect x="{PAD_L + i * 118}" y="{H - 14}" width="8" height="8" fill="{fills[i % 2]}" rx="1.5"/>'
        f'<text x="{PAD_L + i * 118 + 11}" y="{H - 7}" font-size="8" fill="currentColor">'
        f'{esc(s["label"])}</text>'
        for i, s in enumerate(series))
    src = sources[fig.get("source_index", 0)] if sources else None
    cite = ""
    if src:
        doi = (f' <a href="https://doi.org/{esc(src["doi"])}">doi:{esc(src["doi"])}</a>'
               if src.get("doi") else "")
        cite = f'{read_tag(src["read"])}{esc(src["cite"])}{doi}'
    return (
        f'<figure class="chart">'
        f'<svg viewBox="0 0 {W} {H}" role="img" width="100%" '
        f'aria-label="{esc(fig["title"])}. {esc(fig["unit"])}.">'
        f'<title>{esc(fig["title"])}</title>'
        f'{"".join(ticks)}{"".join(bars)}{"".join(labels)}{legend}'
        f'<text x="{PAD_L - 4}" y="{PAD_T - 5}" font-size="7.5" fill="var(--dim)">'
        f'{esc(fig["unit"])}</text>'
        f'</svg>'
        f'<figcaption><b>{esc(fig["title"])}.</b> {esc(fig["caption"])}'
        f'<span class="fsrc">{cite}</span></figcaption>'
        f'</figure>')


def panel_link(text):
    """Turn "panel 08" in a source note into a link to that panel of the slider (D-529).

    Our own measurements are cited as "published on the dashboard's panel 08", and until the slider
    had addressable panels there was nowhere for that to point: the card page carried ZERO links back
    to the findings its cards are built from. Each panel now has `id="pNN"`, so the citation can be
    the link. Only a two-digit panel number is matched, and only up to the 15 panels that exist.
    """
    def one(m):
        n = int(m.group(2))
        if n > 14:
            return m.group(0)
        return f'{m.group(1)}<a class="toslider" href="/slider#p{n:02d}">{m.group(2)}</a>'
    return re.sub(r"(panel\s)(\d{2})\b", one, text)


def sources_block(sources):
    rows = []
    for s in sources:
        doi = (f' <a href="https://doi.org/{esc(s["doi"])}">doi:{esc(s["doi"])}</a>'
               if s.get("doi") else "")
        note = (f' <span class="snote">{panel_link(esc(s["note"]))}</span>'
                if s.get("note") else "")
        rows.append(f'<li>{read_tag(s["read"])} {esc(s["cite"])}{doi}{note}</li>')
    return f'<ul class="sources">{"".join(rows)}</ul>'


def layer_content(n, term, card):
    """What we can honestly put in layer n, or None meaning frontier. See the module docstring.

    Layer 1 is always answerable from the vocabulary. Layers 2-6 come from `cards.json` and only when
    that file actually carries them - D-512. A term absent from cards.json keeps its frontier rows,
    which is the point: the count must fall only when real content lands."""
    if n == 1:
        return {"blocks": [term["tldr"]] + list(term.get("body") or []), "sources": []}
    if not card:
        return None
    entry = card.get(str(n))
    if not entry or not entry.get("blocks"):
        return None
    return entry


def crawl_footer(stats):
    """The closure numbers, ON the page. `dashboard-spec.md` line 271: "Ship the numbers with the
    dashboard. A human check ('looks nested') does not count." So they are published, including the
    three that must be 0 and are not - because a page that hides its own score is the bluff the
    deep-clickable spec forbids, one level up."""
    if not stats:
        return ('<p><b>Closure not yet measured.</b> Run <code>harness/crawl_terms.py</code> and '
                'rebuild with <code>--with-crawl</code> to publish the numbers.</p>')
    must_zero = ("unresolved_terms", "dead_end_cards", "unreachable_cards")
    cells = []
    for k, label in (("cards", "cards"), ("terms", "terms of art on the page"),
                     ("unresolved_terms", "unresolved terms"),
                     ("dead_end_cards", "dead-end cards"),
                     ("unreachable_cards", "unreachable cards"),
                     ("deepest_chain", "deepest chain")):
        v = stats[k]
        flag = ""
        if k in must_zero:
            flag = (' <em class="ny">must be 0</em>' if v else ' <em class="ny">0 &#10003;</em>')
        cells.append(f"<tr><td>{esc(label)}</td><td><b>{v}</b>{flag}</td></tr>")
    all_zero = all(stats[k] == 0 for k in must_zero)
    lead = (
        '<p><b>Closure, measured rather than asserted.</b> The spec treats this site as a graph and '
        'requires three of these to be zero before it ships. <b>All three are zero &mdash; by this '
        'measure</b>, which is not the same as every term of art being explained: the candidate list '
        'comes from this project\'s own pre-existing jargon list and from acronym shape, so a term in '
        'neither is invisible to the count. Zero against a stated yardstick, nothing more.</p>'
        if all_zero else
        '<p><b>Closure, measured rather than asserted.</b> The spec treats this site as a graph and '
        'requires three of these to be zero before it ships. They are not, and publishing them is the '
        'point: a page that hides its own score is a bluff one level up.</p>')
    return (
        lead +
        f'<table>{"".join(cells)}</table>'
        '<p>Counted by <code>harness/crawl_terms.py</code> against this built page. The unresolved '
        'count is an <b>upper bound</b>: its candidate list comes from the project\'s own pre-existing '
        'jargon list and from acronym shape, and a handful of entries are capitalised English words '
        'used for emphasis rather than terms of art. The script names them when it runs.</p>')


def build(stats=None):
    v = json.load(open(DATA, encoding="utf-8"))
    crawl_html = crawl_footer(stats)
    cardsrc = json.load(open(CARDS, encoding="utf-8")) if os.path.exists(CARDS) else {}
    all_names = [k for tier, _ in TIERS for k in v[tier]]
    cards, frontier = [], []

    for tier_key, tier_label in TIERS:
        cards.append(f'<h2 class="tier">{esc(tier_label)}</h2>')
        for name in v[tier_key]:
            term = v[tier_key][name]
            sid = slug(name)
            parts = [f'<article class="card" id="{sid}">',
                     f'<h3><a href="#{sid}" class="self">{esc(pretty(name))}</a>'
                     f'<code class="raw">{esc(name)}</code></h3>',
                     f'<p class="kid">{link_terms(term["kid"], all_names, name)}</p>']
            card = cardsrc.get(name)
            for n, title, want in LAYERS:
                body = layer_content(n, term, card)
                lid = f"{sid}-L{n}"
                if body:
                    inner = ""
                    if body.get("intro"):
                        inner += f'<p class="lintro">{link_terms(body["intro"], all_names, name)}</p>'
                    for b in body["blocks"]:
                        # a block may already be markup (a nested disclosure for layer 6's answer)
                        inner += b if b.lstrip().startswith("<details") else \
                            f'<p>{link_terms(b, all_names, name)}</p>'
                    if body.get("figure"):
                        inner += figure_svg(body["figure"], body.get("sources") or [])
                    if body.get("sources"):
                        inner += sources_block(body["sources"])
                    parts.append(
                        f'<details class="layer answered" id="{lid}">'
                        f'<summary><span class="ln">{n}</span>{esc(title)}</summary>'
                        f'<div class="lb">{inner}</div></details>')
                else:
                    frontier.append((pretty(name), n, title, lid))
                    parts.append(
                        f'<details class="layer frontier" id="{lid}">'
                        f'<summary><span class="ln">{n}</span>{esc(title)}'
                        f'<em class="ny">{NOT_YET}</em></summary>'
                        f'<div class="lb"><p class="ny-body"><b>{NOT_YET}.</b> This layer stays clickable '
                        f'and stays counted. What it needs: {esc(want)}</p></div></details>')
            # what we DO have that is not yet a layer, shown rather than discarded
            extra = []
            for f, lbl in (("connotation", "What it signals, and who says it"),
                           ("context", "Why it matters in this box"),
                           ("ours", "Our own worked instance")):
                if (term.get(f) or "").strip():
                    extra.append(f'<p><b>{esc(lbl)}.</b> '
                                 f'{link_terms(term[f], all_names, name)}</p>')
            # "No card is a dead end: each one contains at least one further clickable term, so a
            # reader can always go on" (dashboard-spec line 271). D-513: eight cards had no outgoing
            # edge, so each got ONE TRUE DISTINCTION from a named sibling - which is the "how they
            # differ" the spec values, not a link added to satisfy a counter.
            if card and (card.get("related") or "").strip():
                parts.append('<details class="layer related"><summary><span class="ln">&rarr;</span>'
                             'Nearest neighbours, and how this differs</summary>'
                             f'<div class="lb"><p>'
                             f'{link_terms(card["related"], all_names, name)}</p></div></details>')
            if extra:
                parts.append('<details class="layer partial"><summary><span class="ln">+</span>'
                             'Material we have that is not yet one of the six layers'
                             '<em class="ny">partial</em></summary>'
                             f'<div class="lb">{"".join(extra)}</div></details>')
            parts.append("</article>")
            cards.append("\n".join(parts))

    # ---- floors: where the chain is ALLOWED to stop (deep-clickable section 8)
    floorsrc = json.load(open(FLOORS, encoding="utf-8")) if os.path.exists(FLOORS) else {}
    floor_names = [k for k in floorsrc if not k.startswith("_")]
    floor_cards = []
    for fname in sorted(floor_names, key=str.lower):
        f = floorsrc[fname]
        fid = "f-" + re.sub(r"[^a-z0-9]+", "-", fname.lower()).strip("-")
        kind = "an open question" if f.get("floor") == "open_question" else "an everyday primitive"
        src = ""
        if f.get("source"):
            src = sources_block([f["source"]])
        floor_cards.append(
            f'<article class="card floor" id="{fid}">'
            f'<h3><a href="#{fid}" class="self">{esc(fname)}</a>'
            f'<em class="ny">floor &mdash; {kind}</em></h3>'
            f'<p class="kid">{link_terms(f["kid"], all_names, fname)}</p>'
            f'<details class="layer related"><summary><span class="ln">&rarr;</span>'
            f'Why it matters here</summary><div class="lb"><p>'
            f'{link_terms(f["why"], all_names, fname)}</p>{src}</div></details>'
            f'</article>')

    rows = "\n".join(
        f'<tr><td><a href="#{lid}">{esc(nm)}</a></td><td>{n}</td><td>{esc(title)}</td></tr>'
        for nm, n, title, lid in frontier)
    total = len(all_names) * len(LAYERS)
    answered = total - len(frontier)

    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Terms, to the depth we actually have - function follows form</title>
<style>
:root{{--bg:#0f1115;--fg:#e8e8ea;--dim:#9aa0a8;--line:#2e3238;--stage:#161920;--accent:#6ea8fe}}
@media (prefers-color-scheme:light){{:root{{--bg:#fff;--fg:#14161a;--dim:#5b6169;--line:#d8dce1;
--stage:#f5f6f8;--accent:#1b57c4}}}}
*{{box-sizing:border-box}}
body{{margin:0;padding:18px 16px 56px;background:var(--bg);color:var(--fg);
font:16px/1.55 system-ui,-apple-system,sans-serif;overflow-wrap:break-word}}
main{{max-width:72ch;margin:0 auto}}
h1{{font-size:1.5rem;line-height:1.25;margin:0 0 .35em}}
.lede{{color:var(--dim);margin:0 0 1.4em}}
h2.tier{{font-size:1.05rem;margin:2em 0 .6em;padding-bottom:.3em;border-bottom:1px solid var(--line)}}
.card{{background:var(--stage);border:1px solid var(--line);border-radius:12px;
padding:13px 14px;margin:0 0 14px}}
.card:target{{outline:2px solid var(--accent);outline-offset:3px}}
.card.floor{{border-style:dashed}}
.card h3{{font-size:1.02rem;margin:0 0 .35em;display:flex;gap:.5em;align-items:baseline;flex-wrap:wrap}}
.card h3 a.self{{color:var(--fg);text-decoration:none}}
.card h3 a.self:hover{{text-decoration:underline}}
code.raw{{font:0.74rem/1 ui-monospace,monospace;color:var(--dim)}}
p.kid{{margin:0 0 .7em}}
a{{color:var(--accent)}}
details.layer{{border-top:1px solid var(--line);padding:.42em 0}}
details.layer>summary{{cursor:pointer;list-style:none;display:flex;gap:.55em;align-items:baseline;
font-size:.9rem}}
details.layer>summary::-webkit-details-marker{{display:none}}
details.layer>summary::after{{content:"+";margin-left:auto;color:var(--accent);
font:700 .95rem/1 ui-monospace,monospace}}
details.layer[open]>summary::after{{content:"\\2212"}}
.ln{{font:700 .72rem/1.5 ui-monospace,monospace;color:var(--dim);min-width:1.1em}}
em.ny{{font-style:normal;font-size:.72rem;color:var(--dim);border:1px solid var(--line);
border-radius:999px;padding:.1em .5em}}
.lb{{padding:.45em 0 .25em}}
.lb p{{margin:0 0 .5em}}
.ny-body{{color:var(--dim)}}
p.lintro{{color:var(--dim)}}
ul.sources{{list-style:none;padding:0;margin:.6em 0 0;border-top:1px dashed var(--line)}}
ul.sources li{{font-size:.79rem;color:var(--dim);padding:.42em 0;border-bottom:1px dashed var(--line)}}
.read{{font:700 .66rem/1 ui-monospace,monospace;border-radius:3px;padding:.2em .4em;margin-right:.4em;
white-space:nowrap}}
.read.strong{{background:#1f6f43;color:#fff}}
.read.weak{{background:#6b5b16;color:#fff}}
.snote{{display:block;margin-top:.2em;opacity:.85}}
a.toslider{{color:var(--link,#63b3ff);text-decoration:underline;text-decoration-style:dotted;text-underline-offset:2px}}
a.toslider:hover,a.toslider:focus-visible{{text-decoration-style:solid}}
details.inner{{border:1px solid var(--line);border-radius:8px;padding:.4em .6em;margin:.5em 0 0}}
figure.chart{{margin:.7em 0 .4em;padding:0}}
figure.chart svg{{max-width:100%;height:auto;display:block;color:var(--fg)}}
figure.chart figcaption{{font-size:.78rem;color:var(--dim);margin-top:.35em}}
.fsrc{{display:block;margin-top:.3em}}
details.inner>summary{{cursor:pointer;font-size:.85rem;font-weight:600}}
table{{width:100%;border-collapse:collapse;font-size:.86rem;margin:.6em 0 0}}
th,td{{text-align:left;padding:.32em .5em;border-bottom:1px solid var(--line);vertical-align:top}}
th{{color:var(--dim);font-weight:600}}
.count{{background:var(--stage);border:1px solid var(--line);border-radius:12px;padding:12px 14px;
margin:0 0 18px}}
.count b{{font-size:1.35rem}}
footer{{color:var(--dim);font-size:.8rem;margin-top:2.2em;border-top:1px solid var(--line);
padding-top:.9em}}
</style></head><body><main>

<h1>Terms, to the depth we actually have</h1>
<p class="lede">Every term the box scores on, as a card. The cards are not finished, and the page says
where it stops rather than reading as if it were complete.</p>
<p class="lede"><a class="toslider" href="/slider">&larr; the findings these cards were built from</a>
&mdash; and every card's own measurement links to the exact panel it was published on.</p>

<div class="count">
<p style="margin:0 0 .4em"><b>{answered} of {total}</b> card layers are answered.
<b>{len(frontier)}</b> are the frontier.</p>
<p style="margin:0 0 .4em;color:var(--dim)">The spec this is built to asks for six layers per term: a
plain definition, real cited examples with their contrasts, the general trend as a distribution from a
named dataset, the outliers and the mechanism behind them, the strange-and-generalisable with a
principle that appears elsewhere too, and a test on a case the card has not shown.</p>
<p style="margin:0 0 .4em;color:var(--dim)">Any layer that cannot be filled says <em>{NOT_YET}</em>
and stays clickable, because a page that bluffs is worse than one that is visibly unfinished. As of
2026-12-09 there are none left to mark.</p>
<p style="margin:0;color:var(--dim)">That means every layer is answered <b>to this page's own
standard</b>, with each claim's source and read method beside it. It does not mean the mechanisms are
settled: several cards say in their own text which claim is an inference, whose read was only an
abstract, and what our own screen cannot see.</p>
</div>

{chr(10).join(cards)}

<h2 class="tier">Floors &mdash; where the chain is allowed to stop</h2>
<p style="color:var(--dim);margin:0 0 .45em">{len(floor_names)} terminal nodes. The spec permits exactly
two kinds of ending: <b>an everyday primitive</b>, something you can see, touch or have met before, and
<b>an open question</b>, which it calls the most valuable leaf on the page.</p>
<p style="color:var(--dim);margin:0 0 .6em">Anything else that stops is a defect &mdash; a term
explained with another unexplained term, or a sentence that restates the word. <b>Floors are not
frontier rows:</b> demanding six layers of an ending would be the circularity the spec warns against,
and would inflate the count with rows nobody intends to fill.</p>
{chr(10).join(floor_cards)}

<h2 class="tier">The frontier, counted</h2>
<p style="color:var(--dim);margin:0 0 .5em">{len(frontier)} unanswered layers across
{len(all_names)} terms. Each links to the card it belongs to.</p>
<table><thead><tr><th>Term</th><th>Layer</th><th>What is missing</th></tr></thead>
<tbody>
{rows}
</tbody></table>

<footer>
{crawl_html}
<p>Terms and their two tiers come from the box's own <code>public.json</code>; the tier-one list is drawn
from the Monarch Initiative's DisMech table under CC-BY 4.0. The explanations are ours.
<b>This page is not an answer key</b> - it carries no held-out case identifier and no held-out
measurement, and a test asserts that.</p>
<p>Article metadata and full text for the cited literature were retrieved from <b>PubMed</b> and
<b>PubMed Central</b>; every citation carries its DOI as a link, and its read method as a tag, because a
claim can never be stronger than the read behind it.</p>
<p>Built by <code>dashboard/build_terms.py</code> from <code>dashboard/data/vocabulary.json</code>
and <code>dashboard/data/cards.json</code>.
Navigation is plain fragment links, so deep links and the browser Back button both work without
scripting; the page needs no network call.</p>
</footer>
</main></body></html>
"""
    return page, frontier, answered, total


def crawl_stats():
    """Run the crawler against the page on disk and return its numbers.

    TWO-PASS, AND CONVERGENCE IS CHECKED RATHER THAN ASSUMED. The crawler reads the built page and the
    page publishes the crawler's numbers, which looks circular. It is not, because the footer's numbers
    are neither card text nor terms of art, so they cannot change what the crawler counts. `--with-crawl`
    writes the page, crawls it, writes it again with the numbers, and then crawls a THIRD time and
    asserts the numbers are identical. If they ever differ, the build fails rather than publishing a
    figure that disagrees with itself."""
    import importlib.util
    path = os.path.join(ROOT, "harness", "crawl_terms.py")
    spec = importlib.util.spec_from_file_location("crawl_terms", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    saved, sys.argv[:] = sys.argv[:], ["crawl_terms", "--json"]
    try:
        import io
        import contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            mod.main()
        return json.loads(buf.getvalue())
    finally:
        sys.argv[:] = saved


def main():
    if "--with-crawl" in sys.argv:
        page, frontier, answered, total = build()
        open(OUT, "w", encoding="utf-8", newline="").write(page)
        first = crawl_stats()
        page, frontier, answered, total = build(first)
        open(OUT, "w", encoding="utf-8", newline="").write(page)
        second = crawl_stats()
        keys = ("cards", "terms", "unresolved_terms", "dead_end_cards",
                "unreachable_cards", "deepest_chain")
        if {k: first[k] for k in keys} != {k: second[k] for k in keys}:
            print("  REFUSING: the published numbers do not match a fresh crawl of the page they are on.")
            print(f"    pass 1: {{{', '.join(f'{k}={first[k]}' for k in keys)}}}")
            print(f"    pass 2: {{{', '.join(f'{k}={second[k]}' for k in keys)}}}")
            return 1
        print(f"  terms page: {answered} of {total} layers answered, {len(frontier)} frontier rows")
        print("  closure (published on the page, convergence verified): "
              + ", ".join(f"{k}={second[k]}" for k in keys))
        print(f"  wrote {os.path.relpath(OUT, ROOT)} ({len(page):,} bytes)")
        return 0

    page, frontier, answered, total = build(crawl_stats() if os.path.exists(OUT) else None)
    print(f"  terms page: {answered} of {total} layers answered, {len(frontier)} frontier rows")
    by_layer = {}
    for _, n, title, _ in frontier:
        by_layer[n] = by_layer.get(n, 0) + 1
    for n in sorted(by_layer):
        print(f"    layer {n}: {by_layer[n]} unanswered")
    if "--report" in sys.argv:
        print("  (report only; nothing written)")
        return 0
    open(OUT, "w", encoding="utf-8", newline="").write(page)
    print(f"  wrote {os.path.relpath(OUT, ROOT)} ({len(page):,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
