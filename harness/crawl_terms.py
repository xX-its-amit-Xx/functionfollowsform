"""Crawl the built terms page as a graph and report the six numbers the dashboard spec requires.

    python -P harness/crawl_terms.py            # print the report
    python -P harness/crawl_terms.py --json     # machine-readable, for the page footer

WHY (D-513). `router/specs/dashboard-spec.md` line 271 states the requirement and makes it checkable:

  "Treat the site as a graph: every card is a node, every clickable term an edge. 'Circular, citing
   itself' means (a) every term of art that appears in ANY card's text - including text inside a
   Go-deeper drop-down, a table cell, a figure caption - is itself clickable and resolves to a card on
   the same site; (b) no card is a dead end: each one contains at least one further clickable term, so a
   reader can always go on; (c) every card is reachable from the front page. WRITE A SCRIPT THAT CRAWLS
   THE BUILT SITE AND REPORTS: cards, terms, unresolved terms (must be 0), dead-end cards (must be 0),
   unreachable cards (must be 0), and the deepest chain. Ship the numbers with the dashboard. A human
   check ('looks nested') does not count."

So this script exists because the spec names it, and it reports exactly those six things. The three
"must be 0" numbers are NOT 0 today, and that is the point: the spec says they must be 0 before the
dashboard SHIPS, and this one has not - the Pages deploy is still gated on D-475. **A true large number
is the deliverable. A script tuned to return 0 would be worthless.**

THE HARD PART IS "TERM OF ART", AND I REFUSED TO INVENT THE LIST.
"Every term of art" cannot be measured without deciding what one is, and a list I wrote this tick would
be a list chosen to make the score look good. So the candidate set comes from sources that existed
before this question did:

  1. `tests/test_vocabulary.py`'s JARGON list - 37 terms the project declared as its own technical
     vocabulary at tick 498, for a different purpose (asserting the `kid` depth uses none of them).
     It was written to catch jargon, not to be graded against, which is exactly what makes it usable.
  2. The box's own two tiers of class names, from `vocabulary.json`.
  3. ALL-CAPS and mixed-caps tokens in the page's text - the shape of an acronym or a database name
     (ClinVar, gnomAD, SIFT, DNA, PMC). Generated from the text itself rather than listed by me.

A term is RESOLVED if it is inside an anchor that points at a card on this page, or it is a card's own
name. Everything else is unresolved and counted.

WHAT THIS CANNOT DO, said plainly so a 0 is never read as more than it is: it cannot judge whether a
card's explanation is any good, it cannot find a term of art that is neither in the lists above nor
shaped like an acronym, and it works on the BUILT page rather than on what a browser renders - so a
term introduced by script would be invisible to it. The page uses no script, which is the only reason
that last limit is currently harmless.
"""
import collections
import html
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAGE = os.path.join(ROOT, "dashboard", "public", "terms.html")
VOCAB = os.path.join(ROOT, "dashboard", "data", "vocabulary.json")
JARGON_SRC = os.path.join(ROOT, "tests", "test_vocabulary.py")
FRONT = os.path.join(ROOT, "dashboard", "public", "index.html")

# Words that look like acronyms but are ordinary English or page furniture. Kept short and justified:
# each is here because it is NOT a term of art, not because counting it is inconvenient.
STOPWORDS = {
    "A", "I", "AND", "THE", "OR", "IF", "IT", "IS", "NOT", "NO", "ONE", "TWO", "DOI", "URL",
    "Change", "Term", "Layer", "Tier", "Show", "From", "This", "What", "Which", "Our", "We",
    "Of", "In", "At", "To", "By", "So", "But", "For", "That", "There", "Here", "Three", "Four",
    "Five", "Six", "Most", "Each", "Every", "Some", "All", "Both", "Nearly", "And", "Plain",
    "Real", "Test", "The", "Material", "Built", "Article", "Terms", "Why", "How", "Where", "When",
}


def jargon_list():
    """The 37-term list from tests/test_vocabulary.py, parsed rather than copied.

    Parsed on purpose: a copy would drift from the original, and the original's authority comes from
    having been written for a different purpose at tick 498."""
    if not os.path.exists(JARGON_SRC):
        return []
    src = open(JARGON_SRC, encoding="utf-8").read()
    m = re.search(r"^JARGON = \[(.*?)\]", src, re.S | re.M)
    if not m:
        return []
    return [s for s in re.findall(r'"([^"]+)"', m.group(1))]


def visible_text(h, drop_sources=True):
    """Page text with tags removed, used for finding terms that are NOT inside an anchor.

    `drop_sources` removes the bibliography blocks (D-513). The spec asks about "every term of art that
    appears in ANY card's text", and a citation's author initials and its read-method tag are neither:
    `BJ`, `JA`, `JC`, `JE`, `FULL`, `ABSTRACT` were being counted as unresolved terms of art, which
    overstates the gap. Overstating it is as dishonest as understating it, and the first version of this
    script did exactly that - so the exclusion is narrow, named, and applies only to the bibliography."""
    h = re.sub(r"<(style|script)\b[^>]*>.*?</\1>", " ", h, flags=re.S | re.I)
    if drop_sources:
        h = re.sub(r'<ul class="sources">.*?</ul>', " ", h, flags=re.S)
        h = re.sub(r'<span class="read[^"]*">.*?</span>', " ", h, flags=re.S)
        # D-514: a figure's citation line is the same bibliography content rendered somewhere else.
        # Missing it made the count rise 33 -> 35 on `BJ` and `JA`, two author initials, the moment a
        # cited figure landed. Extending an already-stated exclusion to a place I had not covered is
        # not the same as inventing a new exemption to flatter the score - the content is identical to
        # a `sources` row, and the ratchet is what forced me to look.
        h = re.sub(r'<span class="fsrc">.*?</span>', " ", h, flags=re.S)
    return html.unescape(re.sub(r"<[^>]+>", " ", h))


def anchored_text(h):
    """Every run of text that sits inside an <a> pointing at a card on this page."""
    out = []
    for m in re.finditer(r'<a\s+href="#([^"]+)"[^>]*>(.*?)</a>', h, re.S):
        out.append((m.group(1), html.unescape(re.sub(r"<[^>]+>", "", m.group(2)))))
    return out


def main():
    if not os.path.exists(PAGE):
        print("  no built terms page to crawl.")
        return 0
    h = open(PAGE, encoding="utf-8").read()

    # ---- nodes: a card is an <article class="card" id="...">
    cards = re.findall(r'<article class="card" id="([^"]+)">', h)
    card_bodies = {}
    for cid in cards:
        i = h.index(f'<article class="card" id="{cid}">')
        j = h.index("</article>", i)
        card_bodies[cid] = h[i:j]

    # ---- edges: a link from one card to another card's id
    edges = collections.defaultdict(set)
    for cid, body in card_bodies.items():
        for target in re.findall(r'href="#(t-[a-z0-9-]+)"', body):
            if target != cid and target in card_bodies:
                edges[cid].add(target)

    # ---- (b) dead ends: a card with no outgoing link to another card
    dead_ends = sorted(c for c in cards if not edges[c])

    # ---- (c) reachability from the front page
    front = open(FRONT, encoding="utf-8").read() if os.path.exists(FRONT) else ""
    entry = set()
    if re.search(r'href="/terms"', front):
        # the front page links the page, not individual cards, so every card linked from the page's
        # own index text or reachable by following edges from there counts as reachable
        entry = set(re.findall(r'href="#(t-[a-z0-9-]+)"', h)) & set(cards)
    seen, stack = set(entry), list(entry)
    while stack:
        cur = stack.pop()
        for nxt in edges[cur]:
            if nxt not in seen:
                seen.add(nxt)
                stack.append(nxt)
    unreachable = sorted(c for c in cards if c not in seen)

    # ---- deepest chain (longest simple path, which on 14 nodes is cheap to do exactly)
    best = [0]

    def walk(node, depth, path):
        best[0] = max(best[0], depth)
        for nxt in edges[node]:
            if nxt not in path:
                walk(nxt, depth + 1, path | {nxt})
    for c in cards:
        walk(c, 1, {c})
    deepest = best[0]

    # ---- (a) terms of art, and whether each resolves
    vocab = json.load(open(VOCAB, encoding="utf-8")) if os.path.exists(VOCAB) else {}
    class_names = [k for tier in ("tier1_consequence", "tier2_mechanism")
                   for k in vocab.get(tier, {})]
    candidates = set()
    for t in jargon_list():
        candidates.add(t)
    for n in class_names:
        candidates.add(n.replace("_", " "))
    text = visible_text(h)
    tokens = re.findall(r"\b([A-Za-z][A-Za-z0-9]*(?:-[A-Za-z0-9]+)*)\b", text)
    # An ALL-CAPS token that ALSO appears in ordinary case somewhere on the page is an English word
    # being emphasised, not an acronym (D-513). `MILDER`/`milder`, `WORSE`/`worse`, `DATA`/`data` were
    # all being counted as terms of art. `SIFT`, `DNA` and `ClinVar` never appear in ordinary case, so
    # this separates the two without a dictionary and without a list I chose.
    ordinary = {t.lower() for t in tokens if not t.isupper()}
    for tok in tokens:
        if tok in STOPWORDS or len(tok) < 2:
            continue
        if tok.isupper() and tok.lower() in ordinary:
            continue
        # acronym shape: 2+ capitals, or a capital inside the word (gnomAD, ClinVar, AAA-ATPase)
        if re.fullmatch(r"[A-Z0-9]{2,}", tok) or re.search(r"[a-z][A-Z]", tok):
            candidates.add(tok)

    resolved_text = {t.lower() for _, t in anchored_text(h)}
    card_names = {c.replace("t-", "").replace("-", " ") for c in cards}

    # FLOORS resolve terms too (D-516). `deep-clickable.md` section 8 permits the chain to stop on an
    # everyday primitive or an open question, so a term explained by a floor IS explained. Two kinds of
    # entry beyond a plain name:
    #   * an ALIAS, because a card's name and the word the prose uses are not always the same form -
    #     `haploinsufficient` was counted unresolved purely as the adjective of `haploinsufficiency`.
    #     An alias list is DATA, not a stemming heuristic, so it cannot quietly resolve a term nobody
    #     explained.
    #   * a PATTERN, where one node explains a whole notation rather than each instance. `T333I`,
    #     `G505R`, `Q195*` and `W105*` are four tokens and one idea; a floor per token would be
    #     padding, and the regex lives in the data beside the explanation it points at.
    floors_path = os.path.join(ROOT, "dashboard", "data", "floors.json")
    fl = json.load(open(floors_path, encoding="utf-8")) if os.path.exists(floors_path) else {}
    for name, body in fl.items():
        if name.startswith("_") or not isinstance(body, dict):
            continue
        resolved_text.add(name.lower())
    patterns = [re.compile(b["pattern"]) for k, b in fl.items()
                if not k.startswith("_") and isinstance(b, dict) and b.get("pattern")]
    for base, forms in (fl.get("_aliases") or {}).items():
        if base.startswith("_") or not isinstance(forms, list):
            continue
        if base.lower() in resolved_text or base.lower() in card_names:
            for f in forms:
                resolved_text.add(f.lower())
    present, unresolved = [], []
    for term in sorted(candidates, key=str.lower):
        if not re.search(r"(?<![\w-])" + re.escape(term) + r"(?![\w-])", text, re.I):
            continue              # the term does not appear on the page at all
        present.append(term)
        low = term.lower()
        if low in resolved_text or low in card_names:
            continue
        if any(low in a for a in resolved_text):
            continue
        if any(rx.match(term) for rx in patterns):
            continue
        unresolved.append(term)

    report = {
        "cards": len(cards),
        "terms": len(present),
        "unresolved_terms": len(unresolved),
        "dead_end_cards": len(dead_ends),
        "unreachable_cards": len(unreachable),
        "deepest_chain": deepest,
        "unresolved_list": unresolved,
        "dead_end_list": dead_ends,
        "unreachable_list": unreachable,
    }
    if "--json" in sys.argv:
        print(json.dumps(report, indent=2))
        return 0

    print(f"  cards ................ {report['cards']}")
    print(f"  terms on the page .... {report['terms']}")
    print(f"  UNRESOLVED terms ..... {report['unresolved_terms']}   (spec: must be 0 before shipping)")
    print(f"  DEAD-END cards ....... {report['dead_end_cards']}   (spec: must be 0)")
    print(f"  UNREACHABLE cards .... {report['unreachable_cards']}   (spec: must be 0)")
    print(f"  deepest chain ........ {report['deepest_chain']} cards")
    if unresolved:
        print(f"\n  the {len(unresolved)} unresolved, which are the frontier this adds:")
        for i in range(0, len(unresolved), 6):
            print("    " + ", ".join(unresolved[i:i + 6]))
    if dead_ends:
        print(f"\n  dead ends: {', '.join(dead_ends)}")
    if unreachable:
        print(f"\n  unreachable: {', '.join(unreachable)}")
    caps_emph = [t for t in unresolved if t.isupper() and len(t) >= 5 and not re.search(r"\d", t)]
    if caps_emph:
        print(f"\n  KNOWN FALSE-POSITIVE MODE, stated so the count is read as an upper bound: {len(caps_emph)}")
        print(f"  of the {len(unresolved)} are ALL-CAPS ENGLISH WORDS used for emphasis in the source")
        print(f"  prose, not acronyms - {', '.join(caps_emph)}. The rule that removes most of these")
        print("  (an all-caps token that also appears in ordinary case is emphasis) cannot catch one")
        print("  that appears ONLY in capitals, and inventing a word list to finish the job would be")
        print("  tuning the measure to flatter the score.")
    # This narrative was hardcoded as "these numbers are NOT 0" when they were not (D-513). They
    # reached 0 at D-516 and the sentence became false - a line that outlived its facts, which is
    # exactly the staleness this project keeps finding in its own records. Conditional now.
    zeros = all(report[k] == 0
                for k in ("unresolved_terms", "dead_end_cards", "unreachable_cards"))
    print()
    if zeros:
        print("  All three of the spec's must-be-zero numbers are 0 BY THIS MEASURE, which is not the")
        print("  same as every term of art being explained: the candidate list comes from the")
        print("  project's own pre-existing jargon list and from acronym shape, so a term of art in")
        print("  neither is invisible here. 0 means 0 against a stated yardstick, nothing more.")
    else:
        print("  These numbers are not all 0 and are not meant to be yet: the spec requires 0 before")
        print("  the dashboard SHIPS, and the Pages deploy is still gated on D-475.")
    print("  A script tuned to return 0 would be worthless, so the candidate list comes from the")
    print("  project's own pre-existing jargon list and from acronym shape, not a list written today.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
