"""Split every over-80-word paragraph at SENTENCE boundaries. No word is changed, added or removed.

    python -P split_long_paragraphs.py <html file>            # report only
    python -P split_long_paragraphs.py <html file> --apply    # write

WHY (D-528). The backlog item for these 18 paragraphs (D-506) rested on a premise nobody remeasured:
"17 are single sentences longer than 80 words", so "a greedy sentence split cannot help". Measured:
ZERO of the 18 are single sentences. They hold 2 to 19 sentences each, and only 2 contain a sentence
over 80 words. So a split at sentence boundaries fixes most of them without rewording anything -
which is reflowing, the thing the item itself called mechanical and safe.

HOW IT STAYS SAFE. It splits the paragraph's INNER HTML, not its text, and a cut is taken only
between chunks whose tags are balanced - so a cut can never land inside <b>...</b> or any other
inline element. Each piece keeps the original <p>'s own attributes. A piece that is still over 80
words (a single sentence that long) is reported and left as one piece rather than cut mid-sentence.
"""
import html
import re
import sys

# A boundary is: sentence punctuation, then any number of CLOSING tags or entities (a sentence often
# ends inside <b> or with &rdquo;), then whitespace, then the next sentence - which may itself open
# with tags. Lookbehind cannot be variable-length in Python's re, so the punctuation-and-closers run
# is matched as a group and the cut is taken at the END of that group.
BOUNDARY = re.compile(
    r'[.!?](?:</[a-zA-Z][a-zA-Z0-9]*>|&[a-z]+;|["”’)])*'      # end of a sentence
    r'(?=\s+(?:<[^>]+>\s*)*(?:&[a-z]+;)?[A-Z“‘"(])'           # ... and the next one starts
)
PARA = re.compile(r'<p(?P<attrs>\b[^>]*)?>(?P<inner>.*?)</p>', re.S)
TAG = re.compile(r'<(/?)([a-zA-Z][a-zA-Z0-9]*)\b[^>]*?(/?)>')
VOID = {"br", "img", "hr", "input", "wbr", "source", "col"}


def words(fragment):
    return len(html.unescape(re.sub(r"<[^>]+>", " ", fragment)).split())


def balanced(fragment):
    """True when every tag opened in this fragment is closed in it, and nothing closes that never opened."""
    stack = []
    for close, name, selfclose in TAG.findall(fragment):
        name = name.lower()
        if name in VOID or selfclose:
            continue
        if close:
            if not stack or stack[-1] != name:
                return False
            stack.pop()
        else:
            stack.append(name)
    return not stack


# Inline elements that may be closed at a cut and reopened on the next piece. <b>A. B.</b> becomes
# <p><b>A.</b></p><p><b>B.</b></p>: same words, same rendering, one element per paragraph instead of
# one element across two. Nothing structural (a list, a table, a <details>) is ever reopened this way,
# and the worst paragraph on this page needed it - 18 of its 19 sentence boundaries sit inside a <b>.
INLINE_SAFE = {"b", "i", "em", "strong", "span", "code", "small", "abbr"}
OPEN_TAG = re.compile(r'<(?P<name>[a-zA-Z][a-zA-Z0-9]*)\b[^>]*?(?P<selfclose>/?)>')


def tag_stack(fragment, stack):
    """Apply fragment's tags to a running stack of (name, opening-tag-text). None on a stray close."""
    stack = list(stack)
    for m in re.finditer(r'<(/?)(?P<name>[a-zA-Z][a-zA-Z0-9]*)\b[^>]*?(?P<sc>/?)>', fragment):
        name = m.group("name").lower()
        if name in VOID or m.group("sc"):
            continue
        if m.group(1):
            if not stack or stack[-1][0] != name:
                return None
            stack.pop()
        else:
            stack.append((name, m.group(0)))
    return stack


def group(inner):
    """Sentence chunks greedily grouped into balanced pieces of at most 80 words."""
    cuts = [m.end() for m in BOUNDARY.finditer(inner)]
    chunks, prev = [], 0
    for c in cuts:
        chunks.append(inner[prev:c])
        prev = c
    chunks.append(inner[prev:])
    chunks = [c for c in chunks if c.strip()]

    pieces, cur, stack = [], "", []
    for ch in chunks:
        cuttable = stack is not None and all(n in INLINE_SAFE for n, _ in stack)
        if cur and cuttable and words(cur) + words(ch) > 80:
            closers = "".join(f"</{n}>" for n, _ in reversed(stack))
            openers = "".join(t for _, t in stack)
            pieces.append(cur + closers)
            cur = openers + ch.lstrip()
        else:
            cur = (cur + " " + ch).strip() if cur else ch
        if stack is not None:
            stack = tag_stack(ch, stack)
    if cur:
        pieces.append(cur)
    return pieces


def main():
    path = sys.argv[1]
    apply_it = "--apply" in sys.argv
    src = open(path, encoding="utf-8").read()

    report, out, last = [], [], 0
    for m in PARA.finditer(src):
        inner = m.group("inner")
        n = words(inner)
        if n <= 80:
            continue
        attrs = m.group("attrs") or ""
        pieces = group(inner)
        sizes = [words(p) for p in pieces]
        unsafe = [p for p in pieces if not balanced(p)]
        if unsafe or len(pieces) == 1:
            report.append(f"    LEFT ALONE  {n}w -> {sizes}  "
                          f"({'a piece would have unbalanced tags' if unsafe else 'one sentence, no cut point'})")
            continue
        report.append(f"    split       {n}w -> {sizes}")
        out.append(src[last:m.start()])
        out.append("\n".join(f"<p{attrs}>{p}</p>" for p in pieces))
        last = m.end()
    out.append(src[last:])
    new = "".join(out)

    # The split must not change one word of the page's text.
    def text(s):
        return html.unescape(re.sub(r"<[^>]+>", " ", s)).split()
    if text(src) != text(new):
        print("  REFUSED: the word sequence changed. Nothing written.")
        return 2

    print(f"  {len(report)} paragraphs over 80 words:")
    for line in report:
        print(line)
    after = [words(m.group("inner")) for m in PARA.finditer(new) if words(m.group("inner")) > 80]
    print(f"  after: {len(after)} over 80 words, excess {sum(w - 80 for w in after)}, worst "
          f"{max(after) if after else 0}; paragraphs {len(PARA.findall(src))} -> {len(PARA.findall(new))}")
    print("  word sequence identical: yes")
    if not apply_it:
        print("\n  (report only; pass --apply to write)")
        return 0
    open(path, "w", encoding="utf-8", newline="").write(new)
    print(f"  wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
