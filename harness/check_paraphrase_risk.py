"""Would a paraphrase check be worth building? Measure it rather than assume.

    python -P harness/check_paraphrase_risk.py            # report
    python -P harness/check_paraphrase_risk.py --verbose  # with every candidate block

WHY (D-550). The open item said the sentinel guard cannot catch a retracted claim that was REWORDED,
nor a retracted NUMBER appearing without its phrase, and my recorded default was to LEAVE IT: a guard
that flagged bare numbers would fire on every correct use. That default rested on intuition. This
measures both halves, because the project's own rule is that an absence is only worth stating for
what you looked at.

HOW. For each sentinel it scores every block of every covered file by word-overlap with the sentinel
(Jaccard over content words, which is not substring matching and so can see a rewording), and reports
the blocks that score above a threshold WITHOUT containing the phrase literally - those are the
candidate paraphrases the literal guard would miss. Separately, for each sentinel that carries a
distinctive number, it counts how many blocks contain that number without the phrase - which is the
false-positive load a number check would impose.

WHAT IT IS NOT. It is not a guard and it does not exit non-zero: word overlap finds similar SUBJECTS,
not equivalent CLAIMS, so its output is a reading list. The honest use is to decide, with counts, whether
the defect the open item describes actually occurs in this corpus.
"""
import io
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "harness"))
import check_retracted_in_records as G  # the one guard, so the file list cannot drift from it

STOP = set("""a an and are as at be been but by can cannot for from had has have in into is it its
not of on or our ours that the their them then there these this to was were what when which who with
would you your about above after all also any because before being both did do does doing down each
few how if more most no nor now only other out over own same should so some such than too under until
up very we will""".split())
THRESHOLD = 0.34
NUM = re.compile(r"\b\d+(?:[.,]\d+)+\b|\b\d{3,}\b")


def words(text):
    return {w for w in re.findall(r"[a-z0-9]+", text.lower()) if w not in STOP and len(w) > 2}


def main():
    verbose = "--verbose" in sys.argv
    pairs = G.sentinels()
    files = G.targets()
    print(f"  {len(pairs)} sentinels against {len(files)} covered files, at Jaccard >= {THRESHOLD}")

    cand, numeric_load, checked = [], {}, 0
    for rel in files:
        text = io.open(os.path.join(ROOT, rel), encoding="utf-8", errors="replace").read()
        units = G.html_blocks(text) if rel.endswith(".html") else G.blocks(text.split("\n"))
        for start, blk in units:
            raw = " ".join(blk)
            flat = G.flat(raw)
            bw = words(flat)
            if not bw:
                continue
            checked += 1
            for did, phrase, scope in pairs:
                if scope and scope not in rel.replace("\\", "/"):
                    continue
                pw = words(G.flat(phrase))
                if not pw:
                    continue
                if G.flat(phrase) in flat:
                    continue  # the literal guard already sees this one
                j = len(pw & bw) / len(pw | bw)
                if j >= THRESHOLD:
                    cand.append((round(j, 3), did, rel, start, raw.strip()[:160]))
                for n in NUM.findall(phrase):
                    if n in flat:
                        numeric_load.setdefault((did, n), []).append(f"{rel}:{start}")

    cand.sort(reverse=True)
    print(f"  scanned {checked} blocks\n")
    print(f"  CANDIDATE PARAPHRASES (similar wording, phrase absent): {len(cand)}")
    for j, did, rel, ln, snippet in (cand if verbose else cand[:12]):
        print(f"    {j:.3f}  {did}  {rel}:{ln}")
        print(f"           {snippet}")
    if not cand:
        print("    none. On this corpus, at this threshold, the literal guard misses nothing that")
        print("    word overlap can see - which is a measured statement about THIS corpus and not a")
        print("    claim that rewordings are impossible.")

    print(f"\n  NUMBER-ONLY LOAD, the cost a bare-number check would impose:")
    if not numeric_load:
        print("    no sentinel carries a distinctive number, so there is nothing to measure here.")
    for (did, n), where in sorted(numeric_load.items(), key=lambda kv: -len(kv[1])):
        print(f"    {did}  number {n}: {len(where)} blocks contain it WITHOUT the phrase")
        for w in where[:3]:
            print(f"           {w}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
