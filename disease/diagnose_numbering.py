"""Diagnose WHY ClinVar numbering disagrees with the screen's reference sequence, per gene.
Usage: python -P disease/diagnose_numbering.py <clinvar_dir> <reference_sequences.json> <gene> [gene...]
For each gene: the RefSeq transcripts ClinVar uses and how often; the best single global offset and its
match rate; and, if no single offset works, the match rate per position decile, which reveals an internal
insertion or deletion (a block that agrees followed by a block that does not).
"""
import collections, json, os, re, sys

AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
       "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V"}
PAT = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter)\)")
TX = re.compile(r"^(N[MR]_\d+)\.(\d+)")

cdir, refpath = sys.argv[1], sys.argv[2]
REF = json.load(open(refpath, encoding="utf-8"))["genes"]
for gene in sys.argv[3:]:
    seq = REF[gene]["sequence"]
    recs, tx = [], collections.Counter()
    for r in json.load(open(os.path.join(cdir, f"{gene}.clinvar.json"), encoding="utf-8"))["records"]:
        t = r["title"] or ""
        m, mt = PAT.search(t), TX.match(t)
        if mt:
            tx[mt.group(1)] += 1
        if m and f"({gene})" in t and m.group(1) in AA3:
            recs.append((int(m.group(2)), AA3[m.group(1)], mt.group(1) if mt else "?"))
    print(f"\n=== {gene}  screen seq {REF[gene]['sequence_id']} len {len(seq)} "
          f"(canonical={REF[gene]['is_canonical']}); {len(recs)} parsed ClinVar missense/nonsense")
    print("  transcripts:", tx.most_common(4))
    off = collections.Counter()
    for p, a, _ in recs:
        for d in range(-60, 61):
            if 0 < p + d <= len(seq) and seq[p + d - 1] == a:
                off[d] += 1
    print("  best global offsets (offset: n matched of %d):" % len(recs),
          [(d, n, f"{n/len(recs):.0%}") for d, n in off.most_common(4)])
    # per-transcript match rate at offset 0
    for name, _ in tx.most_common(4):
        s = [(p, a) for p, a, t in recs if t == name]
        if s:
            ok = sum(1 for p, a in s if 0 < p <= len(seq) and seq[p - 1] == a)
            print(f"    {name}: {ok}/{len(s)} = {ok/len(s):.0%} at offset 0")
    # decile profile at offset 0, to expose an internal indel
    mx = max((p for p, _, _ in recs), default=1)
    prof = []
    for i in range(10):
        lo, hi = mx * i // 10 + 1, mx * (i + 1) // 10
        s = [(p, a) for p, a, _ in recs if lo <= p <= hi]
        if s:
            ok = sum(1 for p, a in s if 0 < p <= len(seq) and seq[p - 1] == a)
            prof.append(f"{lo}-{hi}:{ok}/{len(s)}")
    print("  offset-0 match by position block:", " ".join(prof))
