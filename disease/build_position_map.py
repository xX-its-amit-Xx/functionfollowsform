"""Build an exact ClinVar-position -> screen-position map by ALIGNING the RefSeq protein ClinVar numbers
along against the reference sequence the screen numbers along.
Usage: python -P disease/build_position_map.py <refseq_proteins.json> <reference_sequences.json> <out.json>

Method: difflib.SequenceMatcher on the two amino-acid strings. The matching blocks it returns are exactly
the stretches that are identical in both; within a block the offset is constant, and between blocks the
offset steps by the size of the insertion or deletion. A ClinVar position that falls INSIDE an inserted
stretch (present in the RefSeq protein but absent from the screen's isoform) has NO screen position at all,
and the map records it as unmappable rather than guessing a nearby residue.
Output per gene per transcript: a list of [refseq_start, refseq_end, offset] blocks, plus a self-test
reporting the fraction of positions that map to an identical amino acid (which must be 1.0 by construction).
"""
import difflib, json, sys

refseq = json.load(open(sys.argv[1], encoding="utf-8"))
REF = json.load(open(sys.argv[2], encoding="utf-8"))["genes"]

out = {}
for gene_key, txs in refseq.items():
    gene = "".join(c for c in gene_key if not c.isdigit()) if gene_key not in REF else gene_key
    gene = gene_key if gene_key in REF else gene.rstrip("b")
    if gene not in REF:
        print(f"SKIP {gene_key}: no screen reference", file=sys.stderr)
        continue
    screen = REF[gene]["sequence"]
    for acc, info in txs.items():
        rs = info["sequence"]
        sm = difflib.SequenceMatcher(None, rs, screen, autojunk=False)
        # MIN_BLOCK guards against coincidental short matches. Two isoforms that genuinely diverge (KRAS 4A
        # vs 4B share residues 1-150 then differ completely) otherwise produce a scatter of 1-3 residue
        # "matches" in the divergent tail, and a variant mapped through one of those would land on an
        # unrelated residue. Positions not inside a long block are reported unmappable, which is the
        # truthful answer: that part of the protein has no counterpart in the sequence our screen counts along.
        MIN_BLOCK = 10
        blocks = [[i + 1, i + n, (j - i)] for i, j, n in sm.get_matching_blocks() if n >= MIN_BLOCK]
        # self-test: every position inside a block must carry the same amino acid in both sequences
        tested = ok = 0
        for s, e, off in blocks:
            for p in range(s, e + 1):
                tested += 1
                q = p + off
                if 0 < q <= len(screen) and rs[p - 1] == screen[q - 1]:
                    ok += 1
        covered = sum(e - s + 1 for s, e, _ in blocks)
        rec = out.setdefault(gene, {})
        rec[acc] = {
            "refseq_protein": info["protein_id"], "refseq_len": len(rs),
            "screen_sequence_id": REF[gene]["sequence_id"], "screen_len": len(screen),
            "blocks": blocks, "n_blocks": len(blocks),
            "mappable_positions": covered, "unmappable_positions": len(rs) - covered,
            "selftest": f"{ok}/{tested}", "selftest_frac": round(ok / tested, 6) if tested else 0.0,
            "offsets_used": sorted({off for _, _, off in blocks}),
        }
        print(f"{gene:9s} {acc:14s} {info['protein_id']:16s} refseq {len(rs):5d} vs screen {len(screen):5d} "
              f"| {len(blocks)} block(s), offsets {sorted({o for _,_,o in blocks})}, "
              f"mappable {covered}/{len(rs)}, selftest {ok}/{tested}")
json.dump(out, open(sys.argv[3], "w", encoding="utf-8"), indent=1)
print("wrote", sys.argv[3])
