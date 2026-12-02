#!/usr/bin/env python
"""Q2 / Track 2 shared library: build human-referenced alignments and state their depth.

Every function here is deliberately boring and deterministic.  Nothing in this
file fetches anything; it reads the caches written by Q2-fetch_compara.py and
Q2-fetch_pfam.py.

THE ONE IDEA THAT MATTERS
  An alignment is only usable as a per-residue statement if you know, for each
  residue of OUR reference sequence, which alignment column it is.  Compara's
  human row is Ensembl's representative protein and Pfam's coordinates are
  UniProt-canonical; for BRCA1, HNRNPU, NF1 and PELP1 the screen counts along a
  DIFFERENT sequence (D-300).  So every alignment is mapped onto the screen
  reference by an explicit sequence-to-sequence diff, and positions with no
  column are recorded as having no column rather than being shifted onto a
  neighbour.  A shifted residue is a wrong answer that no score would reveal.

MAPPING METHOD, stated because it is an assumption
  difflib.SequenceMatcher(autojunk=False).get_matching_blocks() between the two
  amino-acid strings.  This finds maximal exactly-matching blocks, so inside a
  block the characters are identical BY CONSTRUCTION, and the honest output is
  the set of positions left outside every block.  autojunk=False is not
  optional: with the default, difflib discards characters that occur in more
  than 1% of a string longer than 200 characters, which for a protein means it
  throws away the commonest amino acids.
  This is a diff, not a gapped Needleman-Wunsch alignment: it will NOT align a
  diverged region, only exactly identical blocks.  That is the right instrument
  for comparing two sequences of the SAME protein (isoforms differ by whole
  exons, not by point substitutions) and the wrong instrument for comparing two
  species.  Cross-species work is done by Compara and Pfam, not here.
"""
import difflib
import gzip
import json
import os
import re

import numpy as np

AA = set("ACDEFGHIKLMNPQRSTVWY")

# D-300: the four genes whose screen numbering is NOT UniProt canonical.
EXPECTED_SEQUENCE_ID = {
    "BRCA1": "P38398-7",
    "HNRNPU": "Q00839-2",
    "NF1": "P21359-2",
    "PELP1": "ENSP00000301396",
}
# D-300, recorded so a silent substitution of the canonical sequence cannot pass.
EXPECTED_LENGTHS = {
    "BRCA1": (1884, 1863),
    "HNRNPU": (806, 825),
    "NF1": (2818, 2839),
    "PELP1": (1180, 1130),
}

# Ordered clade list, checked against the NCBI lineage returned by Ensembl
# /taxonomy/classification.  First match wins, so the list is ordered from
# narrow to broad.  This is a COMPUTED label, not an observation.
CLADE_ORDER = [
    ("Primates", "primates"),
    ("Rodentia", "rodents"),
    ("Lagomorpha", "rodents"),
    ("Chiroptera", "bats"),
    ("Carnivora", "carnivores"),
    ("Cetartiodactyla", "ungulates"),
    ("Artiodactyla", "ungulates"),
    ("Perissodactyla", "ungulates"),
    ("Eulipotyphla", "eulipotyphla"),
    ("Afrotheria", "afrotheria"),
    ("Xenarthra", "xenarthra"),
    ("Metatheria", "marsupials"),
    ("Marsupialia", "marsupials"),
    ("Monotremata", "monotremes"),
    ("Mammalia", "mammals_other"),
    ("Aves", "birds"),
    ("Crocodylia", "crocodilians"),
    ("Testudines", "turtles"),
    ("Lepidosauria", "lepidosaurs"),
    ("Squamata", "lepidosaurs"),
    ("Amphibia", "amphibians"),
    ("Coelacanthiformes", "coelacanth"),
    ("Dipnomorpha", "lungfish"),
    ("Chondrichthyes", "cartilaginous_fish"),
    ("Cyclostomata", "cyclostomes"),
    ("Hyperoartia", "cyclostomes"),
    ("Teleostei", "teleosts"),
    ("Holostei", "holostei"),
    ("Chondrostei", "chondrostei"),
    ("Actinopterygii", "ray_finned_other"),
    ("Tunicata", "tunicates"),
    ("Cephalochordata", "lancelets"),
    ("Vertebrata", "vertebrate_other"),
]


# ----------------------------------------------------------------- mapping ---
def map_positions(src, dst):
    """Map 1-based positions of `src` onto 1-based positions of `dst`.

    Returns (mapping, stats).  mapping is a list of length len(src)+1 where
    mapping[i] is the 1-based position in dst, or 0 when src position i has no
    exactly-matching counterpart.  mapping[0] is unused.
    """
    sm = difflib.SequenceMatcher(a=src, b=dst, autojunk=False)
    mapping = [0] * (len(src) + 1)
    matched = 0
    for a, b, n in sm.get_matching_blocks():
        for k in range(n):
            mapping[a + k + 1] = b + k + 1
            matched += 1
    return mapping, {
        "len_src": len(src),
        "len_dst": len(dst),
        "n_src_positions_mapped": matched,
        "n_src_positions_unmapped": len(src) - matched,
        "identity_map": matched == len(src) == len(dst)
        and all(mapping[i] == i for i in range(1, len(src) + 1)),
    }


# ----------------------------------------------------------------- fasta -----
def read_fasta(path):
    recs = []
    name, buf = None, []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:], []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def write_fasta(path, recs, width=0):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for name, seq in recs:
            f.write(">" + name + "\n")
            if width and width > 0:
                for i in range(0, len(seq), width):
                    f.write(seq[i : i + width] + "\n")
            else:
                f.write(seq + "\n")


def read_single_fasta_seq(path):
    recs = read_fasta(path)
    return recs[0][1] if recs else ""


# ------------------------------------------------------- alignment A build ---
def build_alignment_A(gene, compara_json_path, screen_ref, one2one_only=True):
    """Star alignment of Compara orthologues projected onto the HUMAN row.

    Compara's REST homology endpoint returns one PAIRWISE alignment per
    orthologue, each with its own gapping of the human sequence.  To get one
    matrix we project every orthologue onto the human sequence's own positions:
    we walk the pairwise columns and keep the orthologue character only where the
    human row has a residue.  Columns where human has a gap (an insertion in the
    other species) are DISCARDED, and the count discarded is reported.

    What this costs, stated: a star alignment onto a reference is not a
    simultaneous multiple alignment.  Residues of two orthologues placed in the
    same column are each homologous to the same human residue, but their
    relationship to each other is only implied.  For a per-human-position depth
    and conservation statement that is exactly the right object; for building a
    phylogenetic tree it is not.
    """
    d = json.load(open(compara_json_path, encoding="utf-8"))
    data = d.get("data") or []
    homs = data[0].get("homologies", []) if data else []
    rows, human_ids, human_seqs, skipped = [], set(), set(), {"not_one2one": 0, "bad": 0}
    n_ins_discarded = 0
    for h in homs:
        if one2one_only and h.get("type") != "ortholog_one2one":
            skipped["not_one2one"] += 1
            continue
        src, tgt = h["source"], h["target"]
        hs, ts = src.get("align_seq"), tgt.get("align_seq")
        if not hs or not ts or len(hs) != len(ts):
            skipped["bad"] += 1
            continue
        human_ids.add(src.get("protein_id"))
        human_seqs.add(hs.replace("-", ""))
        proj = []
        for ch, ct in zip(hs, ts):
            if ch == "-":
                if ct != "-":
                    n_ins_discarded += 1
                continue
            proj.append(ct if ct != "-" else "-")
        rows.append(
            {
                "name": "|".join(
                    [
                        str(tgt.get("protein_id")),
                        str(tgt.get("species")),
                        "taxon=%s" % tgt.get("taxon_id"),
                        "perc_id=%s" % round(float(tgt.get("perc_id") or 0), 2),
                        "taxonomy_level=%s" % h.get("taxonomy_level"),
                    ]
                ),
                "species": tgt.get("species"),
                "taxon_id": tgt.get("taxon_id"),
                "perc_id": float(tgt.get("perc_id") or 0),
                "seq": "".join(proj),
            }
        )
    info = {
        "n_homologies_total": len(homs),
        "n_rows_used": len(rows),
        "skipped": skipped,
        "human_protein_ids": sorted(x for x in human_ids if x),
        "n_distinct_human_rows": len(human_seqs),
        "n_insertion_columns_discarded": n_ins_discarded,
    }
    if not rows:
        return None, info
    human = next(iter(human_seqs))
    if len(human_seqs) != 1:
        # Compara should use one representative protein per gene; if not, say so
        # loudly rather than picking one.
        info["ERROR"] = "more than one distinct human row in the Compara response"
        return None, info
    for r in rows:
        if len(r["seq"]) != len(human):
            info["ERROR"] = "projection length mismatch for %s" % r["name"]
            return None, info
    mapping, mstats = map_positions(screen_ref, human)
    info["human_to_screen_map"] = mstats
    info["ensembl_human_protein_len"] = len(human)
    return {"human": human, "rows": rows, "map_screen_to_col": mapping}, info


# ------------------------------------------------------- alignment B build ---
def parse_stockholm(path):
    """Minimal Stockholm reader: returns list of (name, aligned_seq)."""
    seqs = {}
    order = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n\r")
            if not line or line.startswith("#") or line.startswith("//"):
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                continue
            name, frag = parts[0], parts[1].replace(" ", "")
            if name not in seqs:
                seqs[name] = []
                order.append(name)
            seqs[name].append(frag)
    return [(n, "".join(seqs[n])) for n in order]


def _pairwise_map(query, target):
    """Global alignment of two amino-acid strings; returns map q(1-based)->t(1-based).

    Uses Biopython's PairwiseAligner with BLOSUM62 when available, and falls back
    to the exact-block diff otherwise.  Only used to place the HUMAN domain
    sequence onto a Pfam seed row, i.e. two sequences of the same family.
    """
    try:
        from Bio import Align
        from Bio.Align import substitution_matrices

        al = Align.PairwiseAligner()
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score = -11
        al.extend_gap_score = -1
        al.mode = "global"
        aln = al.align(query, target)[0]
        mapping = [0] * (len(query) + 1)
        qb, tb = aln.aligned
        for (q0, q1), (t0, t1) in zip(qb, tb):
            for k in range(q1 - q0):
                mapping[q0 + k + 1] = t0 + k + 1
        score = aln.score
        return mapping, {"method": "biopython_PairwiseAligner_global_BLOSUM62", "score": float(score)}
    except Exception as e:  # pragma: no cover
        mapping, st = map_positions(query, target)
        return mapping, {"method": "difflib_exact_blocks_fallback", "why": str(e)}


def build_alignment_B(gene, screen_ref, canonical_seq, pfam_hits, pfam_meta, uniprot_acc):
    """Pfam seed alignments, projected onto the screen reference's positions.

    Returns (alignment, info).  The alignment's rows are strings of
    len(screen_ref) with '-' everywhere outside the gene's Pfam domains, so
    alignment B is directly comparable to alignment A position by position and
    its ABSENCE outside domains is visible with its denominator.
    """
    L = len(screen_ref)
    info = {"domains": [], "n_rows": 0, "uniprot_accession": uniprot_acc}
    # canonical -> screen mapping, so InterPro's canonical coordinates land right
    can_map, can_stats = map_positions(canonical_seq, screen_ref) if canonical_seq else ([], {})
    info["canonical_to_screen_map"] = can_stats
    rows = []
    for hit in pfam_hits:
        pa = hit["pfam_acc"]
        meta = pfam_meta.get(pa, {})
        seed_path = meta.get("seed_path")
        if not seed_path or not os.path.exists(seed_path):
            info["domains"].append({"pfam_acc": pa, "status": "seed_alignment_missing"})
            continue
        seed = parse_stockholm(seed_path)
        if not seed:
            info["domains"].append({"pfam_acc": pa, "status": "seed_alignment_unparsed"})
            continue
        for (c_start, c_end) in hit["ranges_uniprot_canonical"]:
            # translate the canonical domain range onto screen positions
            s_positions = [can_map[p] for p in range(c_start, c_end + 1) if p < len(can_map) and can_map[p]]
            if not s_positions:
                info["domains"].append(
                    {
                        "pfam_acc": pa,
                        "range_canonical": [c_start, c_end],
                        "status": "no_screen_positions_after_translation",
                    }
                )
                continue
            s_lo, s_hi = min(s_positions), max(s_positions)
            human_dom = screen_ref[s_lo - 1 : s_hi]
            # anchor: prefer a seed row that IS this UniProt accession
            anchor = None
            for nm, aseq in seed:
                if nm.split("/")[0].split(".")[0].upper() == uniprot_acc.upper():
                    anchor = (nm, aseq)
                    break
            anchor_kind = "self_in_seed"
            if anchor is None:
                anchor_kind = "best_identity_seed_row"
                best, bestsc = None, None
                for nm, aseq in seed:
                    ung = aseq.replace("-", "").replace(".", "").upper()
                    if len(ung) < 10:
                        continue
                    _, st = _pairwise_map(human_dom, ung)
                    sc = st.get("score", -1e9)
                    if bestsc is None or sc > bestsc:
                        bestsc, best = sc, (nm, aseq)
                anchor = best
            if anchor is None:
                info["domains"].append({"pfam_acc": pa, "status": "no_usable_anchor"})
                continue
            anm, aseq = anchor
            aseq_u = aseq.upper().replace(".", "-")
            # anchor residue index (1-based, ungapped) -> seed column (0-based)
            col_of_res, res = [], 0
            for ci, ch in enumerate(aseq_u):
                if ch != "-":
                    res += 1
                    col_of_res.append(ci)
            anchor_ung = aseq_u.replace("-", "")
            hmap, hstat = _pairwise_map(human_dom, anchor_ung)
            # screen position -> seed column
            pos_to_col = {}
            for i in range(1, len(human_dom) + 1):
                ar = hmap[i]
                if ar:
                    pos_to_col[s_lo + i - 1] = col_of_res[ar - 1]
            cov = len(pos_to_col) / max(1, len(human_dom))
            dom_rec = {
                "pfam_acc": pa,
                "pfam_name": hit.get("pfam_name"),
                "range_canonical": [c_start, c_end],
                "range_screen": [s_lo, s_hi],
                "match_state_count_hmm_LENG": meta.get("match_state_count_hmm_LENG"),
                "n_seqs_seed_alignment": meta.get("n_seqs_seed_alignment"),
                "n_seqs_full_alignment": meta.get("n_seqs_full_alignment"),
                "n_uniprot_proteins_matched": meta.get("n_uniprot_proteins_matched"),
                "hmmbuild_effective_sequences_EFFN": meta.get("hmmbuild_effective_sequences_EFFN"),
                "anchor_row": anm,
                "anchor_kind": anchor_kind,
                "anchor_method": hstat.get("method"),
                "human_domain_coverage_by_anchor": round(cov, 4),
                "n_seed_rows": len(seed),
                "status": "ok" if cov >= 0.5 else "anchor_weak_excluded",
            }
            info["domains"].append(dom_rec)
            if cov < 0.5:
                continue
            for nm, sq in seed:
                squ = sq.upper().replace(".", "-")
                out = ["-"] * L
                for pos, col in pos_to_col.items():
                    out[pos - 1] = squ[col] if col < len(squ) else "-"
                rows.append(
                    {
                        "name": f"{nm}|pfam={pa}|range_screen={s_lo}-{s_hi}",
                        "species": None,
                        "taxon_id": None,
                        "pfam_acc": pa,
                        "seq": "".join(out),
                    }
                )
    info["n_rows"] = len(rows)
    if not rows:
        return None, info
    return {"human": screen_ref, "rows": rows, "map_screen_to_col": list(range(0, L + 1))}, info


# ------------------------------------------------------------------ depth ----
def column_matrix(rows, L):
    """rows -> uint8 matrix (n_rows x L) of residue codes, 0 = gap."""
    code = np.zeros(256, dtype=np.uint8)
    for i, a in enumerate(sorted(AA), start=1):
        code[ord(a)] = i
    m = np.zeros((len(rows), L), dtype=np.uint8)
    for i, r in enumerate(rows):
        arr = np.frombuffer(r["seq"].encode("latin-1"), dtype=np.uint8)
        if arr.shape[0] != L:
            raise ValueError("row %d length %d != %d" % (i, arr.shape[0], L))
        m[i] = code[arr]
    return m


def sequence_weights(m, identity_threshold=0.8, block=256):
    """Henikoff-style position-independent reweighting used by every modern MSA
    statistic: w_i = 1 / |{j : identity(i, j) >= threshold}|, Neff = sum(w).

    Identity between two rows is counted over the columns where BOTH have a
    residue, which is the usual convention and the only one that does not punish
    a short fragment for being short.  Pairs with fewer than 20 shared residues
    are treated as not-similar (they carry no evidence either way).

    WHY REWEIGHTING AT ALL: 200 near-identical mammal orthologues report
    near-zero entropy at every column.  Without weights the statistic measures
    which species have been sequenced, not which residues the protein cannot
    afford to lose.
    """
    n = m.shape[0]
    occ = (m > 0)
    counts = np.ones(n, dtype=np.float64)
    for i0 in range(0, n, block):
        i1 = min(n, i0 + block)
        A = m[i0:i1]
        Ao = occ[i0:i1]
        for j0 in range(0, n, block):
            j1 = min(n, j0 + block)
            B = m[j0:j1]
            Bo = occ[j0:j1]
            eq = (A[:, None, :] == B[None, :, :]) & Ao[:, None, :] & Bo[None, :, :]
            shared = (Ao[:, None, :] & Bo[None, :, :]).sum(axis=2)
            ident = np.where(shared >= 20, eq.sum(axis=2) / np.maximum(shared, 1), 0.0)
            counts[i0:i1] += (ident >= identity_threshold).sum(axis=1)
    # a row is similar to itself; the loop above counted that once, so subtract
    counts -= 1.0
    counts = np.maximum(counts, 1.0)
    return 1.0 / counts


def detection_floor(n_eff, alpha=0.05):
    """Smallest departure from invariance an all-identical column could rule out.

    If a column shows one residue in all of its Neff effective sequences, the
    one-sided upper (1-alpha) confidence bound on the true frequency p of any
    other residue is the p that solves (1-p)^Neff = alpha, i.e.

        floor = 1 - alpha**(1/Neff)

    This is the continuous form of the rule of three (floor ~ 3/Neff for Neff
    above about 20) and it is the alignment-space twin of D-040's label-space
    rule: a zero needs a stated number of trials before it means anything.
    Neff <= 0 returns 1.0, i.e. nothing at all can be ruled out.
    """
    ne = np.asarray(n_eff, dtype=np.float64)
    out = np.ones_like(ne)
    ok = ne > 0
    out[ok] = 1.0 - alpha ** (1.0 / ne[ok])
    return np.clip(out, 0.0, 1.0)
