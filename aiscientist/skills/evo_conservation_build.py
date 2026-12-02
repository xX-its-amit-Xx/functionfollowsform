"""Build the lookup table that `evo_conservation.py` ships with.

    cd D:\\Users\\ashenoy00000\\.antigravity-ide\\functionfollowsform
    python -P aiscientist/skills/evo_conservation_build.py

WHAT THIS IS FOR. The skill must be deterministic and must not touch the network
from inside a BroadBox sandbox, so every number it can ever return is computed
once, here, and written to `evo_conservation_table.csv.gz` beside it. Running this
script again from the same alignments reproduces the same file byte for byte.

WHAT IT READS (and how each source was read; the project's rule is that a read
method travels with every claim):
  1. `C:\\Temp\\ffff-track2\\msa\\<gene>.A.tsv` - FULL, programmatically. Alignment A:
     one-to-one vertebrate orthologue sets from Ensembl Compara, fetched 2026-12-02
     by `aiscientist/track1-firstprinciples/Q3-fetch_orthologs.py`, already projected
     onto the screen's own residue numbering. Row 0 is human.
  2. `C:\\Temp\\ffff-track2\\msa\\_fetch_log.json` - FULL. Per gene, the orthologue
     counts and the character-for-character authentication of the human row against
     `features/reference_sequences.json`. A gene whose entry is missing, or whose
     `authentication.n_ref_unmapped` is not accounted for, is REFUSED, not guessed.
  3. `aiscientist/track2-evolutionary/alignment_depth.csv` - FULL, programmatically.
     Q2's per-position depth for BOTH alignment sources: A (Compara orthologues) and
     B (InterPro/Pfam seed family alignments). Columns used: n_seqs, n_eff, gap_frac,
     n_clades, detection_floor. This is the second, independently sourced witness,
     and it is a witness about DEPTH only - the conservation statistic itself is
     computed from A alone and nothing here pretends otherwise.
  4. `features/reference_sequences.json` - FULL. The authoritative numbering. Four
     genes are not UniProt canonical: BRCA1 is P38398-7, HNRNPU Q00839-2, NF1
     P21359-2, PELP1 ENSP00000301396 (D-300).
  5. `aiscientist/track1-firstprinciples/Q3-conservation.py` - FULL, and imported
     unchanged. Its `load_alignment`, `identity_matrix`, `weights_for`,
     `column_counts`, `estimators` and `panel_background` are the registered
     machinery; re-implementing them here would let the two copies drift and the
     project would have no way to tell which had been corrected.

WHAT IT DOES NOT READ. No screen label. No `lfc_mean`, no `fatal`, no truth column,
and nothing at all inside any sandbox's `private/`. The table is a property of the
alignments and the reference sequences, so no label can leak into it.

THE GRID POINT, registered by Q3 before any score was computed (Q3-sweep.md):
identity_threshold 0.80, gap_cut 0.50, pseudocount 1.0, background = the amino-acid
composition of the 47 human reference sequences themselves.

OUTPUT, one row per (gene, screen position) that alignment A covers:
  gene, position, canonical_position, ref_aa,
  entropy_rw, jsd,                      # bits; LOW entropy = conserved, HIGH jsd = conserved
  n_species, n_eff, gap_frac,           # depth from A. n_species is UNWEIGHTED.
  b_n_seqs, b_n_eff, b_detection_floor, # depth from B (Pfam). -1 where B is absent.
  a_detection_floor, a_n_clades,
  pvec                                  # sparse "A:3.21|V:1.05" weighted letter
                                        # counts, enough to rebuild p for ALL 20
                                        # letters and so score all 380 substitutions
plus a sidecar `evo_conservation_cuts.json` holding, per gene, the JSD tertile cut
over that gene's usable columns, and the background vector. Those are the verdict's
two operating points and they are shipped explicitly rather than recomputed at call
time, because a cut recomputed from whatever subset a caller happens to ask about
is not the same cut.
"""
import csv
import gzip
import hashlib
import importlib.util
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
Q3DIR = os.path.join(REPO, "aiscientist", "track1-firstprinciples")
T2DIR = os.path.join(REPO, "aiscientist", "track2-evolutionary")

TABLE = os.path.join(HERE, "evo_conservation_table.csv.gz")
CUTS = os.path.join(HERE, "evo_conservation_cuts.json")

# The registered default grid point. Q3-sweep.md argues each value from a property
# of the alignment, not from a score; changing one here silently would make every
# number the skill reports incomparable with Q3's +0.0643.
GRID = {
    "identity_threshold": 0.80,
    "gap_cut": 0.50,
    "pseudocount": 1.0,
    "background": "panel_composition",
}
# The depth gate. NOT a Neff floor - see the long note in evo_conservation.py.
SPECIES_FLOOR = 20


def _load_q3():
    """Import Q3-conservation.py by path: its filename has a hyphen in it, which is
    not a legal Python identifier, so a plain `import` cannot reach it."""
    path = os.path.join(Q3DIR, "Q3-conservation.py")
    if not os.path.exists(path):
        sys.exit(f"REFUSED: the registered machinery is missing: {path}")
    spec = importlib.util.spec_from_file_location("q3_conservation", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    q3 = _load_q3()
    ref = json.load(open(os.path.join(REPO, "features",
                                      "reference_sequences.json")))["genes"]
    log = json.load(open(os.path.join(q3.MSA, "_fetch_log.json")))
    log = log.get("genes", log)   # the file is keyed by gene symbol directly
    bg = q3.panel_background(ref)

    # ---- source B (and A's own) per-position depth, from Q2 -----------------
    depth = {}
    with open(os.path.join(T2DIR, "alignment_depth.csv"), newline="") as fh:
        for r in csv.DictReader(fh):
            depth[(r["gene"], int(r["screen_position"]), r["source"])] = r
    print(f"Q2 depth rows loaded: {len(depth)}")

    rows_out = []
    cuts = {}
    refused = {}
    for gene in sorted(ref):
        entry = log.get(gene)
        if entry is None:
            refused[gene] = "no entry in _fetch_log.json"
            continue
        auth = entry.get("authentication", {})
        if not auth.get("identical"):
            # n_ref_unmapped > 0 is allowed and accounted for: those screen
            # positions simply get no column (failure mode F3 in Q2's spec).
            # What is NOT allowed is a human row that disagrees with the
            # reference where both have a residue.
            # "difflib_matching_blocks" is the accounted-for case: 7 of 47 genes'
            # Ensembl human protein is a different isoform from the screen's, so the
            # projection was made through difflib matching blocks, which survives an
            # internal insertion. Unmapped screen positions get NO column rather than
            # being shifted onto a neighbour (Q2 failure mode F3). The character-for-
            # character check below is what actually decides; this only refuses a
            # method nobody has accounted for.
            if auth.get("method") not in ("difflib_matching_blocks", "identical"):
                refused[gene] = f"unaccounted authentication: {auth}"
                continue
        M, species = q3.load_alignment(gene)
        if M is None:
            refused[gene] = "alignment A absent"
            continue
        seq = ref[gene]["sequence"]
        L = len(seq)
        if M.shape[1] != L:
            refused[gene] = f"projected width {M.shape[1]} != reference length {L}"
            continue
        # TEST 1 (authentication), enforced at build time: the human row must equal
        # the reference sequence at every position where the human row has a residue.
        human = M[0]
        bad = [j for j in range(L)
               if human[j] >= 0 and q3.AA[human[j]] != seq[j]]
        if bad:
            sys.exit(f"AUTHENTICATION FAILED for {gene} at {len(bad)} positions "
                     f"(first: screen position {bad[0] + 1}). This is the check that "
                     f"caught Ensembl returning FASN for FAS and SF3B2 for SF3B1. "
                     f"Refusing to build a table on an unauthenticated alignment.")

        positions = list(range(L))
        ident = q3.identity_matrix(M)
        w = q3.weights_for(ident, GRID["identity_threshold"])
        counts, gapw, neff = q3.column_counts(M, w, positions)
        ent, jsd, p = q3.estimators(counts, neff, bg, GRID["pseudocount"])
        present = (M[:, positions] >= 0)
        n_species = present.sum(axis=0)                     # UNWEIGHTED
        total_w = w.sum()
        gap_frac = np.where(total_w > 0, gapw / total_w, 1.0)

        usable = (n_species >= SPECIES_FLOOR) & (gap_frac <= GRID["gap_cut"])
        if usable.sum() >= 3:
            cut = float(np.quantile(jsd[usable], 2.0 / 3.0))
        else:
            cut = None
        cuts[gene] = {"jsd_top_third_cut": None if cut is None else round(cut, 6),
                      "n_usable_columns": int(usable.sum()),
                      "n_positions": L}

        canon_off = None  # canonical_position is carried from Q3's own joined table
        for j in positions:
            pos = j + 1
            da = depth.get((gene, pos, "A"))
            db = depth.get((gene, pos, "B"))

            def num(d, k, miss=-1.0):
                if d is None or d.get(k) in (None, "", "nan"):
                    return miss
                try:
                    return float(d[k])
                except ValueError:
                    return miss

            sparse = "|".join(f"{q3.AA[a]}:{counts[j, a]:.4f}"
                              for a in range(20) if counts[j, a] > 0)
            rows_out.append({
                "gene": gene,
                "position": pos,
                "canonical_position": (da or {}).get("canonical_position", ""),
                "ref_aa": seq[j],
                "entropy_rw": round(float(ent[j]), 6),
                "jsd": round(float(jsd[j]), 6),
                "n_species": int(n_species[j]),
                "n_eff": round(float(neff[j]), 4),
                "gap_frac": round(float(gap_frac[j]), 4),
                "a_detection_floor": round(num(da, "detection_floor", 1.0), 5),
                "a_n_clades": int(num(da, "n_clades", 0)),
                "b_n_seqs": int(num(db, "n_seqs", 0)),
                "b_n_eff": round(num(db, "n_eff", 0.0), 4),
                "b_detection_floor": round(num(db, "detection_floor", 1.0), 5),
                "pvec": sparse,
            })
        print(f"{gene:10s} L={L:5d} usable={int(usable.sum()):5d} "
              f"median_n_species={int(np.median(n_species)):4d} "
              f"median_n_eff={np.median(neff):7.3f}")

    if refused:
        print("\nREFUSED genes (no row written, never guessed):")
        for g, why in refused.items():
            print(f"  {g}: {why}")

    fields = list(rows_out[0])
    # mtime=0 so the gzip header carries no timestamp and the file is reproducible.
    with gzip.GzipFile(TABLE, "wb", mtime=0) as gz:
        import io
        txt = io.TextIOWrapper(gz, encoding="utf-8", newline="")
        wr = csv.DictWriter(txt, fieldnames=fields, lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows_out)
        txt.flush()
        txt.detach()

    sha = hashlib.sha256(open(TABLE, "rb").read()).hexdigest()
    json.dump({
        "built_utc": "2026-12-02",
        "grid_point": GRID,
        "species_floor": SPECIES_FLOOR,
        "background_panel_composition": {q3.AA[i]: round(float(bg[i]), 6)
                                         for i in range(20)},
        "per_gene": cuts,
        "n_rows": len(rows_out),
        "n_genes": len(cuts),
        "refused": refused,
        "table_sha256": sha,
        "sources": {
            "A": "Ensembl Compara one-to-one vertebrate orthologues, fetched 2026-12-02",
            "B": "InterPro/Pfam seed family alignments, fetched 2026-12-02 (depth only)",
            "numbering": "features/reference_sequences.json (D-300)",
        },
    }, open(CUTS, "w"), indent=1, sort_keys=True)

    print(f"\nwrote {TABLE}  ({os.path.getsize(TABLE):,} bytes, sha256 {sha[:16]}...)")
    print(f"wrote {CUTS}")
    print(f"{len(rows_out):,} rows over {len(cuts)} genes")


if __name__ == "__main__":
    main()
