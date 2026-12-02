#!/usr/bin/env python
"""Build the alignment lookup table the `evo_witness` skill ships with.

WHY THIS FILE EXISTS AND IS NOT A COPY OF Q3's TABLE.
`aiscientist/track1-firstprinciples/Q3-conservation_score.csv` was written at Q3's
registered default grid point, which includes `neff_floor = 3.0`. At that grid point
the three estimator columns are BLANK wherever the effective-sequence-count gate
failed: 1,199 of 3,658 distinct changes (32.8%) carry no entropy, no
Jensen-Shannon divergence and no substitution log-odds.

Q3's own worker spec (`Q3-SPEC-worker.md` §3, read FULL) then instructs the worker to
REPLACE that gate with a species-count gate, because the reweighted effective count
correlates +0.8852 with an independent measure of conservation across the 47 genes
and so deletes the most conserved proteins (KRAS, NRAS, SF3B1, RPS20, SNRPD1) from
scoring entirely -- the protein-length confound of D-038 reappearing in a new
quantity. The species count correlates -0.1701 with that same measure.

A gate cannot be relaxed after the fact from a table whose values were suppressed BY
that gate. So this script recomputes the same three estimators at the same grid point
with `neff_floor = 0.0`, which suppresses nothing, and records `n_species_in_column`
and `n_eff` beside every row so the gate is applied at read time instead of at write
time. Nothing else changes: identity_threshold 0.80, gap_cut 0.50, pseudocount 1.0,
background = the amino-acid composition of the 47 human reference sequences.

Terms, spelled out, because a document is read alone:
  - An ORTHOLOGUE is the same gene in another species, descended from one ancestral
    gene. ONE-TO-ONE means neither lineage duplicated it, so the correspondence
    between their residues is unambiguous.
  - An ALIGNMENT COLUMN is one residue position of the human protein together with
    whatever letter each orthologue carries at that position.
  - NEFF, the effective number of sequences, is what the orthologue count becomes
    after each orthologue's vote is divided by the number of orthologues that
    resemble it above an identity threshold. It is reported here and deliberately
    NOT used as a gate.
  - ENTROPY of a column, in bits, is how unpredictable the letter is: 0 bits when
    every species carries the same residue, up to log2(20) = 4.32 bits when all
    twenty are equally likely. LOW entropy means conserved.
  - JENSEN-SHANNON DIVERGENCE (JSD) from a background composition, in bits, is how
    far the column's letter distribution sits from what the panel's overall
    amino-acid composition would predict. HIGH means conserved.
  - SUBSTITUTION LOG-ODDS for a particular new amino acid is log2 of (its frequency
    in this column / its frequency in the background). STRONGLY NEGATIVE means the
    protein family avoids exactly this change at exactly this position.

HOW IT IS GROUNDED. The alignments are one-to-one vertebrate orthologue protein
alignments from Ensembl Compara, fetched 2026-12-02 by
`aiscientist/track1-firstprinciples/Q3-fetch_orthologs.py` into
`C:\\Temp\\ffff-track2\\msa\\<gene>.A.tsv`, projected onto the screen's own residue
numbering and authenticated character-for-character against
`features/reference_sequences.json`. The authentication is re-asserted inside the
imported builder and raises rather than warns, which is how a gene-symbol lookup
returning FASN for FAS and SF3B2 for SF3B1 was caught (`Q3-sources.md` §1b,
SECONDHAND through `Q3-SPEC-worker.md`).

WHAT THIS SCRIPT DOES NOT DO. It computes no score against any label, reads no log
fold change, and touches neither sandbox. It is arithmetic on an alignment.

RUN (from the repository root, so the data path is an argument and not the current
directory):

    python -P aiscientist/skills/evo_conservation_build_table.py

REAL OUTPUT, 2026-12-02:

    reading alignments for 47 genes ...
    wrote aiscientist\skills\data\evo_witness_table.csv
      3658 distinct changes, 3246 species-gate pass (88.7%), 412 fail
      estimator present on 3301 of 3658 rows (90.2%) against 2459 (67.2%) in Q3's table
      sha256 09f823f6b9363fd2d156f3b701123170a043f382a42b9bbfb04a436f907c8ec8
      genes whose alignment did not load cleanly: none

Note on the two gate counts, because they differ from Q3's spec and the difference
matters: Q3's spec reports 3,577 of 3,658 (97.8%) passing a species-ONLY floor. The
gate here is species floor AND gap fraction <= 0.50 AND an estimator actually
computed, which is 3,246 (88.7%). The extra 331 refusals are columns that clear the
species floor but are over half gap -- an alignment boundary rather than a residue.
Reporting 97.8% while scoring 88.7% of the rows would be a coverage claim the
measure does not support.
"""
import csv
import hashlib
import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
Q3 = os.path.join(REPO, "aiscientist", "track1-firstprinciples", "Q3-conservation.py")
OUT = os.path.join(HERE, "data", "evo_witness_table.csv")

# The grid point. Four of the five constants are Q3's registered defaults, each
# chosen by an argument from the alignment's own properties and not by score
# (Q3-sweep.md). The fifth is deliberately changed, for the reason in the docstring.
GRID = {
    "identity_threshold": 0.80,
    "gap_cut": 0.50,
    "pseudocount": 1.0,
    "background": "panel_composition",
    "neff_floor": 0.0,          # CHANGED from Q3's 3.0: suppress nothing, gate at read time
}
SPECIES_FLOOR = 20              # the gate itself, applied at read time by the skill


def load_q3():
    """Import Q3-conservation.py as a module. Its filename contains a dash, so it
    cannot be imported by name; importlib loads it from its path. Importing it has no
    side effects -- everything is inside functions or `main()`."""
    spec = importlib.util.spec_from_file_location("q3_conservation", Q3)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    q3 = load_q3()
    import json
    ref = json.load(open(q3.REFSEQ))["genes"]
    rows = q3.load_rows()
    print(f"reading alignments for {len({r['gene'] for r in rows})} genes ...", flush=True)
    built, index, keys, align_meta, nseq = q3.build(rows, ref, verbose=False)
    bg = q3.backgrounds(built, ref)
    bg_arr = bg[GRID["background"]]

    ent, jsd, slo = q3.row_scores(built, index, bg_arr, GRID, rows)

    B = built[GRID["identity_threshold"]]
    NS = built[1.01]            # identity_threshold > 1 means no reweighting, so
                                # neff there IS the unweighted species count
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    seen = set()
    n_pass = n_fail = n_val = 0

    def q(v):
        if v is None or (isinstance(v, float) and math.isnan(v)):
            return ""
        return round(float(v), 5)

    with open(OUT, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["gene", "position", "canonical_position", "ref_aa", "alt_aa",
                     "entropy_rw", "jsd", "subst_logodds",
                     "n_species_in_column", "n_eff", "gap_frac",
                     "depth_ok_species", "n_seqs_in_alignment", "is_stop_gain"])
        for i, r in enumerate(rows):
            key = (r["gene"], r["position"], r["ref_aa"], r["alt_aa"])
            if key in seen:
                continue
            seen.add(key)
            k = index.get((r["gene"], int(r["position"])))
            nsp = round(float(NS["neff"][k]), 1) if k is not None else ""
            ne = round(float(B["neff"][k]), 3) if k is not None else ""
            gf = round(float(B["gapfrac"][k]), 4) if k is not None else ""
            # The gate: enough DISTINCT SPECIES carry a residue here, and the column
            # is not mostly gap. Both are properties of the alignment. Neither is a
            # property of how conserved the column is, which is the whole point.
            ok_sp = (k is not None and NS["neff"][k] >= SPECIES_FLOOR
                     and B["gapfrac"][k] <= GRID["gap_cut"])
            n_pass += bool(ok_sp)
            n_fail += (not ok_sp)
            n_val += (not (isinstance(ent[i], float) and math.isnan(ent[i])))
            wr.writerow([r["gene"], r["position"], r["canonical_position"],
                         r["ref_aa"], r["alt_aa"],
                         q(ent[i]), q(jsd[i]), q(slo[i]),
                         nsp, ne, gf, ok_sp,
                         nseq.get(r["gene"], 0), r["is_stop_gain"]])

    n = len(seen)
    sha = hashlib.sha256(open(OUT, "rb").read()).hexdigest()
    print(f"wrote {os.path.relpath(OUT, REPO)}")
    print(f"  {n} distinct changes, {n_pass} species-gate pass "
          f"({n_pass / n:.1%}), {n_fail} fail")
    print(f"  estimator present on {n_val} of {n} rows ({n_val / n:.1%}) "
          f"against 2459 (67.2%) in Q3's table")
    print(f"  sha256 {sha}")
    # Genes with no alignment at all would be a silent hole; name them.
    bad = {g: m for g, m in align_meta.items() if m.get("status") != "ok"}
    print(f"  genes whose alignment did not load cleanly: {bad if bad else 'none'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
