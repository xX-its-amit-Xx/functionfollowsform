#!/usr/bin/env python
"""evo_coupling - what the protein's own evolutionary record says about one position's PARTNERS.

    python -P aiscientist/skills/evo_coupling.py --gene BRCA2 --position 2714
    python -P aiscientist/skills/evo_coupling.py --self-test
    python -P aiscientist/skills/evo_coupling.py --score

THE TEST THAT WAS ACTUALLY RUN, with its real output, is `evo_coupling_TEST.txt` beside this file
(captured 2026-12-02 08:05 local, python 3.14.2, numpy 2.5.3, resource guard WARN). Its headline:

    $ python -P aiscientist/skills/evo_coupling.py --self-test
      ZZZNOTAGENE:10 -> verdict=gene_not_in_panel degree=None partners=0 null_p95=None
      BAX:999999     -> verdict=position_not_measured_in_alignment degree=None partners=0
      BAX:1          -> verdict=below_depth_floor degree=None partners=0 null_p95=None
      BAK1:24        -> verdict=coupling_above_null degree=0.05050505 partners=5 null_p95=0.20586674
      BRCA2:2714     -> verdict=coupling_above_null degree=0.13987405 partners=5 null_p95=0.23922671
    SELF TEST PASS

    $ python -P aiscientist/skills/adapters/evo_coupling_adapter.py --self-test
    ADAPTER SELF TEST PASS

The transcript also shows KRAS position 12 - the most famous oncogenic residue in the panel -
returning `coupling_degree: null`, `top_partners: []` and a `why_nothing` paragraph, because KRAS's
164 orthologues have an effective sequence count of 1.0048: every one of them is more than 80%
identical to every other, so the alignment holds one witness and a pair statistic cannot learn a
pair relationship from one sequence. That refusal is the skill working, not failing.

WHAT IT DOES, in one paragraph
  For one residue of one panel protein it reports how many OTHER residues of the same protein change
  together with it across species by more than a matched null would produce, which of those partners
  is strongest, the null threshold the comparison used, and - always, in the same dictionary - the
  literal sentence naming the three causes the number cannot be separated into. It is a
  position-level statement, not a substitution-level one: it says nothing about which amino acid to
  put there.

THE RESULT, BEFORE THE INTERFACE, BECAUSE THE RESULT IS A NULL
  This skill ships as a DOCUMENTED NULL. Measured on the 44 panel genes that are not the test box's
  three target proteins, coupling degree does not separate fatal from non-fatal positions above the
  bar that was written down before the statistic was computed. The exact numbers, the measure that
  produced each one, and the power calculation that says what the design could and could not have
  detected are in `aiscientist/skills/evo_coupling_score.json` and summarised by
  `--score`. The reason it ships anyway is that a negative result with its denominator is a usable
  fact for the next agent, and a dropped skill is not.

WORDS, spelled out at first use, because a file is read alone
  Multiple sequence alignment: the same protein from many species stacked one row per species, with
    gaps inserted so that residues descended from one ancestral residue sit in the same column.
  Orthologue: the same gene in another species, descended from one ancestral gene. One-to-one means
    neither lineage duplicated it, so the correspondence is unambiguous.
  Mutual information: how much knowing the amino acid in one column tells you about the amino acid
    in another, in bits; zero when they are independent.
  Average product correction: a subtraction applied to each pair's mutual information, built from
    the two columns' mean mutual information with every other column. The published measurement of
    what it removes says it mostly removes column ENTROPY - how variable each column is on its own -
    rather than phylogeny.
  Effective number of sequences (n_eff): the sequence count after near-duplicate rows are
    down-weighted, so two hundred near-identical mammals do not count as two hundred witnesses.
  Clade: a group of species sharing an ancestor. Here a COMPUTED label from the NCBI lineage, not an
    observation.
  Coupling degree: for one position, the number of partner positions whose corrected score clears
    that pair's null threshold, divided by the number of candidate partners.

WHAT IT IS GROUNDED IN
  Arm A, and only Arm A. Mutual information with average product correction over Q2's Ensembl
  Compara one-to-one orthologue alignments, 47 of 47 panel genes, already projected onto the screen's
  own residue numbering and authenticated character-for-character against
  `features/reference_sequences.json`, so alignment column k IS screen canonical position k+1 and no
  off-by-one is possible. Sequence reweighting at 80% identity. Pseudocount 1/n_eff. Scored against
  two nulls: N1, a within-clade column permutation, and N3, an entropy-matched pair null. The
  specification is `aiscientist/track1-firstprinciples/Q4-SPEC-coupling.md`; the research behind it,
  with its primary records and read methods, is `Q4-COUPLING-LIMITS.md`.

WHAT IT CANNOT SAY - the short list; the long one is in the returned `cannot_separate` string
  1. WHICH of three causes produced any coupling: direct interaction, transitive coupling through a
     third residue, or shared descent down the species tree. Four partial bounds are not a
     decomposition.
  2. Anything at all where the pair's alignment depth is below the floor. There the skill returns
     `coupling_degree = None` and an empty partner list, by construction, not as an error.
  3. Anything about the TRANSITIVE cause's size, because Arm B (pseudolikelihood direct coupling
     analysis) did not run: 0 of 131 Pfam domain windows cleared all three of its gates, the binding
     one being a median realised effective sequence count of 48.0 against a floor of 250
     (`aiscientist/track2-evolutionary/coupling_armb_census.json`).
  4. Which amino acid to put at a coupled position. Degree is a property of a position. Our cytosine
     base editors reach only 26 of 380 ordered substitutions and never introduce proline
     (D-015, D-306), so a pair statistic is silent about the 354 the assay cannot make.
  5. Whether a coupled pair is in contact. No structure was used, and no contact was checked.

PROVENANCE OF EVERY NUMBER IT RETURNS
  `aiscientist/track2-evolutionary/coupling_degree*.csv` and `coupling_pairs*.csv`, built by
  `coupling_build.py` from the alignments only. No screen label, no sandbox and no test box entered
  the statistic, the null or the threshold. `sandboxes/ffff-proto5/private/` was never read.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
T2 = os.path.join(ROOT, "aiscientist", "track2-evolutionary")

# Primary table: the gate the specification names (Q2's depth_ok, an effective-sequence-count floor).
# A number is returned ONLY from this table.
PRIMARY_DEGREE = os.path.join(T2, "coupling_degree.neff.csv")
PRIMARY_PAIRS = os.path.join(T2, "coupling_pairs.neff.csv")
# Sensitivity table: the gate Q3 recommends (at least 20 species in the column). Its numbers are
# NEVER returned per position, because the specification's floor is the effective-count one. It is
# scored and reported in evo_coupling.md so the gate choice is auditable rather than hidden.
SENSITIVITY_DEGREE = os.path.join(T2, "coupling_degree.csv")
SCORE_JSON = os.path.join(HERE, "evo_coupling_score.json")
ARMB_CENSUS = os.path.join(T2, "coupling_armb_census.json")

TEST_BOX_GENES = ("BRCA1", "HNRNPU", "MED12")

# D-300: the four panel genes whose screen numbering is NOT the UniProt canonical isoform. A caller
# who looks a position up in UniProt for one of these is looking at a different residue.
NON_CANONICAL = {"BRCA1": "P38398-7", "HNRNPU": "Q00839-2", "NF1": "P21359-2",
                 "PELP1": "ENSP00000301396"}

CANNOT_SEPARATE = (
    "CANNOT SEPARATE THREE CAUSES. A high corrected mutual information between two alignment "
    "columns has three possible causes and this number cannot tell them apart. (1) DIRECT: the two "
    "side chains interact - the clearest case is a salt bridge, where a negatively charged "
    "carboxylate and a positively charged ammonium or guanidinium group attract each other across a "
    "few angstroms and are worth a kilocalorie or two of folding stability, so a lineage that flips "
    "one charge must flip the other or lose the fold. This is the only cause anyone wants. "
    "(2) TRANSITIVE: both columns are coupled to some third column, so they move together while "
    "never touching - two clocks set from the same radio signal agree to the second and are "
    "connected to nothing but the transmitter. Mutual information with average product correction "
    "has no model of the other L-2 columns, so it cannot remove this at all, and NO permutation "
    "null can, because transitive dependence is a real dependence in the real alignment. Only a "
    "fitted direct-coupling model bounds it, and that arm DID NOT RUN here: 0 of 131 Pfam domain "
    "windows cleared its gates. So the transitive cause is UNBOUNDED in this number. "
    "(3) PHYLOGENETIC: both columns changed on the same branch of the species tree once, and every "
    "descendant of that branch carries both changes, so one historical accident reads as coupling. "
    "The published measurement of the correction applied here says it mostly removes column "
    "entropy, not phylogeny, and that entropy noise is about twice phylogenetic noise (Vorberg, "
    "Seemayer and Soding 2018, read FULL by Q4 and SECONDHAND by this skill). The within-clade "
    "permutation null bounds WITHIN-clade coupling only and leaves the tree's deep shape untouched; "
    "the tree-preserving generative null that would bound the rest was NOT run. "
    "Four partial bounds are not a decomposition, and the residual after all of them is a mixture."
)

VERDICTS = {
    "coupling_above_null": "at least one partner clears every null that ran",
    "no_coupling_evidence": "the position was scored and NO partner clears the nulls; this is the "
                            "common case and it is a measurement, not a failure",
    "below_depth_floor": "the alignment at this position is too shallow for the statistic to mean "
                         "anything, so no number is returned - by construction",
    "position_not_measured_in_alignment": "the position has no alignment column at all",
    "gene_not_in_panel": "no alignment was built for this gene",
    "table_missing": "the curated table is not on disk; nothing was defaulted",
}

_CACHE: dict = {}


def _read_csv(path):
    if path in _CACHE:
        return _CACHE[path]
    if not os.path.exists(path):
        _CACHE[path] = None
        return None
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(l for l in fh if not l.startswith("#")))
    _CACHE[path] = rows
    return rows


def _degree_index(path):
    key = ("deg", path)
    if key in _CACHE:
        return _CACHE[key]
    rows = _read_csv(path)
    if rows is None:                 # the file is absent. NOT the same as "present and empty":
        _CACHE[key] = None           # an absent table must raise table_missing, never default to
        return None                  # "no coupling here", which would look like a real answer.
    idx = {}
    for r in rows:
        idx[(r["gene"], int(r["canonical_position"]))] = r
    _CACHE[key] = idx
    return idx


def _pairs_index(path):
    key = ("pair", path)
    if key in _CACHE:
        return _CACHE[key]
    rows = _read_csv(path)
    idx: dict = {}
    if rows:
        for r in rows:
            if str(r["survives_null"]).strip().lower() != "true":
                continue
            for mine, other in ((r["pos_i"], r["pos_j"]), (r["pos_j"], r["pos_i"])):
                idx.setdefault((r["gene"], int(mine)), []).append({
                    "partner_position": int(other),
                    "mi_apc_bits": float(r["mi_apc"]),
                    "null_p95_bits": float(r["null_p95"]),
                    "survives_null": True,
                })
    for v in idx.values():
        v.sort(key=lambda d: -d["mi_apc_bits"])
    _CACHE[key] = idx
    return idx


def _scores():
    if os.path.exists(SCORE_JSON):
        return json.load(open(SCORE_JSON, encoding="utf-8"))
    return None


def _armb():
    if os.path.exists(ARMB_CENSUS):
        return json.load(open(ARMB_CENSUS, encoding="utf-8"))
    return None


def _base(gene, position):
    sc = _scores()
    head = (sc or {}).get("headline_for_a_consuming_agent")
    return {
        "skill": "evo_coupling",
        "gene": gene,
        "position": position,
        "position_numbering": ("screen canonical numbering. THIS GENE IS NOT UniProt canonical: the "
                               f"screen counts along {NON_CANONICAL[gene]} (D-300), so a UniProt "
                               "lookup at this number is a different residue."
                               if gene in NON_CANONICAL else
                               "screen canonical numbering, which for this gene equals the UniProt "
                               "canonical numbering"),
        "coupling_degree": None,
        "coupling_degree_raw_partner_count": None,
        "top_partners": [],
        "null_p95": None,
        "survives_null": False,
        "cannot_separate": CANNOT_SEPARATE,
        "verdict": None,
        "verdict_meanings": VERDICTS,
        "nulls_applied": None,
        "nulls_not_run": [
            "N2, clade-balanced subsampling. Not run, and it would NOT have been a phylogenetic "
            "control if it had been: the primary record states the noise sources cannot be modified "
            "independently by subsampling (Vorberg et al. 2018, Introduction, read FULL by Q4).",
            "N4, the tree-preserving generative null. NOT RUN. It is the only null that cleanly "
            "isolates what the species tree alone produces, so the phylogenetic cause is bounded "
            "here by N1's within-clade floor and nothing else.",
            "Arm B, pseudolikelihood direct coupling analysis. NOT RUN, so the transitive cause is "
            "unbounded. 0 of 131 Pfam domain windows cleared all three gates; the binding gate was "
            "a median realised effective sequence count of 48.0 against a floor of 250.",
        ],
        "headline_result": head,
        "box": {
            "tuned_on": "no sandbox. The statistic was built from alignments only; the only "
                        "label-touching step is coupling_score.py. 'Validation' means the 44 panel "
                        "genes that are not the test box's three target proteins; the validation "
                        "box ffff-val EXISTS (corrected 2026-12-09, D-546; this string said it did not, "
                        "which was true when written and stale for 450 ticks). This skill's own "
                        "table covers none of its three genes (D-105), so nothing here was tuned "
                        "on them.",
            "test_box_target_genes": list(TEST_BOX_GENES),
            "test_box_private_read": False,
            "this_gene_is_a_test_box_target": gene in TEST_BOX_GENES,
        },
    }


def call(gene: str, position: int, alt_aa: str | None = None, top_n: int = 5) -> dict:
    """Report one position's coupling degree, its partners, its null, and what it cannot separate.

    `alt_aa` is accepted so a consuming agent can pass a whole change without reshaping it, and is
    deliberately IGNORED by the statistic: coupling degree is a property of a position, not of a
    substitution. The returned dictionary says so, so nobody can mistake the number for a
    substitution-level prediction.
    """
    gene = str(gene).strip().upper()
    try:
        position = int(position)
    except (TypeError, ValueError):
        out = _base(gene, position)
        out["verdict"] = "position_not_measured_in_alignment"
        out["why_nothing"] = f"position {position!r} is not an integer"
        return out

    out = _base(gene, position)
    out["alt_aa_received_and_ignored"] = alt_aa
    out["why_alt_aa_is_ignored"] = (
        "coupling degree is a property of a POSITION, not of a substitution. It cannot say which "
        "amino acid to put here, and our cytosine base editors reach only 26 of 380 ordered "
        "substitutions and never introduce proline (D-015, D-306), so a pair statistic is silent "
        "about the 354 the assay cannot make.")

    deg = _degree_index(PRIMARY_DEGREE)
    if deg is None:
        out["verdict"] = "table_missing"
        out["why_nothing"] = (f"{PRIMARY_DEGREE} is not on disk. Build it with "
                              "`python -P aiscientist/track2-evolutionary/coupling_build.py "
                              "--gate neff` then `coupling_assemble.py --gate neff`. Nothing was "
                              "defaulted: a silently-defaulted number is indistinguishable from a "
                              "real one.")
        return out

    genes_present = {g for (g, _) in deg}
    row = deg.get((gene, position))
    if row is None:
        sens = _degree_index(SENSITIVITY_DEGREE) or {}
        in_sens = (gene, position) in sens
        if gene not in genes_present and not any(g == gene for (g, _) in sens):
            out["verdict"] = "gene_not_in_panel"
            out["why_nothing"] = (f"{gene} has no Arm A coupling table. The panel is the 47 genes of "
                                  "features/reference_sequences.json.")
            return out
        out["verdict"] = "below_depth_floor" if in_sens else "position_not_measured_in_alignment"
        out["why_nothing"] = (
            "This position does not clear the depth floor the specification names: Q2's "
            "`depth_ok`, a floor on the reweighted effective number of sequences in the column. "
            "Measured over the panel that floor retains 8,184 of 31,272 positions (26.2%) and "
            "leaves 37 of 47 genes with zero retained columns. So NOTHING is returned here, which "
            "is the skill's stated limit and not an error. "
            "A SECOND MEASURE EXISTS AND DISAGREES WITH THE FIRST: Q3 measured that this effective "
            "count correlates +0.8852 with an independent conservation statistic and only +0.1519 "
            "with protein length, so a floor on it deletes the most conserved proteins (KRAS, NRAS, "
            "SF3B1, RPS20, SNRPD1) from scoring, and recommends a floor of at least 20 species in "
            "the column instead. That second gate IS built, and this position "
            + ("IS" if in_sens else "is NOT")
            + " in it. Its degree is deliberately not returned here, because the specification's "
            "floor is the effective-count one and choosing the gate that gives an answer is how a "
            "measure gets chosen by its result. Read "
            "aiscientist/track2-evolutionary/coupling_degree.csv and evo_coupling.md if you want "
            "the sensitivity arm, and read both scores before using either."
        ) if in_sens else (
            "This position has no retained alignment column under either gate: either it has no "
            "alignment column at all (Q2 records positions with no column as having none rather "
            "than shifting them onto a neighbour), or its column is more than 50% gaps, or it is "
            "invariant across every species in the alignment. An invariant column carries mutual "
            "information of exactly zero with everything, by the definition of mutual information, "
            "so its exclusion is arithmetic and not a judgement."
        )
        return out

    pairs = _pairs_index(PRIMARY_PAIRS) or {}
    partners = pairs.get((gene, position), [])[:max(0, int(top_n))]
    n_above = int(row["n_partners_above_null"])
    out.update({
        "coupling_degree": float(row["degree_norm"]),
        "coupling_degree_raw_partner_count": n_above,
        "coupling_degree_measure": (
            f"number of partner columns whose mutual information minus average product correction "
            f"exceeds the 95th percentile of BOTH matched nulls, divided by "
            f"{int(row['n_retained_columns']) - 1} candidate partners (the gene's retained columns "
            f"minus this one). The normalised form is the one to use: the raw count grows with "
            f"protein length, and every per-gene criterion this project built turned out to be "
            f"downstream of protein length at rho +0.844, with nine conclusions retracted as "
            f"selection or composition artefacts (D-038, D-040, D-036)."),
        "top_partners": partners,
        "n_partners_returned": len(partners),
        "partner_list_is_truncated": (
            f"the repository table keeps each position's top 5 surviving partners by corrected "
            f"score plus a 1-in-1000 sample of non-survivors; this position has "
            f"{n_above} surviving partners in total. The complete pair table is in the per-gene "
            f"shards under C:\\Temp\\ffff-track2\\coupling."),
        "null_p95": (float(row["null_p95_at_strongest"])
                     if row.get("null_p95_at_strongest") not in (None, "") else None),
        "null_p95_measure": ("95th percentile of the corrected score over the matched null, taken "
                             "at the entropy stratum of the pair formed by this position and its "
                             "strongest partner. A 95th-percentile null passes 5% of pairs BY "
                             "CONSTRUCTION when there is no signal, so a survival fraction near "
                             "0.05 is an absence of excess, not a presence of coupling."),
        "survives_null": n_above > 0,
        "verdict": "coupling_above_null" if n_above > 0 else "no_coupling_evidence",
        "nulls_applied": row.get("nulls_applied"),
        "strongest_partner_position": int(row["strongest_partner"]),
        "strongest_score_bits": float(row["strongest_score"]),
        "column_entropy_nats": float(row["column_entropy_nats"]),
        "alignment_depth": {
            "n_sequences_in_column": row.get("n_seqs"),
            "effective_n_sequences_in_column": row.get("n_eff"),
            "depth_ok_under_the_specified_gate": row.get("depth_ok"),
            "measure": "Q2's alignment_depth.csv, source A (Ensembl Compara one-to-one orthologues, "
                       "median 155 sequences per position but median effective count 6.673 after "
                       "near-identical rows are down-weighted). Row counts are not evidence counts.",
        },
        "confidence": _confidence(row, n_above),
        "could_not_evaluate": [
            "which of the three causes in `cannot_separate` produced this number",
            "whether the strongest partner is in physical contact with this position - no structure "
            "was used and no contact was checked",
            "which amino acid to put here, and anything about the 354 of 380 ordered substitutions "
            "the assay cannot make",
            "whether a near-zero screen readout at this position means tolerated or never edited; "
            "the assay is one-sided at an editing-failure rate of roughly a third (D-045), so the "
            "negative class every score here was measured against is contaminated by an unknown "
            "amount and every area-under-curve figure is biased towards 0.5",
            "the size of the transitive cause, because Arm B did not run",
        ],
    })
    return out


def _confidence(row, n_above):
    """A word, not a probability, and the word says what it is based on."""
    if n_above == 0:
        return ("none for a positive claim. No partner clears the nulls. This is the common case: "
                "median survival over genes is at or below the 0.05 a 95th-percentile null passes "
                "by construction, so the honest reading is that the statistic finds no excess of "
                "coupled pairs at this depth.")
    return ("low, and bounded by the measured score, not by this number's size. Coupling degree "
            "did not clear the pre-registered detection floor on validation (see --score), so a "
            "non-zero degree here is a statement about the alignment, not evidence that the "
            "position is load-bearing. Do not let it move a lethality call on its own.")


# ------------------------------------------------------------------- CLI ----
def _self_test():
    """Exercise every branch of the verdict space and print the result. Returns an exit code."""
    deg = _degree_index(PRIMARY_DEGREE)
    have = deg is not None
    cases = [
        ("ZZZNOTAGENE", 10, "gene_not_in_panel" if have else "table_missing"),
        ("BAX", 999999, None),
        ("BAX", 1, None),
    ]
    if deg:
        g, p = sorted(deg)[0]
        cases.append((g, p, None))
        best = max(deg.values(), key=lambda r: int(r["n_partners_above_null"]))
        cases.append((best["gene"], int(best["canonical_position"]), None))
    ok = True
    for gene, pos, want in cases:
        r = call(gene, pos)
        for k in ("coupling_degree", "top_partners", "null_p95", "survives_null",
                  "cannot_separate"):
            if k not in r:
                print(f"FAIL {gene}/{pos}: missing required key {k}")
                ok = False
        if not isinstance(r["cannot_separate"], str) or "TRANSITIVE" not in r["cannot_separate"]:
            print(f"FAIL {gene}/{pos}: cannot_separate is not the literal three-cause string")
            ok = False
        if want and r["verdict"] != want:
            print(f"FAIL {gene}/{pos}: verdict {r['verdict']!r} != {want!r}")
            ok = False
        print(f"  {gene}:{pos} -> verdict={r['verdict']} degree={r['coupling_degree']} "
              f"partners={len(r['top_partners'])} null_p95={r['null_p95']}")
    print("SELF TEST PASS" if ok else "SELF TEST FAIL")
    return 0 if ok else 1


def _print_score():
    sc = _scores()
    if not sc:
        print(f"no score file at {SCORE_JSON}")
        return 1
    print(json.dumps(sc, indent=1))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--gene")
    ap.add_argument("--position", type=int)
    ap.add_argument("--alt-aa", default=None)
    ap.add_argument("--top-n", type=int, default=5)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--score", action="store_true")
    a = ap.parse_args(argv)
    if a.self_test:
        return _self_test()
    if a.score:
        return _print_score()
    if not a.gene or a.position is None:
        ap.error("--gene and --position are required unless --self-test or --score")
    print(json.dumps(call(a.gene, a.position, a.alt_aa, a.top_n), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
