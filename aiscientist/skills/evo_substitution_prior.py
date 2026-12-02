#!/usr/bin/env python
r"""evo_substitution_prior - the family-derived prior over ALL 380 ordered amino-acid
substitutions, with an explicit flag saying which of them this box can ever test.

WHAT IT DOES
  call(gene, position, ref_aa, alt_aa) returns how much this protein's own evolutionary
  family avoids `alt_aa` at `position`, as a log2 odds against a background, together with
  the evidence depth behind that number and a hard statement of whether the claim is
  falsifiable in the FunctionFollowsForm base-editing box at all.

  The thing only this track can give: a *calibrated-where-measured, flagged-elsewhere*
  answer for the 92-94% of the substitution space the assay cannot reach. A screen with a
  cytosine base editor can never say anything about "what if this buried leucine became a
  proline", because a cytosine-to-thymine editor cannot create a cytosine and every proline
  codon is CCN. The alignment can. This skill answers, and then says the answer is
  unfalsifiable here - which is the honest form of the answer and the one the screen can
  never give.

GROUNDED IN (every input is a primary record or a project file derived from one)
  - Alignment A, orthologues: Ensembl Compara one-to-one orthologue sets, projected
    character-for-character onto the screen's own residue numbering, 47 of 47 genes.
    Files C:\Temp\ffff-track2\msa\<gene>.A.fasta, built by aiscientist/track1-firstprinciples
    /Q2-*.py. Read method: FULL (the FASTA files themselves).
  - Alignment B, Pfam domain families: same directory, <gene>.B.fasta, 47 of 47 genes but
    only 43.50% of positions covered (a Pfam alignment exists only inside domains).
    Read method: FULL.
  - Exchangeability: the published LG, WAG and Dayhoff(PAML) substitution models as ordered
    380-entry quantities, aiscientist/track1-firstprinciples/Q5-exchangeability_380.csv and
    Q5-exchangeability_meta.json. Read method: FULL (the matrix files).
  - Reachability and falsifiability per substitution: Q5-falsifiability_classes.csv (380
    rows), Q5-reachability_summary.json, Q5-calibration_denominators.csv (28 rows).
    Read method: FULL.
  - Residue identity and numbering: features/residue_annotation.csv and
    features/reference_sequences.json. The four non-UniProt-canonical genes are BRCA1
    P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396 (DECISIONS.md D-300).
  - Labels, for calibration only: features/residue_features.csv and the per-(editor, cell
    line) non-targeting-control 5th percentile from C:\Temp\ffff\curated\guide_lfc.csv, read
    through features/baseline.py's own control_thresholds(), evaluate(), mcc() and
    confusion() so the number is commensurable with the physics baseline by construction
    (DECISIONS.md D-023, D-030).

  A COMPUTED LABEL IS MARKED COMPUTED. Every score this file returns is computed from
  alignments and a published matrix. No score here is an observation. The alignments'
  structural partner (relative solvent accessibility) comes from AlphaFold models and is
  labelled predicted in features/residue_annotation.csv; this file reads rsa only for the
  burial-confound check and says so there.

WHAT IT CANNOT SAY - read this before quoting any number from it
  - Nothing CALIBRATED about 352 of 380 ordered substitutions (measure: substitutions with
    at least one measured row in this panel; 28 have one). Of the 352, by a different
    measure, 348 are chemically unreachable by a cytosine base editor even allowing
    bystander edits inside one codon, and 4 are reachable but absent from this guide
    library. By the strict single-edit measure of D-015, only 26 of 380 are reachable, so
    354 are not; 26, 28 and 32 are three different measures of "reachable" and this file
    returns all three rather than one.
  - Nothing about WHICH CELL LINE. The family alignment never saw HAP1, MELJUSO, OVCAR8,
    A375 or HA1E. A prior score cannot be a cell-line-specific prediction, and essentiality
    is a property of the cell (D-016).
  - Nothing DIRECTIONAL beyond the target amino acid's overall rarity, as far as the matrix
    is concerned: under any time-reversible model log2(q_ij/q_ji) = log2(pi_j/pi_i) exactly,
    median 0.695 bits under LG. All other asymmetry comes from the position's own alignment
    column and inherits that column's n_eff.
  - Nothing about MECHANISM. A strongly negative prior says the family never uses this amino
    acid here. It does not say whether the protein would misfold, lose a partner, or
    mislocalise.
  - Nothing about CATALYTIC LOSS: 0 of 3,537 measured positions touch a UniProt active-site
    feature (D-020), so that mechanism class is untestable in this box whatever the prior.
  - Nothing where there is no alignment column: score is None, never 0.0. Zero is a real
    score meaning "as often as the background expects".
  - alt_aa == "*" raises. The prior covers missense only.

HOW TO CALL IT
    # build the compact prior once (reads the alignments, writes about 3 MB)
    python aiscientist/skills/evo_substitution_prior.py --build

    # one query
    python aiscientist/skills/evo_substitution_prior.py --query KRAS 12 G D
    python aiscientist/skills/evo_substitution_prior.py --query KRAS 12 G P   # unfalsifiable

    # the acceptance tests of the spec
    python aiscientist/skills/evo_substitution_prior.py --selftest

    # score on the validation split only (never ffff-proto5)
    python aiscientist/skills/evo_substitution_prior.py --score

    # from python
    from evo_substitution_prior import call
    call("KRAS", 12, "G", "D")

  The harness adapter is aiscientist/skills/evo_substitution_prior_adapter.py. It is what
  the sandbox's agent calls, and it enforces the rule that an answer flagged
  falsifiable_in_this_box=False is never counted in a scored total.

THE RULE, in full (aiscientist/track1-firstprinciples/Q5-substitution-prior-SPEC.md section 3)
  For a column with Henikoff-reweighted counts c[x] over the 20 amino acids and effective
  sequence count n_eff:
      f[x] = c[x] / sum(c)                               observed frequency
      g[x] = sum_y f[y] * P(x|y)                         matrix-derived expectation
      p[x] = (alpha*f[x] + beta*g[x]) / (alpha + beta)    the stored vector
      alpha = max(n_eff - 1, 0),  beta = B (swept, default 10)
      P(x|y) = lg_p_alt_given_ref, a conditional over one substitution event
      score = log2(p[alt] / pi[alt])                      default score_kind
  Why the pseudocount: a column with 4 effective sequences all showing alanine would
  otherwise give every other amino acid probability exactly 0 and a score of minus
  infinity - a confident claim built on four sequences. Mixing in g[x] makes the claim fall
  back toward evolution at large exactly in proportion to how little the column holds.

TUNED ON. Validation only, never the test box. Two validation measurements, both reported:
  the built ffff-val box through the project's own harness/score_skills_on_val.py (area
  under the receiver operating characteristic curve +0.483 over 50 labelled held-out
  missense changes, chance 0.500), and a wider 44-gene split - every panel gene that is NOT
  one of ffff-proto5's three held-out targets BRCA1, HNRNPU and MED12 - which exists only
  because 50 changes cannot support a per-protein comparison against the physics baseline
  (mean missense Matthews correlation coefficient -0.0267, against physics +0.0884 on the
  same 16,633 rows). Disjointness from the test box is asserted in code, not promised.
  Nothing under sandboxes/ffff-proto5/private/ is read by any code path in this file;
  --selftest requires that no line of this file or its adapter both names proto5 and opens
  a file.

TEST RUN AND ITS REAL OUTPUT: see evo_substitution_prior.md, section "The test I ran".
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np

# ----------------------------------------------------------------------- paths

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))                 # repository root
Q5 = os.path.join(ROOT, "aiscientist", "track1-firstprinciples")
TRACK2 = os.path.join(ROOT, "aiscientist", "track2-evolutionary")
FEATURES = os.path.join(ROOT, "features")
PRIOR_DIR = os.path.join(TRACK2, "prior")
MSA_DIR = os.environ.get("FFFF_MSA_DIR", r"C:\Temp\ffff-track2\msa")
CACHE_DIR = os.environ.get("FFFF_PRIOR_CACHE", r"C:\Temp\ffff-track2\q5prior")

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AA)}

# ffff-proto5's three held-out target proteins (sandboxes/ffff-proto5/sandbox.json,
# key "held_out"; the public side, never private/). The validation split is the complement.
TEST_BOX_TARGETS = ("BRCA1", "HNRNPU", "MED12")

DEFAULT_CONFIG = {
    "B": 10.0,                 # pseudocount weight; grid 1, 3, 10, 30, 100
    "model": "lg",             # lg | wag | dayhoff_paml
    "score_kind": "log2_p_alt_over_background",   # or log2_p_alt_over_p_ref
    "source": "A",             # A | B | AB
    "alpha_kind": "n_eff_minus_1",   # or n_species_minus_1; see the note below
    "n_eff_floor": 20.0,       # depth_ok reporting only; never a filter on the answer
    "n_species_floor": 20,     # Q3's recommended depth gate (NOT n_eff; see Q3 note 2)
    "max_gap_frac": 1.0,       # 1.0 = no gap filter by default
}

# WHY alpha_kind EXISTS, and it is not a tuning knob but a measured defect of the rule
# the specification handed this worker.
#
# The spec's section 3.1 sets alpha = max(n_eff - 1, 0), the PSI-BLAST mixture, so a column
# with little independent evidence falls back on the published matrix. That is right in
# principle. In THIS data it inverts, and the inversion is measurable rather than arguable:
# Henikoff reweighting at an 80% identity threshold collapses 162 near-identical vertebrate
# RAS orthologues to n_eff = 0.9979, because every row is >=80% identical to every other and
# so each carries weight 1/162. alpha is then 0 and the column's own frequencies - the only
# genuinely position-specific and direction-specific information the prior has (spec section
# 3.3) - are discarded ENTIRELY, at exactly the positions where they matter most. Q3 measured
# the same quantity from the other side: median n_eff correlates +0.8852 with an independent
# conservation measure and only +0.1519 with protein length, so an n_eff floor deletes KRAS,
# NRAS, SF3B1, RPS20 and SNRPD1 - the most conserved proteins in the panel - and Q3's own
# recommendation is to gate on n_species_in_column >= 20 instead (rho -0.1701).
#
# So the second arm sets alpha = max(n_species - 1, 0), the unweighted count of sequences
# with a residue in that column. It double-counts redundant mammals, which is the error
# Henikoff weighting exists to prevent; it is not obviously better, it is differently wrong.
# Both are run, both are reported, and the sweep says which the data prefers. The spec's
# choice remains the default so that the delivered object is the specified object.
#
# A SECOND STRUCTURAL CONSEQUENCE, stated because it changes how a score reads. P(x|y) is a
# conditional over ONE substitution event and therefore has no diagonal: P(y|y) = 0. So
# g[ref] ~ 0 for a column that is all-reference, and at alpha = 0 the stored p gives the
# REFERENCE amino acid near-zero probability (KRAS G12: p_ref = 0.000333). That is coherent
# - g is "where this column would go if every sequence substituted once" - but it makes
# score_kind = log2(p_alt/p_ref) positive for almost everything at low alpha, and that
# score_kind must not be read as a conservation score at low n_eff. The default
# score_kind, log2(p_alt/pi_alt), does not have this problem.
#
# A THIRD score_kind, log2_p_alt_over_p_consensus, added 2026-12-02. It exists because of the SAME
# missing diagonal, approached from the other side. The emperor's report of that date proposed either
# giving P a diagonal - which means inventing a stay-probability, a free parameter nobody can set from
# the data - or scoring the alternative residue against the COLUMN'S OWN CONSENSUS instead of the
# global background. The second is parameter-free: p.max() is whichever residue this column most
# expects, so log2(p_alt / p_consensus) asks "how much less likely is this substitution than the thing
# this position actually wants", and it never touches p[ref], which is the quantity the absent diagonal
# corrupts. It is NOT the default and does not replace anything: the delivered object stays the
# specified object, and a score definition changed because validation preferred it would be validation
# tuning rather than a correction.
#
# DIRECTION, fixed before measuring and not after: all three kinds are log-odds in favour of the
# substitution, so a HIGHER score means the column tolerates it MORE, which means LESS damaging. A
# severity must therefore be the NEGATED score. That is stated here so that nobody later picks the
# sign that scores better.
SIZE_LIMIT_BYTES = 5 * 1024 * 1024


def _die(msg: str, code: int = 2) -> None:
    print("FATAL: " + msg, file=sys.stderr)
    sys.exit(code)


# ------------------------------------------------------- alignment primitives
# Reimplemented here rather than imported, because the Q2 library's filename
# ("Q2-msa_lib.py") is not a legal module name and a deliverable must not depend on an
# importlib path trick. The build asserts that this reimplementation reproduces Q2's
# published per-position n_eff from alignment_depth.csv. That agreement confirms the
# IMPLEMENTATION, not the truth of the method: it is the same method, so it is one
# estimate and not two (the D-034 rule).

def read_fasta(path: str) -> list[tuple[str, str]]:
    recs, name, buf = [], None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:], []
            else:
                buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def column_matrix(seqs: list[str]) -> np.ndarray:
    """-> uint8 matrix (n_rows x L), 0 = gap or non-standard, 1..20 = AA order above."""
    code = np.zeros(256, dtype=np.uint8)
    for i, a in enumerate(AA, start=1):
        code[ord(a)] = i
    L = len(seqs[0])
    m = np.zeros((len(seqs), L), dtype=np.uint8)
    for i, s in enumerate(seqs):
        if len(s) != L:
            raise ValueError("ragged alignment: row %d length %d != %d" % (i, len(s), L))
        m[i] = code[np.frombuffer(s.encode("latin-1"), dtype=np.uint8)]
    return m


def sequence_weights(m: np.ndarray, identity_threshold: float = 0.8,
                     min_shared: int = 20) -> np.ndarray:
    """Henikoff-style position-independent reweighting: w_i = 1/|{j: identity(i,j)>=t}|.

    Identity is counted over columns where BOTH rows have a residue, so a short fragment
    is not punished for being short. WHY AT ALL: 200 near-identical mammal orthologues
    report near-zero entropy at every column, which measures which species have been
    sequenced, not which residues the protein cannot afford to lose.
    """
    n = m.shape[0]
    occ = m > 0
    counts = np.zeros(n, dtype=np.float64)
    for i in range(n):
        both = occ & occ[i]
        shared = both.sum(axis=1)
        eq = ((m == m[i]) & both).sum(axis=1)
        ident = np.where(shared >= min_shared, eq / np.maximum(shared, 1), 0.0)
        counts[i] = float((ident >= identity_threshold).sum())
    return 1.0 / np.maximum(counts, 1.0)


def detection_floor(n_eff: np.ndarray, alpha: float = 0.05) -> np.ndarray:
    """Smallest departure from invariance an all-identical column could rule out:
    floor = 1 - alpha**(1/n_eff), the continuous rule of three. n_eff<=0 -> 1.0, i.e.
    nothing can be ruled out. The alignment-space twin of D-040: a zero needs a stated
    number of trials before it means anything."""
    ne = np.asarray(n_eff, dtype=np.float64)
    out = np.ones_like(ne)
    ok = ne > 0
    out[ok] = 1.0 - alpha ** (1.0 / ne[ok])
    return np.clip(out, 0.0, 1.0)


# ------------------------------------------------------------- static data IO

def load_exchangeability() -> dict:
    """-> {model: {"P": (20,20) conditional P(alt|ref), "pi": (20,), "zeros": int}}"""
    path = os.path.join(Q5, "Q5-exchangeability_380.csv")
    meta_path = os.path.join(Q5, "Q5-exchangeability_meta.json")
    if not os.path.isfile(path):
        _die("missing %s (produced by Q5-exchangeability.py)" % path)
    meta = json.load(open(meta_path, encoding="utf-8"))
    out = {}
    for model in ("lg", "wag", "dayhoff_paml"):
        P = np.zeros((20, 20), dtype=np.float64)
        blanks = 0
        with open(path, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                v = r.get("%s_p_alt_given_ref" % model, "")
                i, j = AA_IDX[r["ref_aa"]], AA_IDX[r["alt_aa"]]
                if v in ("", None) or float(v) == 0.0:
                    # Failure mode 3 of the spec: a zero Dayhoff rate is a zero COUNT in a
                    # 1978 dataset, not an impossible substitution. The log-odds is
                    # undefined, not minus infinity. Treated as missing, recorded, and the
                    # row is renormalised over what is present.
                    blanks += 1
                    continue
                P[i, j] = float(v)
        # the diagonal is not in the 380 ordered off-diagonal pairs; P(ref|ref) is the
        # probability of no substitution, which this conditional deliberately excludes.
        rs = P.sum(axis=1, keepdims=True)
        rs[rs == 0] = 1.0
        P = P / rs
        pi = np.array([meta["models"][model]["pi"][a] for a in AA], dtype=np.float64)
        pi = pi / pi.sum()
        out[model] = {"P": P, "pi": pi, "zeros_treated_as_missing": blanks,
                      "source_file": meta["models"][model]["source_file"]}
    return out


def load_falsifiability() -> dict:
    path = os.path.join(Q5, "Q5-falsifiability_classes.csv")
    if not os.path.isfile(path):
        _die("missing %s (produced by Q5-calibration_denominators.py)" % path)
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[(r["ref_aa"], r["alt_aa"])] = {
                "falsifiable_in_this_box": r["falsifiable_in_this_box"] == "True",
                "falsifiability_reason": r["reason_code"],
                "panel_rows": int(r["panel_rows"]),
                "panel_distinct_changes": int(r["panel_distinct_changes"]),
                "reachable_by_our_editors": r["reachable_by_our_editors_single_edit"] == "True",
                "reachable_by_our_editors_incl_bystander":
                    r["reachable_by_our_editors_incl_bystander"] == "True",
                "reachable_by_single_nucleotide": r["reachable_by_single_nucleotide"] == "True",
                "needs_codon_saturation": r["needs_codon_saturation"] == "True",
                "min_nt_changes": int(r["min_nt_changes"]),
            }
    if len(out) != 380:
        _die("Q5-falsifiability_classes.csv has %d rows, expected 380" % len(out))
    return out


def load_calibration_denominators() -> dict:
    path = os.path.join(Q5, "Q5-calibration_denominators.csv")
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[(r["ref_aa"], r["alt_aa"])] = {
                "panel_rows": int(r["panel_rows"]),
                "panel_distinct_changes": int(r["panel_distinct_changes"]),
                "changes_with_2plus_guides": int(r["changes_with_2plus_guides"]),
            }
    return out


def calibratable(sub: tuple[str, str], denoms: dict) -> bool:
    """Spec section 2.2: at least 11 distinct changes AND at least one change resting on
    two or more guides. 23 of 380 substitutions qualify."""
    d = denoms.get(sub)
    if not d:
        return False
    return d["panel_distinct_changes"] >= 11 and d["changes_with_2plus_guides"] >= 1


def load_residue_annotation() -> dict:
    """gene -> list of (position, canonical_position, ref_aa).

    72 of 31,272 screened residues have NO canonical_position - 50 in PELP1 and 22 in
    BRCA1 - because they are isoform-specific residues that do not exist in the UniProt
    canonical sequence (D-300). They are KEPT, with canonical_position = -1, because the
    screen measures them and alignment A is indexed by screen position anyway. Dropping
    them would make the prior answer POSITION_NOT_SCREENED for 72 positions that ARE
    screened, which is a false statement about the data rather than a missing one.
    """
    path = os.path.join(FEATURES, "residue_annotation.csv")
    out = defaultdict(list)
    for r in csv.DictReader(open(path, newline="", encoding="utf-8")):
        if not r["position"] or r["ref_aa"] not in AA_IDX:
            continue
        cpos = int(r["canonical_position"]) if r["canonical_position"] else -1
        out[r["gene"]].append((int(r["position"]), cpos, r["ref_aa"]))
    return dict(out)


def load_published_depth() -> dict:
    """(gene, source, screen_position) -> (n_seqs, n_eff, gap_frac, n_clades) from Q2."""
    path = os.path.join(TRACK2, "alignment_depth.csv")
    out = {}
    if not os.path.isfile(path):
        return out
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            try:
                out[(r["gene"], r["source"], int(r["screen_position"]))] = (
                    int(r["n_seqs"]), float(r["n_eff"]), float(r["gap_frac"]),
                    int(r["n_clades"]) if r["n_clades"] else 0)
            except (ValueError, KeyError):
                continue
    return out


def load_baseline_module():
    """features/baseline.py, imported as it is. The spec forbids reimplementing mcc(),
    evaluate(), confusion() or control_thresholds(): a reimplementation would not be
    commensurable with the physics baseline's +0.091 by construction."""
    path = os.path.join(FEATURES, "baseline.py")
    spec = importlib.util.spec_from_file_location("ffff_baseline", path)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, FEATURES)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- the build

def _pick_index_column(human_row: str, rows: list[tuple[int, int, str]]) -> tuple[str, dict]:
    """Section 4 of the spec, the single highest-cost failure available here: a prior over
    380 substitutions at the wrong residue number is 380 wrong answers at that position.

    We do not trust a document for this. For each candidate index column we read the
    alignment's own human row at (index - 1) and require it to equal ref_aa at EVERY
    screened residue. The column that matches 1.0000 is the one used; if neither does, the
    build exits non-zero. The crossed pairing is reported beside the chosen one, so a
    passing test is visibly able to fail.
    """
    L = len(human_row)
    report = {}
    for name, col in (("position", 0), ("canonical_position", 1)):
        tot = hit = oor = 0
        for pos, cpos, ref in rows:
            idx = (pos if col == 0 else cpos) - 1
            if 0 <= idx < L:
                tot += 1
                hit += (human_row[idx] == ref)
            else:
                oor += 1
        report[name] = {"n_checked": tot, "n_match": hit,
                        "frac_match": round(hit / tot, 4) if tot else None,
                        "n_out_of_range": oor}
    for name in ("position", "canonical_position"):
        if report[name]["n_checked"] and report[name]["n_match"] == report[name]["n_checked"]:
            return name, report
    return "", report


def build(verbose: bool = True) -> dict:
    """Read the alignments, compute one twenty-vector per screened position, assert the
    index, write the compact prior.

    WHY COMPACT AND NOT A TABLE. A dense table of 31,200 screened positions by 380 ordered
    substitutions is 11,856,000 rows. D: has about 3.8 GB free and the project forbids
    large files, so the stored object is one probability vector per position
    (31,200 x 20 = 624,000 numbers, about 1.2 MB as 16-bit floats) and any of the 380 is
    computed on demand from that vector plus the published matrix. prior_vectors.npy holds
    PROBABILITIES, never scores: a score depends on the reference amino acid and on swept
    constants, so storing scores would freeze a choice that must stay swept.

    TWO CONVENTIONS COPIED FROM Q2 RATHER THAN CHOSEN HERE, because a second quantity also
    called n_eff circulating in the project would be worse than either:
      1. The alignment's own human row is EXCLUDED from the counts. Including the query
         sequence biases every column toward the human residue, which is precisely the
         residue the prior is being asked about.
      2. Source B is computed WITHIN each Pfam family, not across the packed file. A gene's
         B alignment holds the seed rows of several families side by side, each occupying
         its own span, so a row from family 2 is a gap everywhere family 1 lives; pooling
         them reports a perfectly occupied domain column as mostly gaps. Each column is
         credited to the family with the most residues in it.
    The build asserts that these reproduce Q2's published per-position n_eff.
    """
    os.makedirs(PRIOR_DIR, exist_ok=True)
    os.makedirs(CACHE_DIR, exist_ok=True)
    ann = load_residue_annotation()
    exch = load_exchangeability()
    published = load_published_depth()

    genes = sorted(ann)
    missing = [g for g in genes if not os.path.isfile(os.path.join(MSA_DIR, "%s.A.fasta" % g))]
    if missing:
        _die("no alignment A for %d gene(s): %s\nSet FFFF_MSA_DIR or rerun "
             "aiscientist/track1-firstprinciples/Q3-fetch_orthologs.py" % (len(missing), missing))

    rows_meta: list[tuple] = []
    counts = {"A": [], "B": []}
    depth = {"A": [], "B": []}
    index_report: dict[str, dict] = {}
    neff_agreement = {"A": [], "B": []}

    for gene in genes:
        g_rows = sorted(ann[gene])
        per_source = {}
        for src in ("A", "B"):
            path = os.path.join(MSA_DIR, "%s.%s.fasta" % (gene, src))
            if not os.path.isfile(path):
                per_source[src] = None
                continue
            recs = read_fasta(path)
            human_name, human_seq = recs[0]
            others = recs[1:]                      # convention 1: human row excluded
            if not others:
                per_source[src] = (human_name, human_seq, [])
                continue
            if src == "A":
                fams = {"all": others}
            else:                                   # convention 2: per Pfam family
                fams = defaultdict(list)
                for name, seq in others:
                    pa = "unknown"
                    for part in name.split("|"):
                        if part.startswith("pfam="):
                            pa = part.split("=", 1)[1]
                    fams[pa].append((name, seq))
            blocks = []
            for pa, frecs in sorted(fams.items()):
                m = column_matrix([s for _, s in frecs])
                blocks.append((pa, m, sequence_weights(m)))
            per_source[src] = (human_name, human_seq, blocks)

        # --- the index assertion, on alignment A's human row (and B's, independently)
        for src in ("A", "B"):
            if per_source[src] is None:
                continue
            col, rep = _pick_index_column(per_source[src][1], g_rows)
            index_report["%s/%s" % (gene, src)] = {"chosen": col, "detail": rep,
                                                   "header": per_source[src][0]}
            if not col:
                _die("index mismatch for %s alignment %s: neither 'position' nor "
                     "'canonical_position' matches the alignment's human row at every "
                     "screened residue. Detail: %s" % (gene, src, json.dumps(rep)))
        col_A = index_report["%s/A" % gene]["chosen"]

        for pos, cpos, ref in g_rows:
            rows_meta.append((gene, pos, cpos, ref, col_A))
            for src in ("A", "B"):
                best = None                     # (n_seqs, counts, gap_frac, n_rows)
                if per_source[src] is not None:
                    col_s = index_report["%s/%s" % (gene, src)]["chosen"]
                    i = (pos if col_s == "position" else cpos) - 1
                    for _pa, m, w in per_source[src][2]:
                        if not (0 <= i < m.shape[1]):
                            continue
                        colvec = m[:, i]
                        occ = colvec > 0
                        n_seqs = int(occ.sum())
                        # the column is credited to the family with the most residues in it
                        if best is not None and n_seqs <= best[0]:
                            continue
                        c = np.zeros(20, dtype=np.float64)
                        np.add.at(c, colvec[occ] - 1, w[occ])
                        best = (n_seqs, c, float(1.0 - n_seqs / float(m.shape[0])),
                                int(m.shape[0]))
                if best is None:
                    counts[src].append(np.zeros(20))
                    depth[src].append((0, 0.0, 1.0, 0))
                    continue
                counts[src].append(best[1])
                depth[src].append((best[0], float(best[1].sum()), best[2], best[3]))
                pub = published.get((gene, src, pos))
                if pub and pub[0] > 0:
                    neff_agreement[src].append(abs(pub[1] - float(best[1].sum())))
        if verbose:
            print("  %-10s A blocks=%s rows=%s  B blocks=%s rows=%s  index=%s  positions=%d"
                  % (gene,
                     len(per_source["A"][2]) if per_source["A"] else 0,
                     sum(m.shape[0] for _, m, _ in per_source["A"][2]) if per_source["A"] else 0,
                     len(per_source["B"][2]) if per_source["B"] else 0,
                     sum(m.shape[0] for _, m, _ in per_source["B"][2]) if per_source["B"] else 0,
                     col_A, len(g_rows)), flush=True)

    N = len(rows_meta)
    C_A = np.asarray(counts["A"], dtype=np.float32)
    C_B = np.asarray(counts["B"], dtype=np.float32)
    D_A = np.asarray(depth["A"], dtype=np.float64)
    D_B = np.asarray(depth["B"], dtype=np.float64)

    # --- default-config probability vectors
    p_default = p_vectors(C_A, D_A[:, 1], exch, DEFAULT_CONFIG, n_species=D_A[:, 0])

    # --- write
    np.save(os.path.join(PRIOR_DIR, "prior_vectors.npy"), p_default.astype(np.float16))
    np.savez_compressed(
        os.path.join(PRIOR_DIR, "prior_counts.npz"),
        counts_A=C_A.astype(np.float16), counts_B=C_B.astype(np.float16),
        depth_A=D_A.astype(np.float32), depth_B=D_B.astype(np.float32),
        position=np.array([r[1] for r in rows_meta], dtype=np.int32),
        canonical_position=np.array([r[2] for r in rows_meta], dtype=np.int32),
        gene_id=np.array([genes.index(r[0]) for r in rows_meta], dtype=np.int16),
        ref_code=np.array([AA_IDX[r[3]] for r in rows_meta], dtype=np.int8),
        genes=np.array(genes))
    with open(os.path.join(PRIOR_DIR, "prior_index.csv"), "w", newline="",
              encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "position", "canonical_position", "ref_aa", "index_column_used",
                    "row_idx", "n_seqs_A", "n_eff_A", "gap_frac_A", "covered_A",
                    "n_seqs_B", "n_eff_B", "gap_frac_B", "covered_B"])
        for k, (gene, pos, cpos, ref, col) in enumerate(rows_meta):
            w.writerow([gene, pos, cpos, ref, col, k,
                        int(D_A[k, 0]), round(float(D_A[k, 1]), 4), round(float(D_A[k, 2]), 4),
                        int(D_A[k, 0] > 0),
                        int(D_B[k, 0]), round(float(D_B[k, 1]), 4), round(float(D_B[k, 2]), 4),
                        int(D_B[k, 0] > 0)])
    json.dump({
        "_measure": "P(alt|ref) is a CONDITIONAL over one substitution event, s(y,x)*pi(x) "
                    "normalised over x - not a log-odds. Log-odds cannot be mixed into a "
                    "probability vector.",
        "models": {m: {"pi": {a: round(float(exch[m]['pi'][i]), 6) for i, a in enumerate(AA)},
                       "source_file": exch[m]["source_file"],
                       "zeros_treated_as_missing": exch[m]["zeros_treated_as_missing"],
                       "P_alt_given_ref": {AA[i]: {AA[j]: round(float(exch[m]["P"][i, j]), 8)
                                                   for j in range(20) if j != i}
                                           for i in range(20)}}
                   for m in ("lg", "wag", "dayhoff_paml")},
        "directional_note": "log2(q_ij/q_ji) = log2(pi_j/pi_i) exactly for any reversible "
                            "model, median 0.695 bits under LG. All genuinely "
                            "direction-specific signal comes from the alignment column.",
    }, open(os.path.join(PRIOR_DIR, "prior_matrix.json"), "w", encoding="utf-8"), indent=1)

    cfg = {
        "default": DEFAULT_CONFIG,
        "swept_grid": {"B": [1, 3, 10, 30, 100],
                       "model": ["lg", "wag", "dayhoff_paml"],
                       "score_kind": ["log2_p_alt_over_background", "log2_p_alt_over_p_ref",
                                      "log2_p_alt_over_p_consensus"],
                       "source": ["A", "B", "AB"],
                       "alpha_kind": ["n_eff_minus_1", "n_species_minus_1"]},
        "n_positions": N,
        "n_genes": len(genes),
        "aa_order": AA,
        "dense_table_rows_avoided": N * 380,
        "index_columns_chosen": {k: v["chosen"] for k, v in index_report.items()},
        "index_check": index_report,
        "n_eff_agreement_with_Q2_alignment_depth_csv": {
            src: {"n_compared": len(v),
                  "max_abs_diff": round(max(v), 6) if v else None,
                  "mean_abs_diff": round(sum(v) / len(v), 6) if v else None,
                  "_what_this_proves": "that this file reproduces Q2's n_eff from the same "
                                       "FASTA by the same Henikoff method. It is ONE "
                                       "estimate, not two agreeing ones (D-034). It does "
                                       "not show the method is right.",
                  } for src, v in neff_agreement.items()},
        "_what_this_build_does_not_cover": [
            "whether the orthologue sets are the right ones (Q2's problem; the "
            "/homology/symbol/human/ endpoint silently returned FASN for FAS and SF3B2 for "
            "SF3B1, and only human-row authentication caught it)",
            "any position with no alignment column: 0.29% of positions for source A and "
            "56.50% for source B, which return score=None and never 0.0",
            "the 352 of 380 substitutions with no measured row in this panel: the vectors "
            "answer for them, the calibration does not",
        ],
    }
    json.dump(cfg, open(os.path.join(PRIOR_DIR, "prior_config.json"), "w", encoding="utf-8"),
              indent=1)

    n_cov_A = int((D_A[:, 0] > 0).sum())
    n_cov_B = int((D_B[:, 0] > 0).sum())
    with open(os.path.join(PRIOR_DIR, "PRIOR-NOTES.md"), "w", encoding="utf-8") as fh:
        fh.write(
            "# PRIOR-NOTES.md - what this prior was built on and tuned on\n\n"
            "Written by `aiscientist/skills/evo_substitution_prior.py --build`. Do not edit "
            "by hand;\nrerun the build.\n\n"
            "## Which box\n\n"
            "- **Built on**: nothing box-specific. The alignments are public orthologue and "
            "Pfam data and\n  the matrix is published; no label is read by the build.\n"
            "- **Tuned and scored on**: the **validation split** only - the %d panel genes "
            "that are NOT\n  ffff-proto5's three held-out targets (%s). Disjointness is "
            "asserted in code\n  (`score_on_validation`), not promised.\n"
            "- **Never read**: `sandboxes/ffff-proto5/private/`. No code path in the skill "
            "or its adapter\n  opens a file under any sandbox; `--selftest` greps both "
            "deliverables for a line that names\n  proto5 and opens anything, and requires "
            "the list to be empty.\n"
            "- **The built `ffff-val` box is scored separately**, by the project's own\n"
            "  `harness/score_skills_on_val.py`, which is the number to quote: area under the\n"
            "  receiver operating characteristic curve **+0.483** over 50 labelled held-out "
            "missense\n  changes in EEF2, FBXO42 and NF1, against a chance value of 0.500. The "
            "44-gene split\n  below is kept alongside it because 50 changes cannot support a "
            "per-protein comparison\n  against the physics baseline. The two measure different "
            "things.\n"
            "- **Neither box's own ceiling is measured.** The +0.441 pooled and +0.7578 "
            "A375-replicate\n  ceilings were measured elsewhere, so a fraction-of-ceiling "
            "figure compares across boxes.\n\n"
            "## What is in here\n\n"
            "| file | what it is |\n|---|---|\n"
            "| `prior_vectors.npy` | float16 (%d, 20), the DEFAULT config's probability "
            "vectors, columns in the order `%s` |\n"
            "| `prior_counts.npz` | the Henikoff-reweighted counts and per-position depth "
            "for sources A and B, so any grid point is recomputable without re-reading the "
            "alignments |\n"
            "| `prior_index.csv` | one row per screened position: gene, both index columns, "
            "which one was used, and the depth per source |\n"
            "| `prior_matrix.json` | the pi vector and the 380 `p_alt_given_ref` values "
            "actually used, per model |\n"
            "| `prior_config.json` | every constant, the swept grid, the index check per "
            "gene per source, and the n_eff agreement with Q2 |\n"
            "| `validation_score.json` | the validation-split score, written by the "
            "adapter's `--refresh-measured-value` |\n"
            "| `sweep.json` | the whole constant grid, written by `--sweep` |\n\n"
            "## Coverage, stated as numbers with their measure\n\n"
            "- positions: **%d** screened residues over **%d** genes.\n"
            "- alignment A (Ensembl Compara one-to-one orthologues): **%d** of %d positions "
            "have a column, %.2f%%.\n"
            "- alignment B (Pfam domain family, per family): **%d** of %d, %.2f%% - a Pfam "
            "alignment exists only inside a domain, so this is a property of where domains "
            "are, not of the data's quality.\n"
            "- the dense 380-per-position table this replaces would be **%s** rows; it is "
            "never materialised.\n\n"
            "## Two conventions copied from Q2 rather than chosen here\n\n"
            "1. The alignment's own human row is **excluded** from the counts. Including the "
            "query sequence\n   biases every column toward the residue the prior is being "
            "asked about.\n"
            "2. Source B is computed **within each Pfam family**, and each column credited "
            "to the family with\n   the most residues in it. A gene's B file packs several "
            "families side by side, so pooling\n   them reports an occupied domain column as "
            "mostly gaps.\n\n"
            "The build **asserts** that these reproduce Q2's published per-position `n_eff` "
            "in\n`alignment_depth.csv` to within 1e-3, and exits non-zero otherwise, so a "
            "second quantity\ncalled `n_eff` cannot start circulating in the project. "
            "Measured agreement this build:\nsource A max|diff| %s over %s positions; "
            "source B max|diff| %s over %s. That agreement\nconfirms the IMPLEMENTATION and "
            "nothing else - it is the same method on the same file, so it\nis one estimate "
            "and not two agreeing ones (D-034).\n"
            % (47 - len([g for g in TEST_BOX_TARGETS if g in genes]),
               ", ".join(TEST_BOX_TARGETS), N, AA, N, len(genes),
               n_cov_A, N, 100.0 * n_cov_A / N, n_cov_B, N, 100.0 * n_cov_B / N,
               f"{N * 380:,}",
               cfg["n_eff_agreement_with_Q2_alignment_depth_csv"]["A"]["max_abs_diff"],
               cfg["n_eff_agreement_with_Q2_alignment_depth_csv"]["A"]["n_compared"],
               cfg["n_eff_agreement_with_Q2_alignment_depth_csv"]["B"]["max_abs_diff"],
               cfg["n_eff_agreement_with_Q2_alignment_depth_csv"]["B"]["n_compared"]))
    cfg["coverage"] = {"n_positions": N, "n_covered_A": n_cov_A, "n_covered_B": n_cov_B,
                       "frac_covered_A": round(n_cov_A / N, 4),
                       "frac_covered_B": round(n_cov_B / N, 4)}
    json.dump(cfg, open(os.path.join(PRIOR_DIR, "prior_config.json"), "w",
                        encoding="utf-8"), indent=1)

    # The convention match is ENFORCED, not merely reported. If this file's n_eff drifts
    # from Q2's published alignment_depth.csv, two different quantities called n_eff would
    # circulate in the project and a reader could not tell which a number came from.
    for src in ("A", "B"):
        ag = cfg["n_eff_agreement_with_Q2_alignment_depth_csv"][src]
        if ag["n_compared"] and ag["max_abs_diff"] > 1e-3:
            _die("n_eff for source %s disagrees with Q2's published alignment_depth.csv: "
                 "max|diff| = %s over %d positions. The conventions have drifted (human row "
                 "included? source B pooled across Pfam families?). Fix the convention "
                 "rather than publishing a second quantity called n_eff."
                 % (src, ag["max_abs_diff"], ag["n_compared"]))

    total = sum(os.path.getsize(os.path.join(PRIOR_DIR, f)) for f in os.listdir(PRIOR_DIR)
                if os.path.isfile(os.path.join(PRIOR_DIR, f)))
    if total > SIZE_LIMIT_BYTES:
        _die("prior/ is %.2f MB, over the %.0f MB limit. The dense table must never be "
             "materialised." % (total / 1048576, SIZE_LIMIT_BYTES / 1048576))
    if verbose:
        print("\nprior/ written: %d positions, %d genes, %.2f MB "
              "(dense table avoided: %s rows)"
              % (N, len(genes), total / 1048576, f"{N * 380:,}"))
        for src in ("A", "B"):
            a = cfg["n_eff_agreement_with_Q2_alignment_depth_csv"][src]
            print("  n_eff vs Q2 published, source %s: n=%s max|diff|=%s"
                  % (src, a["n_compared"], a["max_abs_diff"]))
    return cfg


def p_vectors(C: np.ndarray, n_eff: np.ndarray, exch: dict, config: dict,
              n_species: np.ndarray | None = None) -> np.ndarray:
    """f, g, p for every row at once. Returns (N,20) summing to 1 per row, except rows
    with no observed residue at all, which are returned as all-zero and read downstream as
    NO_ALIGNMENT_COLUMN rather than as a score of 0.0."""
    P = exch[config["model"]]["P"]
    tot = C.sum(axis=1, keepdims=True)
    have = (tot[:, 0] > 0)
    f = np.zeros_like(C, dtype=np.float64)
    f[have] = C[have] / tot[have]
    g = f @ P
    # a row of P can be all-zero only if the matrix had a blank there; renormalise g
    gs = g.sum(axis=1, keepdims=True)
    gs[gs == 0] = 1.0
    g = g / gs
    kind = config.get("alpha_kind", "n_eff_minus_1")
    if kind == "n_species_minus_1":
        if n_species is None:
            raise ValueError("alpha_kind='n_species_minus_1' needs n_species")
        a_src = np.asarray(n_species, dtype=np.float64)
    elif kind == "n_eff_minus_1":
        a_src = np.asarray(n_eff, dtype=np.float64)
    else:
        raise ValueError("alpha_kind must be n_eff_minus_1 or n_species_minus_1")
    alpha = np.maximum(a_src - 1.0, 0.0)[:, None]
    beta = float(config["B"])
    p = (alpha * f + beta * g) / np.maximum(alpha + beta, 1e-12)
    ps = p.sum(axis=1, keepdims=True)
    ps[ps == 0] = 1.0
    p = p / ps
    p[~have] = 0.0
    return p


# ------------------------------------------------------------------ the query

class Prior:
    """The loaded prior. Construct once; it is about 6 MB in memory."""

    def __init__(self, config: dict | None = None):
        if not os.path.isfile(os.path.join(PRIOR_DIR, "prior_counts.npz")):
            _die("prior/ has not been built. Run:\n"
                 "  python aiscientist/skills/evo_substitution_prior.py --build")
        z = np.load(os.path.join(PRIOR_DIR, "prior_counts.npz"), allow_pickle=False)
        self.genes = [str(g) for g in z["genes"]]
        self.counts = {"A": z["counts_A"].astype(np.float64),
                       "B": z["counts_B"].astype(np.float64)}
        self.depth = {"A": z["depth_A"].astype(np.float64),
                      "B": z["depth_B"].astype(np.float64)}
        self.position = z["position"]
        self.canonical_position = z["canonical_position"]
        self.gene_id = z["gene_id"]
        self.ref_code = z["ref_code"]
        self.cfg_file = json.load(open(os.path.join(PRIOR_DIR, "prior_config.json"),
                                       encoding="utf-8"))
        self.index_columns = self.cfg_file["index_columns_chosen"]
        self.config = dict(DEFAULT_CONFIG)
        if config:
            unknown = set(config) - set(DEFAULT_CONFIG)
            if unknown:
                raise ValueError("unknown config keys: %s" % sorted(unknown))
            self.config.update(config)
        self.exch = load_exchangeability()
        self.fals = load_falsifiability()
        self.denoms = load_calibration_denominators()
        self._row = {}
        for k in range(len(self.position)):
            self._row[(self.genes[int(self.gene_id[k])], int(self.position[k]))] = k
        self._p_cache: dict[str, np.ndarray] = {}
        self._src_cache: dict[str, tuple] = {}

    # -- counts for the configured source -----------------------------------
    def _source_counts(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        s = self.config["source"]
        if s in ("A", "B"):
            return self.counts[s], self.depth[s][:, 1], self.depth[s][:, 0]
        if s in self._src_cache:
            return self._src_cache[s]
        if s == "AB":
            # pooled: sum the reweighted counts. Stated as a choice: it lets a deep Pfam
            # column dominate a shallow orthologue column at the same position, which is
            # the point of pooling and also its risk. Reported as a separate sweep arm,
            # never silently merged into the default.
            # cached: without this, summing two 31,272 x 20 arrays on every one of the
            # 16,633 rows of a scoring pass made the pooled arm of the sweep eight times
            # slower than the single-source arms
            self._src_cache["AB"] = (
                self.counts["A"] + self.counts["B"],
                self.depth["A"][:, 1] + self.depth["B"][:, 1],
                self.depth["A"][:, 0] + self.depth["B"][:, 0])
            return self._src_cache["AB"]
        raise ValueError("source must be A, B or AB")

    def p_matrix(self) -> np.ndarray:
        key = "%s|%s|%s|%s" % (self.config["source"], self.config["model"], self.config["B"],
                               self.config["alpha_kind"])
        if key not in self._p_cache:
            C, ne, ns = self._source_counts()
            # each matrix is 31,200 x 20 float64 = 5 MB; keep two, not the whole sweep,
            # because the machine is shared
            while len(self._p_cache) >= 2:
                self._p_cache.pop(next(iter(self._p_cache)))
            self._p_cache[key] = p_vectors(C, ne, self.exch, self.config, n_species=ns)
        return self._p_cache[key]

    def score_only(self, gene: str, position: int, ref_aa: str, alt_aa: str):
        """The fast path used by the scoring loop: (score, n_eff) or (None, n_eff), with
        the reference-residue assertion kept and the prose dropped. Returns exactly the
        same number call() does; it builds no dict and formats no string, which matters
        when the sweep asks 180 times for 16,633 rows."""
        k = self._row.get((gene, int(position)))
        if k is None:
            return None, 0.0
        if AA[int(self.ref_code[k])] != ref_aa:
            raise ValueError("ref_aa mismatch at %s %d: screen has %s, asked about %s"
                             % (gene, position, AA[int(self.ref_code[k])], ref_aa))
        C, ne_all, _ = self._source_counts()
        n_eff = float(ne_all[k])
        if C[k].sum() <= 0:
            return None, n_eff
        p = self.p_matrix()[k]
        i, j = AA_IDX[ref_aa], AA_IDX[alt_aa]
        eps = 1e-12
        if self.config["score_kind"] == "log2_p_alt_over_p_ref":
            return round(math.log2(max(p[j], eps) / max(p[i], eps)), 4), n_eff
        if self.config["score_kind"] == "log2_p_alt_over_p_consensus":
            return round(math.log2(max(p[j], eps) / max(float(p.max()), eps)), 4), n_eff
        pi = self.exch[self.config["model"]]["pi"]
        return round(math.log2(max(p[j], eps) / pi[j]), 4), n_eff

    # -- the answer ---------------------------------------------------------
    def call(self, gene: str, position: int, ref_aa: str, alt_aa: str) -> dict:
        gene = str(gene).strip()
        ref_aa, alt_aa = str(ref_aa).strip().upper(), str(alt_aa).strip().upper()
        position = int(position)
        if alt_aa == "*" or ref_aa == "*":
            raise ValueError(
                "evo_substitution_prior covers missense only; alt_aa='*' (stop gain) is out "
                "of scope. A stop codon removes everything downstream, which is not a "
                "substitution prior question. Raising rather than guessing.")
        if ref_aa not in AA_IDX or alt_aa not in AA_IDX:
            raise ValueError("ref_aa and alt_aa must be one of the 20 standard amino acids, "
                             "got %r -> %r" % (ref_aa, alt_aa))
        if ref_aa == alt_aa:
            raise ValueError("ref_aa == alt_aa (%s): not a substitution" % ref_aa)

        sub = self.fals.get((ref_aa, alt_aa), {})
        out = {
            "gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
            "substitution": "%s%d%s" % (ref_aa, position, alt_aa),
            "score": None,
            "score_kind": self.config["score_kind"],
            "n_eff": 0.0, "n_seqs": 0, "gap_frac": None, "detection_floor": 1.0,
            "depth_ok": False,
            "reachable_by_our_editors": sub.get("reachable_by_our_editors", False),
            "reachable_by_our_editors_incl_bystander":
                sub.get("reachable_by_our_editors_incl_bystander", False),
            "reachable_by_single_nucleotide": sub.get("reachable_by_single_nucleotide", False),
            "needs_codon_saturation": sub.get("needs_codon_saturation", False),
            "falsifiable_in_this_box": sub.get("falsifiable_in_this_box", False),
            "falsifiability_reason": sub.get("falsifiability_reason", "UNREACHABLE_CHEMISTRY"),
            "panel_rows": sub.get("panel_rows", 0),
            "panel_distinct_changes": sub.get("panel_distinct_changes", 0),
            "min_nt_changes": sub.get("min_nt_changes", None),
            "calibratable": calibratable((ref_aa, alt_aa), self.denoms),
            "index_column_used": None,
            "config": dict(self.config),
            "measure": "",
        }

        k = self._row.get((gene, position))
        if k is None:
            out["falsifiability_reason"] = "POSITION_NOT_SCREENED"
            out["panel_rows"] = 0
            out["falsifiable_in_this_box"] = False
            out["measure"] = ("no row for %s position %d in features/residue_annotation.csv, "
                              "so this position is outside the screened set and the prior has "
                              "no alignment column loaded for it. score is None, not 0.0."
                              % (gene, position))
            return out

        out["index_column_used"] = self.index_columns.get("%s/A" % gene, "position")
        obs_ref = AA[int(self.ref_code[k])]
        if obs_ref != ref_aa:
            raise ValueError(
                "ref_aa mismatch at %s %d: the screen's reference residue is %s, you asked "
                "about %s. Refusing to answer rather than answering about a different "
                "residue - this is the error class that produced nine retractions in this "
                "project (D-300, D-036 to D-040)." % (gene, position, obs_ref, ref_aa))

        src = self.config["source"]
        C, ne_all, ns_all = self._source_counts()
        n_eff = float(ne_all[k])
        n_seqs = int(ns_all[k])
        out["n_seqs"] = n_seqs
        out["n_eff"] = round(n_eff, 4)
        # gap_frac is a per-alignment quantity, so for the pooled arm the two are reported
        # rather than averaged: an average of two different denominators means nothing.
        if src == "AB":
            out["gap_frac"] = {"A": round(float(self.depth["A"][k, 2]), 4),
                               "B": round(float(self.depth["B"][k, 2]), 4)}
        else:
            out["gap_frac"] = round(float(self.depth[src][k, 2]), 4)
        out["detection_floor"] = round(float(detection_floor(np.array([n_eff]))[0]), 5)
        out["depth_ok"] = bool(n_eff >= float(self.config["n_eff_floor"]))

        if C[k].sum() <= 0:
            out["falsifiability_reason"] = "NO_ALIGNMENT_COLUMN"
            out["falsifiable_in_this_box"] = False
            out["measure"] = ("alignment %s has no column for %s position %d (index column "
                              "%s), so there is no family statement to make. score is None, "
                              "NOT 0.0: zero is a real score meaning 'as often as the "
                              "background expects'." % (src, gene, position,
                                                        out["index_column_used"]))
            return out

        p = self.p_matrix()[k]
        pi = self.exch[self.config["model"]]["pi"]
        i, j = AA_IDX[ref_aa], AA_IDX[alt_aa]
        eps = 1e-12
        if self.config["score_kind"] == "log2_p_alt_over_p_ref":
            out["score"] = round(math.log2(max(p[j], eps) / max(p[i], eps)), 4)
        elif self.config["score_kind"] == "log2_p_alt_over_p_consensus":
            out["score"] = round(math.log2(max(p[j], eps) / max(float(p.max()), eps)), 4)
            out["p_consensus"] = round(float(p.max()), 6)
            out["consensus_aa"] = AA[int(p.argmax())]
        else:
            out["score"] = round(math.log2(max(p[j], eps) / pi[j]), 4)
        out["p_alt"] = round(float(p[j]), 6)
        out["p_ref"] = round(float(p[i]), 6)
        out["pi_alt"] = round(float(pi[j]), 6)
        out["observed_frac_alt_in_column"] = round(float(C[k][j] / C[k].sum()), 6)

        out["measure"] = (
            "log2 of the mixed column probability of %s over %s, from alignment %s "
            "(%s; %s) at %s position %d, index column '%s', n_eff=%.2f over %d sequences, "
            "detection floor %.3f, pseudocount B=%g on the %s matrix. COMPUTED, not "
            "observed. %s"
            % (alt_aa,
               "its background frequency pi" if self.config["score_kind"].endswith("background")
               else "the reference amino acid's column probability",
               src,
               "Ensembl Compara one-to-one orthologues" if src == "A"
               else ("Pfam domain family" if src == "B" else "orthologues + Pfam pooled"),
               "projected onto the screen's own residue numbering",
               gene, position, out["index_column_used"], n_eff, n_seqs,
               out["detection_floor"], float(self.config["B"]), self.config["model"],
               ("This substitution has %d measured rows in this panel over %d distinct "
                "changes, so the calibration applies to it."
                % (out["panel_rows"], out["panel_distinct_changes"]))
               if out["falsifiable_in_this_box"] else
               ("This substitution has 0 measured rows in this panel (reason: %s), so the "
                "score is a prior and the calibration measured on the 28 observed "
                "substitutions does NOT transfer to it." % out["falsifiability_reason"])))
        return out


_SINGLETON: Prior | None = None


def call(gene: str, position: int, ref_aa: str, alt_aa: str, **config) -> dict:
    """Module-level entry point. Loads the prior once per process."""
    global _SINGLETON
    if _SINGLETON is None or (config and _SINGLETON.config != {**DEFAULT_CONFIG, **config}):
        _SINGLETON = Prior(config or None)
    return _SINGLETON.call(gene, position, ref_aa, alt_aa)


THE_DECLARATION = """\
This prior answers for all 380 ordered amino-acid substitutions. Calibration is measured on
the 28 that appear in this screen at all (measure: at least one measured panel row), and a
two-sided calibration is possible for only 23 (measure: at least 11 distinct changes and at
least one change resting on two or more guides). THE MEASURED CALIBRATION DOES NOT TRANSFER
TO THE OTHER 352. Of those 352, 348 are chemically unreachable by a cytosine base editor
even allowing bystander editing within one codon, and 4 are reachable but absent from this
guide library. By the stricter single-edit measure of D-015, only 26 of 380 are reachable
and 354 are not: 26, 28 and 32 are three different measures and this skill returns all
three rather than picking one. Six of the eight possible charge reversals and every
introduction of proline fall in the unreachable set - proline is introduced in 0 of 19,578
missense rows because every proline codon begins with a cytosine and a cytosine-to-thymine
editor cannot create a cytosine, which is a property of the instrument and not of biology.
Where this prior and Track 1's physics disagree on an unreachable substitution, the
disagreement is PERMANENTLY UNRESOLVED IN THIS BOX. Those substitutions are declared an
unfalsifiable region of the prediction space and are excluded from every scored total
rather than quietly scored."""


# ------------------------------------------------------------------- scoring

CEILINGS = {
    "pooled_estimated": {"value": 0.441,
                         "measure": "pooled over the whole panel, estimated from label "
                                    "reliability (DECISIONS.md D-030). POOLED."},
    "a375_replicate_measured": {"value": 0.7578,
                                "measure": "MEASURED from the project's first true technical "
                                           "replicate - the same amino-acid change in A375 "
                                           "by two independent editors, be4 predicting be3 "
                                           "over 3,256 changes (D-057). Not pooled; A375 "
                                           "only."},
}


def _spearman(x: list[float], y: list[float]) -> float | None:
    """Rank correlation, implemented here so the only dependency is numpy."""
    if len(x) < 3:
        return None
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = rank(list(x)), rank(list(y))
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return round(num / den, 4) if den else None


_SCORING_INPUTS: dict | None = None


def _scoring_inputs() -> dict:
    """Load the baseline module, the per-(editor, cell line) control thresholds and the
    feature table ONCE per process. Without this the sweep re-imports the baseline and
    re-reads a 24 MB guide table at every one of its 180 grid points, which turned a
    6-minute sweep into a 45-minute one on a shared machine."""
    global _SCORING_INPUTS
    if _SCORING_INPUTS is None:
        bl = load_baseline_module()
        _SCORING_INPUTS = {
            "bl": bl,
            "thr": bl.control_thresholds(),
            "rows": list(csv.DictReader(open(os.path.join(FEATURES, "residue_features.csv"),
                                             newline="", encoding="utf-8"))),
        }
    return _SCORING_INPUTS


def score_on_validation(prior: Prior | None = None, config: dict | None = None,
                        verbose: bool = True) -> dict:
    """Score the prior the way features/baseline.py scores the physics baseline, on the
    VALIDATION SPLIT ONLY.

    THE SPLIT, asserted rather than promised. ffff-proto5's three held-out target proteins
    are BRCA1, HNRNPU and MED12 (sandboxes/ffff-proto5/sandbox.json, key held_out - the
    public side). The validation split is every other panel gene. Nothing under
    ffff-proto5/private/ is read.

    WHY THIS SPLIT AND NOT ONLY THE BUILT ffff-val BOX. The ffff-val box exists and this
    skill is scored on it by harness/score_skills_on_val.py - area under the receiver
    operating characteristic curve +0.483 over 50 labelled held-out missense changes in
    EEF2, FBXO42 and NF1, against a chance value of 0.500. That is the number to quote.
    But 50 changes over 3 proteins cannot support a per-protein comparison against the
    physics baseline, which is the comparison that says whether the evolutionary route
    adds anything, so this wider split exists for that one purpose. ffff-val's three
    proteins all lie inside it, so a grid point CHOSEN on this split would not have a
    clean ffff-val number; the default grid point was fixed by the specification before
    any scoring, so its ffff-val number is honest. Neither box has its own measured
    label-reliability ceiling, so a fraction-of-ceiling figure compares across boxes.

    THE OPERATING POINT is baseline.evaluate()'s: the score is thresholded so the number of
    predicted positives equals the number of actual fatal changes, giving every predictor
    the same budget of positive calls. The gate is baseline.py's own: at least 5 fatal and
    at least 20 total changes in a (gene, editor, cell line) pair, because a pair with no
    fatal changes has no signal for any method to find and an MCC near 0 there says nothing
    about the method.

    MISSENSE ONLY, deliberately: stop gains are not substitutions and the physics baseline
    scores them +3.0 by fiat, which would make the comparison a comparison of that fiat
    (D-023).
    """
    inp = _scoring_inputs()
    bl, thr, rows = inp["bl"], inp["thr"], inp["rows"]
    prior = prior or Prior(config)

    all_genes = sorted({r["gene"] for r in rows})
    val_genes = sorted(g for g in all_genes if g not in TEST_BOX_TARGETS)
    overlap = set(val_genes) & set(TEST_BOX_TARGETS)
    assert not overlap, "validation split is not disjoint from the test box: %s" % overlap
    held = sorted(set(all_genes) & set(TEST_BOX_TARGETS))

    groups: dict[tuple, list] = defaultdict(list)
    n_stop = n_offsplit = 0
    for r in rows:
        if r["gene"] in TEST_BOX_TARGETS:
            n_offsplit += 1
            continue
        if r.get("is_stop_gain") == "True":
            n_stop += 1
            continue
        groups[(r["gene"], r["editor"], r["cell_line"])].append(r)

    per_pair, prior_mccs, phys_mccs = [], [], []
    n_no_column = n_scored_rows = 0
    pooled_prior, pooled_phys, pooled_truth, pooled_rsa, pooled_neff = [], [], [], [], []
    pooled_sub: list[str] = []
    bin_edges = [-99, -3, -2, -1, 0, 1, 99]
    bins: dict[int, dict] = {i: {"n": 0, "n_fatal": 0, "n_2plus_guides": 0,
                                 "n_distinct_changes": set()} for i in range(len(bin_edges) - 1)}
    per_sub: dict[str, dict] = defaultdict(lambda: {"n": 0, "n_fatal": 0,
                                                    "scores": [], "fatal_scores": []})

    for (gene, ed, cl), grp in sorted(groups.items()):
        t = thr.get((ed, cl))
        if not t:
            continue
        cut = t["threshold_lfc"]
        keep, pscore, fscore, truth, rsas, neffs = [], [], [], [], [], []
        subs: list[str] = []
        for r in grp:
            try:
                sc, n_eff = prior.score_only(gene, int(r["position"]), r["ref_aa"],
                                             r["alt_aa"])
            except ValueError:
                continue
            if sc is None:
                n_no_column += 1
                continue
            lfc = bl.f(r, "lfc_mean")
            if lfc is None:
                continue
            keep.append(r)
            # a MORE NEGATIVE prior means the family avoids this amino acid here, so the
            # fatality score is the negated prior: evaluate() calls the top n_fatal.
            pscore.append(-sc)
            fscore.append(bl.score_physics(r)[0])
            truth.append(lfc < cut)
            rsas.append(bl.f(r, "rsa"))
            neffs.append(n_eff)
            sub = "%s->%s" % (r["ref_aa"], r["alt_aa"])
            subs.append(sub)
            per_sub[sub]["n"] += 1
            per_sub[sub]["scores"].append(sc)
            if lfc < cut:
                per_sub[sub]["n_fatal"] += 1
                per_sub[sub]["fatal_scores"].append(sc)
            for bi in range(len(bin_edges) - 1):
                if bin_edges[bi] <= sc < bin_edges[bi + 1]:
                    bins[bi]["n"] += 1
                    bins[bi]["n_fatal"] += int(lfc < cut)
                    bins[bi]["n_distinct_changes"].add((gene, r["position"], r["alt_aa"]))
                    try:
                        if int(r["n_guides"]) >= 2:
                            bins[bi]["n_2plus_guides"] += 1
                    except (ValueError, KeyError):
                        pass
                    break
        n_scored_rows += len(keep)
        n_fatal = sum(truth)
        scorable = (n_fatal >= bl.MIN_FATAL_TO_SCORE and len(keep) >= bl.MIN_TOTAL_TO_SCORE
                    and n_fatal < len(keep))
        ev_p = bl.evaluate(pscore, truth) if scorable else None
        ev_f = bl.evaluate(fscore, truth) if scorable else None
        entry = {"gene": gene, "editor": ed, "cell_line": cl, "n_changes": len(keep),
                 "n_fatal": n_fatal, "threshold_lfc": cut, "scorable": bool(scorable),
                 "prior": ev_p, "physics_same_rows": ev_f,
                 "protein_length": int(float(keep[0]["protein_length"])) if keep else None}
        per_pair.append(entry)
        if scorable and ev_p and ev_p.get("mcc") is not None and ev_f \
                and ev_f.get("mcc") is not None:
            prior_mccs.append(ev_p["mcc"])
            phys_mccs.append(ev_f["mcc"])
            pooled_prior += pscore
            pooled_phys += fscore
            pooled_truth += truth
            pooled_rsa += rsas
            pooled_neff += neffs
            pooled_sub += subs

    def mean(v):
        return round(sum(v) / len(v), 4) if v else None

    # --- the second measure. A single near-zero MCC is one measure's answer, and one
    # metric's zero is not an absence: the thing most likely to hide signal here is that
    # Henikoff reweighting collapses a deeply sampled but redundant column to n_eff near 1,
    # so the mixture weight alpha = n_eff - 1 is ~0 and the column contributes nothing.
    # If the prior works only where a column has real independent depth, THIS is where it
    # shows, and a pooled number would never reveal it. Reported with the row count,
    # because a band with 200 rows and a band with 8,000 are not the same evidence.
    depth_bands = {}
    for name, lo, hi in (("n_eff_lt_2", 0.0, 2.0), ("n_eff_2_to_10", 2.0, 10.0),
                         ("n_eff_10_to_20", 10.0, 20.0), ("n_eff_ge_20", 20.0, 1e9)):
        idx = [i for i, v in enumerate(pooled_neff) if lo <= v < hi]
        tr = [pooled_truth[i] for i in idx]
        if len(idx) < 40 or not (0 < sum(tr) < len(tr)):
            depth_bands[name] = {"n": len(idx), "n_fatal": sum(tr), "mcc_prior": None,
                                 "mcc_physics": None,
                                 "note": "fewer than 40 rows, or no variation in the label"}
            continue
        ep = bl.evaluate([pooled_prior[i] for i in idx], tr)
        ef = bl.evaluate([pooled_phys[i] for i in idx], tr)
        depth_bands[name] = {"n": len(idx), "n_fatal": sum(tr),
                             "mcc_prior": ep and ep.get("mcc"),
                             "mcc_physics": ef and ef.get("mcc")}

    # --- the THIRD measure, and the decisive one for WHERE the signal is supposed to be.
    # The score has two sources of variance: WHICH amino-acid pair this is (the published
    # matrix term, constant within a substitution type) and WHERE in the protein it sits
    # (the alignment column term). Pooling them means a pooled zero could be either "no
    # positional signal" or "positional signal cancelled by a misleading pair term". So
    # score WITHIN each substitution type, where the pair term is constant by construction
    # and only the positional term can move the ranking. Reported per substitution with
    # its row count, because this is 28 small tests and not one large one.
    within_sub: dict[str, dict] = {}
    by_sub_rows: dict[str, list] = defaultdict(list)
    for i, s in enumerate(pooled_sub):
        by_sub_rows[s].append(i)
    for s, idx in sorted(by_sub_rows.items(), key=lambda kv: -len(kv[1])):
        tr = [pooled_truth[i] for i in idx]
        if len(idx) < 40 or not (0 < sum(tr) < len(tr)):
            within_sub[s] = {"n": len(idx), "n_fatal": sum(tr), "mcc_prior": None,
                             "mcc_physics": None,
                             "note": "fewer than 40 rows, or no variation in the label"}
            continue
        ep = bl.evaluate([pooled_prior[i] for i in idx], tr)
        ef = bl.evaluate([pooled_phys[i] for i in idx], tr)
        within_sub[s] = {"n": len(idx), "n_fatal": sum(tr),
                         "mcc_prior": ep and ep.get("mcc"),
                         "mcc_physics": ef and ef.get("mcc")}
    scored_w = [v for v in within_sub.values() if v["mcc_prior"] is not None]
    within_summary = {
        "n_substitutions_scored": len(scored_w),
        "n_substitutions_too_small_or_no_label_variation":
            len(within_sub) - len(scored_w),
        "mean_mcc_prior_within_substitution":
            round(sum(v["mcc_prior"] for v in scored_w) / len(scored_w), 4)
            if scored_w else None,
        "mean_mcc_physics_within_substitution":
            round(sum(v["mcc_physics"] for v in scored_w
                      if v["mcc_physics"] is not None) / len(scored_w), 4)
            if scored_w else None,
        "n_substitutions_where_prior_mcc_positive":
            sum(1 for v in scored_w if v["mcc_prior"] > 0),
        "_measure": "each substitution type scored on its own rows, pooled across genes "
                    "and cell lines, at evaluate()'s equal-budget operating point. This is "
                    "NOT the per-(gene, editor, cell line) unit the headline uses, so it is "
                    "not comparable to the +0.441 pooled or +0.7578 replicate ceilings; it "
                    "is a diagnostic of where the score's information is.",
        "_what_it_does_not_cover": "pooling genes and cell lines inside one substitution "
                                   "type reintroduces the between-gene differences the "
                                   "headline unit was designed to hold constant, so a "
                                   "positive here could still be a gene effect.",
    }

    # --- confound check 3: burial. If the prior adds nothing INSIDE a burial band it has
    # re-expressed Track 1's input and the two tracks are one witness, not two.
    rsa_pairs = [(p, s) for p, s in zip(pooled_prior, pooled_rsa) if s is not None]
    burial = {}
    bands = [("buried_rsa_lt_0.10", 0.0, 0.10), ("partial_0.10_0.25", 0.10, 0.25),
             ("exposed_rsa_ge_0.25", 0.25, 9.9)]
    for name, lo, hi in bands:
        idx = [i for i, s in enumerate(pooled_rsa) if s is not None and lo <= s < hi]
        if len(idx) < 40:
            burial[name] = {"n": len(idx), "mcc_prior": None, "mcc_physics": None,
                            "note": "fewer than 40 rows: not scored"}
            continue
        tr = [pooled_truth[i] for i in idx]
        if not (0 < sum(tr) < len(tr)):
            burial[name] = {"n": len(idx), "mcc_prior": None, "mcc_physics": None,
                            "note": "no variation in the label inside this band"}
            continue
        ep = bl.evaluate([pooled_prior[i] for i in idx], tr)
        ef = bl.evaluate([pooled_phys[i] for i in idx], tr)
        burial[name] = {"n": len(idx), "n_fatal": sum(tr),
                        "mcc_prior": ep and ep.get("mcc"),
                        "mcc_physics": ef and ef.get("mcc")}

    out = {
        "_measure": {
            "split": "validation split = the %d panel genes that are NOT ffff-proto5's "
                     "three held-out targets %s. Disjointness asserted in code. "
                     "ffff-proto5/private/ is never read."
                     % (len(val_genes), list(TEST_BOX_TARGETS)),
            "held_out_genes_present_in_panel_and_excluded": held,
            "rows_excluded_as_test_box_genes": n_offsplit,
            "rows_excluded_as_stop_gain": n_stop,
            "rows_excluded_for_no_alignment_column": n_no_column,
            "rows_scored": n_scored_rows,
            "variant_type": "missense only; stop gains excluded (D-023)",
            "metric": "features/baseline.py mcc() / evaluate() / confusion() / "
                      "control_thresholds(), imported as they are, never reimplemented",
            "operating_point": "predicted-positive count == actual fatal count",
            "gate": "n_fatal >= %d and n_total >= %d per (gene, editor, cell line) pair"
                    % (bl.MIN_FATAL_TO_SCORE, bl.MIN_TOTAL_TO_SCORE),
            "fatal_call": "lfc_mean below the 5th percentile of non-targeting control "
                          "guides for that (editor, cell line)",
            "assay_is_one_sided": "a near-zero log fold change is ambiguous between "
                                  "tolerated and never edited, at an editing-failure rate "
                                  "of roughly a third (D-045). Every 'tolerated' label "
                                  "here inherits that ambiguity.",
            "physics_same_rows": "features/baseline.py score_physics() on EXACTLY the rows "
                                 "the prior could score, so the comparison is not a "
                                 "comparison of which rows each method kept",
        },
        "config": dict(prior.config),
        "n_pairs_total": len(per_pair),
        "n_pairs_scorable": len(prior_mccs),
        "headline": {
            "mean_missense_mcc_prior": mean(prior_mccs),
            "mean_missense_mcc_physics_same_pairs": mean(phys_mccs),
            "n_pairs": len(prior_mccs),
            "frac_of_pooled_estimated_ceiling_0.441":
                round(mean(prior_mccs) / 0.441, 4) if prior_mccs else None,
            "frac_of_measured_a375_replicate_ceiling_0.7578":
                round(mean(prior_mccs) / 0.7578, 4) if prior_mccs else None,
        },
        "ceilings": CEILINGS,
        "calibration_by_score_bin": [
            {"bin": "[%g, %g)" % (bin_edges[i], bin_edges[i + 1]),
             "n_rows": bins[i]["n"], "n_fatal": bins[i]["n_fatal"],
             "fatal_fraction": round(bins[i]["n_fatal"] / bins[i]["n"], 4) if bins[i]["n"] else None,
             "n_distinct_changes": len(bins[i]["n_distinct_changes"]),
             "n_rows_on_2plus_guides": bins[i]["n_2plus_guides"]}
            for i in range(len(bin_edges) - 1)],
        "confounds": {
            "variant_type": "missense only, by construction; %d stop-gain rows dropped "
                            "before any grouping" % n_stop,
            "protein_length": {
                "spearman_pair_mcc_vs_protein_length": _spearman(
                    [e["protein_length"] for e in per_pair
                     if e["scorable"] and e["protein_length"] and e["prior"]
                     and e["prior"].get("mcc") is not None],
                    [e["prior"]["mcc"] for e in per_pair
                     if e["scorable"] and e["protein_length"] and e["prior"]
                     and e["prior"].get("mcc") is not None]),
                "_why_this_is_the_right_check": "every per-gene criterion this project built "
                    "turned out to be downstream of protein length, which correlates +0.844 "
                    "with fatal-pair count (D-038). Scoring WITHIN a (gene, editor, cell "
                    "line) pair makes length constant inside the unit of evaluation, so "
                    "length cannot drive the within-pair MCC; what it can still do is "
                    "decide WHICH pairs clear the gate, which is what this correlation "
                    "looks for.",
            },
            "within_substitution": within_summary,
            "within_substitution_detail": within_sub,
            "alignment_depth_bands": depth_bands,
            "alignment_depth_note": "the SECOND measure, because one metric's zero is not "
                "an absence. alpha = n_eff - 1, so a column with n_eff near 1 contributes "
                "nothing and the pooled score is dominated by rows where the prior is "
                "effectively just the published matrix. If the prior has any signal it is "
                "in the deep bands; if the deep bands are also near zero, the pooled zero "
                "is a property of the prior and not of the mixture weight.",
            "burial_bands": burial,
            "burial_note": "if the prior's MCC inside a burial band is near zero while its "
                           "pooled MCC is not, the prior has re-expressed Track 1's burial "
                           "feature and the two tracks are ONE witness, not two.",
            "spearman_prior_vs_physics_same_rows": _spearman(pooled_prior, pooled_phys),
            "spearman_prior_vs_rsa": _spearman([p for p, _ in rsa_pairs],
                                               [s for _, s in rsa_pairs]),
        },
        "per_substitution": {
            sub: {"n_rows": v["n"], "n_fatal": v["n_fatal"],
                  "fatal_fraction": round(v["n_fatal"] / v["n"], 4) if v["n"] else None,
                  "mean_prior_score": round(sum(v["scores"]) / len(v["scores"]), 4)
                                      if v["scores"] else None,
                  "mean_prior_score_in_fatal": round(
                      sum(v["fatal_scores"]) / len(v["fatal_scores"]), 4)
                      if v["fatal_scores"] else None,
                  "panel_distinct_changes_whole_panel":
                      prior.denoms.get(tuple(sub.split("->")), {}).get(
                          "panel_distinct_changes"),
                  "changes_with_2plus_guides_whole_panel":
                      prior.denoms.get(tuple(sub.split("->")), {}).get(
                          "changes_with_2plus_guides"),
                  "two_sided_calibration_possible":
                      calibratable(tuple(sub.split("->")), prior.denoms)}
            for sub, v in sorted(per_sub.items(), key=lambda kv: -kv[1]["n"])},
        "one_sided_substitutions_no_two_guide_change":
            ["P->S", "G->R", "G->E", "G->D", "A->T"],
        "below_the_eleven_change_floor": ["A->T (2 distinct changes)"],
        "per_pair": per_pair,
        "declaration": THE_DECLARATION,
        "_what_this_score_does_not_cover": [
            "the 352 of 380 substitutions with no measured row in this panel: they are not "
            "in this number at all, and the number says nothing about them",
            "any cell line not in the panel; and within the panel the score is per (gene, "
            "editor, cell line) pair because essentiality is a property of the cell (D-016)",
            "whether a 'tolerated' label means tolerated or never edited (D-045)",
            "the three held-out ffff-proto5 target proteins, by design",
            "a per-box ceiling: both ceilings quoted here were measured elsewhere (one "
            "pooled over the panel, one in A375 only), not on this split",
        ],
    }
    if verbose:
        h = out["headline"]
        print("VALIDATION SPLIT (%d genes, ffff-proto5's %s excluded)"
              % (len(val_genes), ", ".join(TEST_BOX_TARGETS)))
        print("  rows scored            : %d (missense only; %d dropped as stop gain, "
              "%d as no alignment column)" % (n_scored_rows, n_stop, n_no_column))
        print("  scorable pairs         : %d of %d" % (len(prior_mccs), len(per_pair)))
        print("  mean missense MCC      : prior %s   physics(same rows) %s"
              % (h["mean_missense_mcc_prior"], h["mean_missense_mcc_physics_same_pairs"]))
        print("  vs ceilings            : %s of +0.441 POOLED (estimated, D-030); "
              "%s of +0.7578 MEASURED (A375 replicate, D-057)"
              % (h["frac_of_pooled_estimated_ceiling_0.441"],
                 h["frac_of_measured_a375_replicate_ceiling_0.7578"]))
        print("  prior vs physics rho   : %s  (if near 1 they are ONE witness)"
              % out["confounds"]["spearman_prior_vs_physics_same_rows"])
        print("  prior vs predicted rsa : %s"
              % out["confounds"]["spearman_prior_vs_rsa"])
        w = out["confounds"]["within_substitution"]
        print("  WITHIN substitution type (the pair term held constant): mean mcc_prior %s "
              "vs physics %s\n    over %s substitutions, positive for %s of them"
              % (w["mean_mcc_prior_within_substitution"],
                 w["mean_mcc_physics_within_substitution"],
                 w["n_substitutions_scored"],
                 w["n_substitutions_where_prior_mcc_positive"]))
        for name, v in depth_bands.items():
            print("  depth  %-22s n=%-6s fatal=%-5s mcc_prior=%-9s mcc_physics=%s"
                  % (name, v["n"], v.get("n_fatal"), v.get("mcc_prior"),
                     v.get("mcc_physics")))
        for name, v in burial.items():
            print("  burial %-22s n=%-6s fatal=%-5s mcc_prior=%-9s mcc_physics=%s"
                  % (name, v["n"], v.get("n_fatal"), v.get("mcc_prior"),
                     v.get("mcc_physics")))
        print("  calibration by bin (score, n, fatal fraction, distinct changes):")
        for b in out["calibration_by_score_bin"]:
            print("    %-12s n=%-6s fatal=%-7s distinct=%s"
                  % (b["bin"], b["n_rows"], b["fatal_fraction"], b["n_distinct_changes"]))
    return out


def sweep(verbose: bool = True) -> list[dict]:
    """The whole grid, published beside the number. The project's own physics baseline moves
    across mean missense MCC 0.057 / 0.091 / 0.097 / 0.075 purely by changing the scoring
    gate (D-038), so a number from one grid point is not a result."""
    out = []
    for source in ("A", "B", "AB"):
        pr = Prior({"source": source})
        for alpha_kind in ("n_eff_minus_1", "n_species_minus_1"):
            for model in ("lg", "wag", "dayhoff_paml"):
                for B in (1.0, 3.0, 10.0, 30.0, 100.0):
                    for kind in ("log2_p_alt_over_background", "log2_p_alt_over_p_ref"):
                        cfg = {"source": source, "model": model, "B": B,
                               "score_kind": kind, "alpha_kind": alpha_kind}
                        pr.config = {**DEFAULT_CONFIG, **cfg}
                        r = score_on_validation(pr, verbose=False)
                        row = {**cfg,
                               "mean_mcc_prior": r["headline"]["mean_missense_mcc_prior"],
                               "mean_mcc_physics_same_pairs":
                                   r["headline"]["mean_missense_mcc_physics_same_pairs"],
                               "n_pairs": r["headline"]["n_pairs"],
                               "rows_scored": r["_measure"]["rows_scored"]}
                        out.append(row)
                        if verbose:
                            print("  %-3s %-18s %-13s B=%-5g %-28s mcc=%-8s "
                                  "(physics %-8s) pairs=%s"
                                  % (source, alpha_kind, model, B, kind,
                                     row["mean_mcc_prior"],
                                     row["mean_mcc_physics_same_pairs"], row["n_pairs"]),
                                  flush=True)
    best = max((r for r in out if r["mean_mcc_prior"] is not None),
               key=lambda r: r["mean_mcc_prior"], default=None)
    n_beat = sum(1 for r in out if r["mean_mcc_prior"] is not None
                 and r["mean_mcc_physics_same_pairs"] is not None
                 and r["mean_mcc_prior"] > r["mean_mcc_physics_same_pairs"])
    if verbose:
        print("\n%d grid points. The prior beats physics on the SAME rows at %d of %d."
              % (len(out), n_beat, len(out)))
        print("Best grid point: %s" % json.dumps(best))
        print("\nTHE BEST GRID POINT IS NOT A SCORE. It is the maximum of %d tries on the "
              "validation\nsplit, so it carries the selection this project has already been "
              "burned by nine times\n(D-036 to D-040). Quote the DEFAULT grid point as the "
              "score and the spread as the\nuncertainty." % len(out))
    return out


# ------------------------------------------------------------------ selftest

def selftest(verbose: bool = True) -> tuple[int, int, list]:
    """The acceptance tests of Q5-substitution-prior-SPEC.md section 7, run for real.
    Returns (n_passed, n_total, results). Exits non-zero from main() on any failure."""
    results = []

    def check(name, got, want, note=""):
        ok = (got == want)
        results.append({"test": name, "got": got, "expected": want, "pass": ok, "note": note})
        if verbose:
            print("  [%s] %-46s got=%s want=%s%s"
                  % ("PASS" if ok else "FAIL", name, got, want,
                     ("   " + note) if note else ""))
        return ok

    fals = load_falsifiability()
    summ = json.load(open(os.path.join(Q5, "Q5-reachability_summary.json"), encoding="utf-8"))

    # 1-4: the reachability and falsifiability counts, from the published files
    check("reachable_cbe_single_edit", sum(1 for v in fals.values()
                                          if v["reachable_by_our_editors"]), 26)
    check("reachable_cbe_plus_abe", summ["reachable_cbe_plus_abe"], 52)
    check("reachable_any_single_nt", sum(1 for v in fals.values()
                                        if v["reachable_by_single_nucleotide"]), 150)
    check("needs_codon_saturation", sum(1 for v in fals.values()
                                       if v["needs_codon_saturation"]), 230)
    check("reachable_cbe_bystander_same_codon",
          sum(1 for v in fals.values() if v["reachable_by_our_editors_incl_bystander"]), 32)
    check("closure: observed but no cbe chemistry at all",
          len(summ["observed_pairs_explained_by_no_cbe_chemistry_at_all"]), 0,
          "every substitution observed in the panel is explained by cytosine chemistry")
    check("proline_introduced_panel_rows", summ["proline_introduced_panel_rows"], 0,
          "of 19,578 missense rows; CCN codon, a C-to-T editor cannot create a C")
    check("charge_reversals_possible", summ["charge_reversals_possible"], 8)
    check("charge_reversals_cbe_reachable", summ["charge_reversals_cbe_reachable"], ["E->K"])
    check("charge_reversals_abe_only", summ["charge_reversals_abe_only"], ["K->E"])
    counts = defaultdict(int)
    for v in fals.values():
        counts[v["falsifiability_reason"]] += 1
    check("falsifiability FALSIFIABLE", counts["FALSIFIABLE"], 28)
    check("falsifiability REACHABLE_BUT_ABSENT_FROM_LIBRARY",
          counts["REACHABLE_BUT_ABSENT_FROM_LIBRARY"], 4)
    check("falsifiability UNREACHABLE_CHEMISTRY", counts["UNREACHABLE_CHEMISTRY"], 348)
    check("falsifiability classes sum", sum(counts.values()), 380)
    check("two_sided_calibratable_substitutions",
          sum(1 for k in fals if calibratable(k, load_calibration_denominators())), 23,
          ">= 11 distinct changes and >= 1 change on 2+ guides")

    # 5: the index assertion, and that it is ABLE to fail
    cfg = json.load(open(os.path.join(PRIOR_DIR, "prior_config.json"), encoding="utf-8"))
    chosen = cfg["index_columns_chosen"]
    check("index: every gene/source resolved to one column",
          sum(1 for v in chosen.values() if v), len(chosen))
    noncanon = {"BRCA1": "P38398-7", "HNRNPU": "Q00839-2", "NF1": "P21359-2",
                "PELP1": "ENSP00000301396"}
    crossed = {}
    for g in noncanon:
        d = cfg["index_check"].get("%s/A" % g, {}).get("detail", {})
        crossed[g] = d.get("canonical_position", {}).get("frac_match")
        ok_self = d.get("position", {}).get("frac_match")
        check("index %s screen position matches 1.0000" % g, ok_self, 1.0,
              "screen numbering keys to %s (D-300)" % noncanon[g])
    check("index crossed pairing FAILS for all four non-canonical genes",
          all(v is not None and v < 1.0 for v in crossed.values()), True,
          "crossed frac_match: " + ", ".join("%s=%s" % kv for kv in crossed.items())
          + " - a passing test must be able to fail")

    # 6-9: the vectors
    p = np.load(os.path.join(PRIOR_DIR, "prior_vectors.npy")).astype(np.float64)
    nz = p.sum(axis=1) > 0
    check("prior_vectors rows sum to 1 within 1e-3",
          bool(np.all(np.abs(p[nz].sum(axis=1) - 1.0) < 1e-3)), True,
          "%d of %d rows have an alignment column" % (int(nz.sum()), p.shape[0]))
    check("prior_vectors no NaN", bool(not np.isnan(p).any()), True)
    check("prior_vectors no negative", bool((p >= 0).all()), True)

    exch = load_exchangeability()
    C = np.zeros((1, 20)); C[0, AA_IDX["A"]] = 1000.0
    pv = p_vectors(C, np.array([1000.0]), exch, {**DEFAULT_CONFIG, "B": 0.0})
    check("B=0, n_eff=1000, column all alanine -> p[A] > 0.99",
          bool(pv[0, AA_IDX["A"]] > 0.99), True, "p[A]=%.6f" % pv[0, AA_IDX["A"]])
    C2 = np.zeros((1, 20)); C2[0, AA_IDX["A"]] = 1.0
    pv2 = p_vectors(C2, np.array([1.0]), exch, DEFAULT_CONFIG)
    g_expect = exch["lg"]["P"][AA_IDX["A"]]
    check("n_eff=1 -> p equals the matrix expectation g within 1e-6",
          bool(np.max(np.abs(pv2[0] - g_expect / g_expect.sum())) < 1e-6), True,
          "max|p-g| = %.2e" % float(np.max(np.abs(pv2[0] - g_expect / g_expect.sum()))))

    # 10: missing column returns None, not 0.0
    pr = Prior()
    idx = json.load(open(os.path.join(PRIOR_DIR, "prior_config.json"), encoding="utf-8"))
    missing = None
    with open(os.path.join(PRIOR_DIR, "prior_index.csv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["covered_A"] == "0":
                missing = (r["gene"], int(r["position"]), r["ref_aa"])
                break
    if missing:
        alt = "A" if missing[2] != "A" else "G"
        a = pr.call(missing[0], missing[1], missing[2], alt)
        check("no alignment column -> score is None, not 0.0",
              (a["score"], a["falsifiability_reason"]), (None, "NO_ALIGNMENT_COLUMN"),
              "%s %s%d" % (missing[0], missing[2], missing[1]))
    else:
        results.append({"test": "no alignment column -> score is None",
                        "got": "no uncovered position in source A to test with",
                        "expected": "a position with covered_A == 0", "pass": False,
                        "note": "the test could not run; reported as a failure rather than "
                                "silently skipped"})
        if verbose:
            print("  [FAIL] no alignment column test: no uncovered source-A position found")

    # 11: a position outside the screened set
    try:
        a = pr.call("KRAS", 100000, "M", "I")
        check("position not screened -> POSITION_NOT_SCREENED and score None",
              (a["score"], a["falsifiability_reason"]), (None, "POSITION_NOT_SCREENED"))
    except ValueError as e:
        check("position not screened -> POSITION_NOT_SCREENED and score None",
              "raised ValueError: %s" % e, "a dict with score None")

    # 12: stop gain raises
    try:
        pr.call("KRAS", 12, "G", "*")
        check("alt_aa='*' raises", "returned a value", "ValueError")
    except ValueError:
        check("alt_aa='*' raises", "ValueError", "ValueError", "missense only, no guessing")

    # 13: a ref_aa that is not the screen's residue refuses rather than answering
    try:
        pr.call("KRAS", 12, "W", "D")
        check("wrong ref_aa refuses", "returned a value", "ValueError")
    except ValueError:
        check("wrong ref_aa refuses", "ValueError", "ValueError",
              "refuses rather than answering about a different residue")

    # 14: an unreachable substitution still answers, flagged
    a = pr.call("KRAS", 12, "G", "P")
    check("unreachable substitution answers but is flagged unfalsifiable",
          (a["score"] is not None, a["falsifiable_in_this_box"],
           a["falsifiability_reason"]),
          (True, False, "UNREACHABLE_CHEMISTRY"), "KRAS G12P, proline: CCN codon")
    a = pr.call("KRAS", 12, "G", "D")
    check("a measured substitution is flagged falsifiable",
          (a["score"] is not None, a["falsifiable_in_this_box"], a["panel_rows"] > 0),
          (True, True, True), "KRAS G12D, %d panel rows" % a["panel_rows"])

    # 15: the fast path the scoring loop uses must return EXACTLY what call() returns.
    # The score is reported from score_only() and the agent is served by call(); if they
    # ever drift, the published number stops describing the delivered tool.
    import random
    rnd = random.Random(20261202)
    rows_idx = []
    with open(os.path.join(PRIOR_DIR, "prior_index.csv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            rows_idx.append((r["gene"], int(r["position"]), r["ref_aa"]))
    sample = rnd.sample(rows_idx, 300)
    drift = 0
    for src in ("A", "B", "AB"):
        p2 = Prior({"source": src})
        for gene, pos, ref in sample:
            alt = AA[(AA_IDX[ref] + 7) % 20]
            if alt == ref:
                continue
            a1 = p2.call(gene, pos, ref, alt)["score"]
            a2 = p2.score_only(gene, pos, ref, alt)[0]
            drift += (a1 != a2)
    check("fast path score_only() == call() over 300 positions x 3 sources", drift, 0,
          "the scoring loop and the agent-facing answer must be the same number")

    # 16: size, and no peeking
    total = sum(os.path.getsize(os.path.join(PRIOR_DIR, f)) for f in os.listdir(PRIOR_DIR)
                if os.path.isfile(os.path.join(PRIOR_DIR, f)))
    check("prior/ under 5 MB", bool(total < SIZE_LIMIT_BYTES), True,
          "%.2f MB; the dense table it replaces would be %s rows"
          % (total / 1048576, f"{p.shape[0] * 380:,}"))
    # The no-peeking test. Every file path this skill and its adapter can open is built
    # from the module constants at the top; none of them names a sandbox. So the test is:
    # no line of either deliverable both names proto5 AND opens anything. Lines that
    # mention it in prose (saying it is never read) are what is left, and they are listed
    # so a reader can check them by eye rather than trusting the grep.
    files = [os.path.abspath(__file__)]
    adapter_path = os.path.join(HERE, "evo_substitution_prior_adapter.py")
    if os.path.isfile(adapter_path):
        files.append(adapter_path)
    opening = ("open(", "np.load", "read_csv", "glob", "listdir", "Path(", "os.path.join")
    offenders = []
    for fp in files:
        for n, ln in enumerate(open(fp, encoding="utf-8").read().splitlines(), 1):
            if "proto5" in ln and any(tok in ln for tok in opening):
                offenders.append("%s:%d" % (os.path.basename(fp), n))
    check("no line of the deliverable both names proto5 and opens a file",
          offenders, [], "the remaining mentions are prose; TEST_BOX_TARGETS names the "
                         "three held-out GENES, which is what the split needs and is "
                         "public (sandbox.json), not an answer")

    n_pass = sum(1 for r in results if r["pass"])
    if verbose:
        print("\n%d of %d acceptance tests passed." % (n_pass, len(results)))
        print("\nWHAT THESE TESTS DO NOT COVER: they check the arithmetic, the index, the "
              "file sizes and the flags.\n  They do NOT check that the orthologue sets are "
              "the right proteins (Q2's job; Ensembl's\n  /homology/symbol/human/ endpoint "
              "silently returned FASN for FAS and SF3B2 for SF3B1, and\n  only human-row "
              "authentication caught it), they do not check that the prior PREDICTS "
              "anything\n  (--score does that, on the validation split only), and a passing "
              "index test says only that\n  the residue letters agree - two sequences can "
              "agree at every screened residue and still be\n  different proteins "
              "elsewhere.")
    return n_pass, len(results), results


# ----------------------------------------------------------------------- CLI

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.split("\n\nHOW TO CALL IT")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true", help="build prior/ from the alignments")
    ap.add_argument("--query", nargs=4, metavar=("GENE", "POSITION", "REF_AA", "ALT_AA"),
                    help="one substitution; prints the answer object as JSON")
    ap.add_argument("--selftest", action="store_true",
                    help="run the spec's acceptance tests and exit non-zero on any failure")
    ap.add_argument("--score", action="store_true",
                    help="score on the VALIDATION SPLIT only (never ffff-proto5)")
    ap.add_argument("--sweep", action="store_true", help="the whole constant grid")
    ap.add_argument("--declaration", action="store_true",
                    help="print the declaration that must be copied into any report")
    ap.add_argument("--source", choices=["A", "B", "AB"], default=None)
    ap.add_argument("--model", choices=["lg", "wag", "dayhoff_paml"], default=None)
    ap.add_argument("--pseudocount", type=float, default=None, dest="B")
    ap.add_argument("--score-kind", choices=["log2_p_alt_over_background",
                                             "log2_p_alt_over_p_ref"], default=None)
    ap.add_argument("--out", default=None, help="write the JSON result here as well")
    a = ap.parse_args(argv)

    cfg = {k: v for k, v in (("source", a.source), ("model", a.model), ("B", a.B),
                             ("score_kind", a.score_kind)) if v is not None}
    payload = None

    if a.declaration:
        print(THE_DECLARATION)
        return 0
    if a.build:
        print("Building the prior from %s ..." % MSA_DIR)
        payload = build()
    if a.query:
        gene, pos, ref, alt = a.query
        payload = Prior(cfg or None).call(gene, int(pos), ref, alt)
        print(json.dumps(payload, indent=1))
    if a.selftest:
        n, tot, res = selftest()
        payload = {"n_passed": n, "n_total": tot, "results": res}
        if n != tot:
            if a.out:
                json.dump(payload, open(a.out, "w", encoding="utf-8"), indent=1)
            return 1
    if a.score:
        payload = score_on_validation(Prior(cfg or None))
    if a.sweep:
        payload = sweep()
    if payload is None:
        ap.print_help()
        return 0
    if a.out:
        json.dump(payload, open(a.out, "w", encoding="utf-8"), indent=1, default=str)
        print("\nwritten: %s" % a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
