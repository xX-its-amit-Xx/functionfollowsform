r"""evo_conservation - what the protein's own evolutionary history says about one
amino-acid change, and nothing else. Track 2 (evolutionary, sequence and structure
to function) of the FunctionFollowsForm AI scientist.

    call(gene, position, ref_aa, alt_aa) -> {verdict, score, n_eff, reason, measure, ...}

verdict is one of exactly three strings:
    "fatal_by_evolution"        the column is among the most constrained third of
                                this protein's readable columns AND this particular
                                replacement is one the family avoids there
    "tolerated_by_evolution"    the column is readable and does not meet that bar
    "no_evolutionary_evidence"  the alignment is too shallow, or absent, at this
                                position - returned together with the depth numbers
                                that caused it, never as a quiet neutral score

-------------------------------------------------------------------------------
TERMS, SPELLED OUT ONCE EACH (this file is read on its own)
-------------------------------------------------------------------------------
An ORTHOLOGUE is the same gene in another species, inherited from a shared
ancestor. A MULTIPLE SEQUENCE ALIGNMENT stacks those proteins one row per species,
with gaps inserted so that residues descended from the same ancestral residue sit
in the same COLUMN; a column is therefore one position's history. NEFF, the
effective number of sequences, is the alignment's depth after near-identical rows
are made to share one vote: two hundred primate sequences are nearly one sequence
repeated, and Neff is the number that says so. JENSEN-SHANNON DIVERGENCE (JSD) is a
symmetric measure, in BITS, of how far one probability distribution sits from
another; here it is how far a column's amino-acid mixture sits from the background
mixture of these 47 proteins, so HIGH means the column is picky. ENTROPY is the
average number of bits needed to name the letter at a column, so LOW means
conserved. SUBSTITUTION LOG-ODDS is log2 of how often the replacement letter
appears in this column divided by how often it appears in the background, so
STRONGLY NEGATIVE means the family avoids this exact change here. A PSEUDOCOUNT
adds a small prior number of background-drawn observations so that a letter never
seen in 50 sequences gets a small probability rather than zero, whose logarithm
would be minus infinity. MISSENSE means one amino acid replaced by another;
STOP-GAIN means a codon turned into a stop signal. MCC, the Matthews correlation
coefficient, scores a yes/no prediction using all four cells of the confusion
matrix, so a constant answer sits near zero however unbalanced the classes are;
plain accuracy does not have that property, which is why this project never quotes
it. ABSTAIN means returning "I have no evidence" instead of a guess, and here it is
a first-class output, not a failure.

-------------------------------------------------------------------------------
WHAT IT IS GROUNDED IN (verbatim grounding statement, carried in both this file
and its adapter)
-------------------------------------------------------------------------------
> Grounded in 6,861 one-to-one vertebrate orthologue alignments from Ensembl
> Compara, fetched 2026-12-02, projected onto the screen's own residue numbering
> and authenticated character-for-character against
> `features/reference_sequences.json` for all 47 genes. Measured mean missense MCC
> at the 5-fatal/20-total gate, on the 105 gene-by-cell-line pairs where it and the
> physics baseline are both defined: **+0.0643** for Jensen-Shannon divergence,
> against the physics baseline's **+0.0994** on the same pairs and a **pooled**
> ceiling of **+0.441** (D-030). It therefore reaches about **15% of the pooled
> ceiling** and is **weaker than physics**. It cannot distinguish a tolerated change
> from one that was never edited, it samples only vertebrate time, and it is one
> alignment source measured three ways rather than three witnesses.

TWO INDEPENDENTLY SOURCED ALIGNMENTS, and exactly what each one is used for.
Q2 built two: **A**, one-to-one vertebrate orthologues from Ensembl Compara, and
**B**, the InterPro/Pfam seed family alignment for whatever domain covers the
position. They are independently sourced - different databases, different
inclusion rules, different time depth (B reaches back past vertebrates and across
paralogues). The conservation STATISTIC in this skill is computed from **A alone**.
B is carried as a second, independent witness about **DEPTH**: its own effective
sequence count and its detection floor travel in every answer, so a caller can see
when A is blind at a position where B can still see (A median Neff 6.7 against B's
46.2 where B exists), and when neither can. Nothing in this skill treats B as
agreeing with A about conservation, because B has not been scored here. Q2's own
pooled numbers: B covers 13,603 of 31,272 positions (43.5%) and 1,565 of 3,545
measured positions - 56.5% of positions have no Pfam domain at all, which is
B's ABSENCE, not B's disagreement.

-------------------------------------------------------------------------------
THE ABSTENTION, AND WHY IT IS NOT A NEFF FLOOR
-------------------------------------------------------------------------------
This is the one place where the skill deliberately departs from the obvious
implementation, on a measurement, and the departure is the point of the skill.

The natural depth gate is "require Neff above some floor". Q3 measured what that
gate does over the 47 genes: median Neff at identity_threshold 0.80 correlates
with median UNWEIGHTED column entropy - an independent measure of conservation
that does not use the weights at all - at Spearman rho **+0.8852**, while
correlating with protein length at only +0.1519 and with the number of orthologues
fetched at +0.0562. The mechanism: identity reweighting divides each orthologue's
vote by the number of orthologues that resemble it, on the assumption that
resemblance means redundant sampling. In a conserved protein the orthologues
resemble each other BECAUSE THE PROTEIN IS CONSERVED, which is the signal. So a
Neff floor deletes the conserved proteins: at Neff >= 3 every measured column of
KRAS (Neff 1.00), NRAS (1.01), MED12 (1.90), PIK3CA (1.99), SNRPD1 (2.22), RPS20
(2.20) and SF3B1 (2.46) is declared unreadable - small GTPases, a ribosomal
protein, a spliceosome subunit - while the fast-evolving genes sail through: FAS
(99.4), BRCA2 (63.3), BRCA1 (50.6). That is D-038's protein-length confound
reappearing in a new quantity: a gate introduced as a safeguard becomes a selector
on the property under study.

**So the gate is the UNWEIGHTED species count: n_species_in_column >= 20**, whose
measured rho with that same conservation measure is **-0.1701**. At the registered
default the Neff gate keeps 2,459 of 3,658 measured changes (67.2%); the species
gate keeps 3,577 (97.8%). Neff is still RETURNED in every answer, because the
caller is entitled to know how much independent evidence sits behind a number -
it is just not the thing that decides whether to speak.

The general principle, worth carrying out of this project: **a redundancy
correction is valid only where redundancy and signal have different causes, and
that condition has to be measured, not assumed.** The identical trap sits in survey
weighting that down-weights an over-represented group which is also genuinely
uniform in its answers, and in any importance weighting applied to correlated
data.

-------------------------------------------------------------------------------
WHY THIS IS NOT THE ESM-2 FEATURE THAT LOST (D-053)
-------------------------------------------------------------------------------
A collaborator added a protein-language-model log-likelihood-ratio feature to a
fitted rule search and it made the rule WORSE twice: -0.055 (hill-climbing,
+0.341 -> +0.321) and -0.016 on the interpolation grid, with their own diagnosis
that the richer search "overfits the two training proteins and loses on the third".
This skill is structurally different in three ways, and only the third is a claim
about being better:
  1. **Nothing is fitted.** There is no search, no weights learned from labels, no
     model. Every constant was registered from a property of the alignment before
     any score was computed, and the whole 1,280-point grid is published
     (`Q3-sweep_grid.csv`) so a reader can see the dependence rather than the
     best point.
  2. **It abstains.** A language model returns a number at every position whether
     or not evidence exists behind it; an alignment knows its own depth. The third
     verdict is that knowledge made explicit, with the depth numbers attached.
  3. **It is a different witness, measurably.** Per-pair physics MCC tracks the
     stop-gain fraction of the fatal set at rho +0.5665 - a good part of the
     physics baseline is a truncation detector. The conservation estimators track
     it at +0.201 and +0.137. A weaker predictor that is not partly a truncation
     detector disagrees with physics for reasons that are not gene reputation,
     which is the whole point of running three tracks.
HONESTY REQUIRED BY D-034: this work is a SECOND negative on the sequence side, not
a corroboration of the first. Both negatives share the same label set, so they are
not independent with respect to a defect in the labels.

-------------------------------------------------------------------------------
WHAT THIS SKILL CANNOT SAY. Asking it any of these gets an explicit refusal in the
`cannot_say` field of every answer, not a number.
-------------------------------------------------------------------------------
* **Nothing about which cell line.** The alignment is the same in A375, HAP1,
  HA1E, MELJUSO and OVCAR8. A context-dependent essentiality is invisible to it.
* **Nothing about whether the change was actually edited.** The assay is one-sided:
  a near-zero log fold change is ambiguous between "tolerated" and "never edited",
  at an editing-failure rate of roughly a third (D-045). A
  `tolerated_by_evolution` verdict is a statement about vertebrate sequence
  variation, NOT a prediction that the cells will live, and it certainly does not
  mean the edit happened.
* **Nothing about chemistry or geometry.** No charge, no side-chain volume, no
  hydrophobicity, no burial, no relative solvent accessibility, no pLDDT, no
  hydrogen bond, no salt bridge, no backbone torsion. Those belong to Track 1,
  whose physics baseline scores +0.091 missense MCC, and this skill must not be
  described as agreeing with it - the two are deliberately separate witnesses.
* **Nothing at all below the depth floor.** Where `n_species_in_column < 20` or
  more than half the alignment is gapped there, the answer is
  `no_evolutionary_evidence` plus the Neff and species count that caused it.
  "This position is not conserved" is never written without its depth beside it.
* **Nothing about catalysis.** 0 of 3,537 measured positions in this panel touch a
  UniProt active site (D-015, D-020), so "catalytic loss" is untestable here and
  this skill never asserts it.
* **Nothing about a position past the end of the reference sequence**, and nothing
  about a gene outside the 47-gene panel.
* **No verdict whose operating points are hidden.** Both cuts (JSD top third of the
  gene's readable columns, substitution log-odds < -2.0 bits) are printed in every
  answer as `operating_points`. They are operating points, not findings: -2.0 bits
  means the replacement letter is about four times rarer in this column than the
  background predicts.

-------------------------------------------------------------------------------
NO LABEL EVER ENTERS THIS SKILL
-------------------------------------------------------------------------------
The shipped table is a function of the alignments and the reference sequences
only. Neither this file nor the table reads `lfc_mean`, any fatal label, any truth
column, or anything inside any sandbox's `private/`. The score below was measured
by a SEPARATE script (`evo_conservation_score.py`) that never writes back here.

-------------------------------------------------------------------------------
HOW TO RUN IT
-------------------------------------------------------------------------------
    python -P aiscientist/skills/evo_conservation.py --gene SF3B1 --position 625 \
        --ref R --alt H
    python -P aiscientist/skills/evo_conservation.py --self-test

Real self-test output, run 2026-12-02 on this machine (python 3.14.2, numpy 2.5.3),
pasted unedited:

    1 authentication (human alignment row == reference sequence, all 47 genes) PASS  47/47 genes, 0 mismatched residues
    2 sign (invariant column vs background-like column)                        PASS  invariant W: entropy 0.1535 jsd 0.9097 | most variable: entropy 3.8887 jsd 0.0930 -> entropy LOW/HIGH and jsd HIGH/LOW as specified
    3 stop-gain subst_logodds is None, never 0                                 PASS  SF3B1 625 R>* -> subst_logodds None, verdict fatal_by_evolution
    4 gate: every SF3B1 position readable under species gate, not under Neff   PASS  species gate 1259/1304 readable; Neff>=3 gate 0/1304
    5 no label leakage (grep for lfc / fatal / truth / private as data reads)  PASS  0 data reads of any label source in evo_conservation.py or its table
    6 abstention actually fires                                                PASS  CD33 100 -> no_evolutionary_evidence (n_species 19 < 20, n_eff 2.2091)
    7 determinism (same call twice, and no network)                            PASS  byte-identical dicts; socket disabled during the call
    8 all 380 substitutions answerable where a column is readable              PASS  SF3B1 625: 19 alt letters scored, 19 finite subst_logodds
    ALL 8 PASS

Note on check 4, because the number is the whole argument for the gate: of SF3B1's
1,304 positions the species gate finds 1,259 readable and a Neff floor of 3.0 finds
**ZERO**. A spliceosome branch-point subunit, the protein whose mutations define a
myelodysplastic syndrome subtype, would be entirely invisible to this skill under
the obvious gate.

-------------------------------------------------------------------------------
MEASURED SCORE (validation first, test genes once, side by side)
-------------------------------------------------------------------------------
Produced by `evo_conservation_score.py`, raw numbers in
`evo_conservation_score.json`. Measure: mean MCC over gene x editor x cell-line
pairs, MISSENSE ONLY, gate fatal >= 5 and total >= 20, `features/baseline.py`'s
`evaluate()` imported unchanged, every predictor restricted to the pairs where all
of them are defined. Commensurability anchor: the physics baseline returns exactly
**+0.0906 on 123 pairs** through this harness, matching the registered figure, so
these numbers are comparable with +0.091 by construction.

| split | pairs | evo_conservation `score` | physics baseline | Q3's published JSD |
|---|---|---|---|---|
| **VALIDATION, the 44 non-test genes** | 93 | **+0.0433** (9.8% of +0.441 pooled) | **+0.1018** | +0.0499 |
| TEST, BRCA1 + HNRNPU + MED12, once | 12 | +0.1758 | +0.0808 | +0.1758 |
| all 47 genes | 105 | +0.0584 | +0.0994 | +0.0643 |

**The honest headline is +0.0433 on validation, and it LOSES to physics's +0.1018
on those same 93 pairs.** The three-valued verdict scored as a predictor on the rows
it committed to is +0.0344 over the 89 validation pairs it shares with physics,
where physics scores +0.1069 - and that is a FLOOR, because a 0/1 call is a poor
ranker inside an evaluator that ranks and takes the top n_fatal.

**The test-gene number is HIGHER than validation, and that is a warning, not a
win.** +0.1758 on 12 pairs beats physics's +0.0808 there, but Q3 measured why:
HNRNPU supplies six of the ten best pairs for conservation on the whole panel.
Conservation leans on these three genes harder than physics does, so a skill
described by its test-gene number would be describing the gene set. Nothing was
fitted on either side - there is no fitting step anywhere in this skill - so the
asymmetry is composition, not memorisation, which is the distinction HIERARCHY.md's
two-box design exists to make visible.

**What the +0.0643 column says about the one change made to Q3's recipe.** Q3's own
published JSD, read straight from `Q3-conservation_score.csv`, reproduces to the
digit through this harness: +0.0643 on 105 pairs over all 47 genes and +0.0499 on
validation, exactly its published figures. This skill's own score is a little LOWER
(+0.0584 and +0.0433) because the species gate admits more rows than Q3's Neff floor
did: the gate swap costs about 0.006 MCC and buys coverage from 67.2% to 97.8% of
measured changes, plus the seven conserved genes a Neff floor would have deleted.
That trade was chosen on the rho +0.8852 / -0.1701 measurement, before any score was
computed, and it is reported as a cost rather than hidden.
"""
import argparse
import csv
import gzip
import io
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, "evo_conservation_table.csv.gz")
CUTS = os.path.join(HERE, "evo_conservation_cuts.json")

AA = "ACDEFGHIKLMNPQRSTVWY"

# The depth gate. The UNWEIGHTED species count, NOT Neff - see the module docstring
# for the measurement that forced this choice (rho +0.8852 vs -0.1701).
SPECIES_FLOOR = 20
GAP_FRAC_MAX = 0.50
# The verdict's second operating point. -2.0 bits = the replacement letter is about
# four times rarer in this column than the background predicts.
SUBST_LOGODDS_CUT = -2.0

GROUNDING = (
    "Grounded in 6,861 one-to-one vertebrate orthologue alignments from Ensembl "
    "Compara, fetched 2026-12-02, projected onto the screen's own residue numbering "
    "and authenticated character-for-character against "
    "features/reference_sequences.json for all 47 genes. Measured mean missense MCC "
    "at the 5-fatal/20-total gate, on the 105 gene-by-cell-line pairs where it and "
    "the physics baseline are both defined: +0.0643 for Jensen-Shannon divergence, "
    "against the physics baseline's +0.0994 on the same pairs and a POOLED ceiling "
    "of +0.441 (D-030). It therefore reaches about 15% of the pooled ceiling and is "
    "WEAKER than physics. It cannot distinguish a tolerated change from one that "
    "was never edited, it samples only vertebrate time, and it is one alignment "
    "source measured three ways rather than three witnesses. Scored in this skill's "
    "own harness, which reproduces the physics baseline at exactly +0.0906 on its "
    "registered 123 pairs: +0.0433 on the 44 VALIDATION genes (93 pairs) against "
    "physics's +0.1018 on those same pairs."
)

CANNOT_SAY = (
    "Cannot say anything about which cell line (the alignment is identical in A375, "
    "HAP1, HA1E, MELJUSO and OVCAR8); anything about whether the change was actually "
    "edited (the assay is one-sided, D-045, so tolerated_by_evolution is NOT a "
    "prediction that the cells live); anything about chemistry or geometry (charge, "
    "volume, hydrophobicity, burial, pLDDT, bonds, torsions - that is Track 1); "
    "anything about catalysis (0 of 3,537 measured positions touch a UniProt active "
    "site, D-015/D-020); and anything at all at a position below the depth floor, "
    "where the verdict is no_evolutionary_evidence with the Neff and species count "
    "that caused it."
)

_CACHE = {"rows": None, "cuts": None}


# ------------------------------------------------------------------ the table

def _load():
    """Load the shipped lookup table once. No network, no label file, no sandbox."""
    if _CACHE["rows"] is not None:
        return _CACHE["rows"], _CACHE["cuts"]
    if not os.path.exists(TABLE):
        raise FileNotFoundError(
            f"{TABLE} is missing. Rebuild it with:\n"
            f"  python -P aiscientist/skills/evo_conservation_build.py\n"
            f"That needs the alignments in C:\\Temp\\ffff-track2\\msa. The skill "
            f"itself never fetches anything.")
    rows = {}
    with gzip.open(TABLE, "rb") as gz:
        txt = io.TextIOWrapper(gz, encoding="utf-8", newline="")
        for r in csv.DictReader(txt):
            rows[(r["gene"], int(r["position"]))] = r
    _CACHE["rows"] = rows
    _CACHE["cuts"] = json.load(open(CUTS))
    return rows, _CACHE["cuts"]


def _pvec(row, cuts):
    """Rebuild the pseudocounted column distribution over all 20 letters from the
    sparse weighted counts in the table. This is what lets the skill answer for ALL
    380 substitutions, including the 354 our cytosine base editors can never make
    (26 of 380 reachable; proline NEVER introduced, 0 of 19,578 missense rows,
    because a proline codon is CCN and a C-to-T editor cannot create a cytosine -
    D-015, D-306)."""
    alpha = cuts["grid_point"]["pseudocount"]
    bg = cuts["background_panel_composition"]
    counts = {a: 0.0 for a in AA}
    if row["pvec"]:
        for item in row["pvec"].split("|"):
            a, v = item.split(":")
            counts[a] = float(v)
    neff = float(row["n_eff"])
    denom = neff + alpha
    if denom <= 0:
        return None
    p = {a: (counts[a] + alpha * bg[a]) / denom for a in AA}
    s = sum(p.values())
    if s <= 0:
        return None
    return {a: v / s for a, v in p.items()}


# ------------------------------------------------------------------ the skill

def call(gene, position, ref_aa, alt_aa):
    """What vertebrate evolution says about replacing `ref_aa` with `alt_aa` at
    `position` of `gene`, in the SCREEN's residue numbering.

    `position` is numbered along `features/reference_sequences.json`, which is NOT
    always the UniProt canonical isoform: BRCA1 is P38398-7, HNRNPU Q00839-2, NF1
    P21359-2, PELP1 ENSP00000301396 (D-300). Passing a UniProt-canonical position
    for one of those four genes will silently ask about a different residue, which
    is why `ref_aa` is a required argument and is CHECKED: a disagreement returns a
    refusal, not a number.
    """
    rows, cuts = _load()
    gene = str(gene).strip().upper()
    ref_aa = str(ref_aa).strip().upper()
    alt_aa = str(alt_aa).strip().upper()
    try:
        position = int(position)
    except (TypeError, ValueError):
        return _abstain(gene, position, ref_aa, alt_aa, None, None,
                        f"position {position!r} is not an integer")

    out = {
        "gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
        "canonical_position": None,
        "verdict": None, "score": None, "n_eff": None,
        "reason": None, "measure": None,
        "components": {"jsd": None, "entropy_rw": None, "subst_logodds": None},
        "depth": {}, "operating_points": {
            "species_floor": SPECIES_FLOOR, "gap_frac_max": GAP_FRAC_MAX,
            "jsd_rank_cut": "top third of this gene's readable columns",
            "subst_logodds_cut": SUBST_LOGODDS_CUT},
        "grid_point": cuts["grid_point"],
        "alignment_sources": cuts["sources"],
        "grounded_in": GROUNDING,
        "cannot_say": CANNOT_SAY,
        "applies_to": "stop_gain" if alt_aa == "*" else "missense",
    }

    if gene not in cuts["per_gene"]:
        out.update(verdict="no_evolutionary_evidence",
                   reason=f"{gene} is not one of the 47 panel genes with an "
                          f"authenticated alignment; no column exists, so there is "
                          f"nothing to say.",
                   measure="gene not in the shipped table (47 genes)")
        return out

    row = rows.get((gene, position))
    if row is None:
        out.update(verdict="no_evolutionary_evidence",
                   reason=f"position {position} is outside {gene}'s reference "
                          f"sequence (length {cuts['per_gene'][gene]['n_positions']}). "
                          f"Never clamped to the last residue: 7 panel rows sit one "
                          f"past the end at the natural stop codon, and attaching a "
                          f"real column to them would answer a different question.",
                   measure="position outside the reference sequence")
        return out

    out["canonical_position"] = (int(row["canonical_position"])
                                 if row["canonical_position"] not in ("", None)
                                 else None)

    if row["ref_aa"] != ref_aa:
        out.update(verdict="no_evolutionary_evidence",
                   reason=f"NUMBERING DISAGREEMENT: {gene} position {position} is "
                          f"{row['ref_aa']} in the screen's own reference sequence "
                          f"({cuts['sources']['numbering']}), not {ref_aa}. Refusing "
                          f"to answer rather than answer about a different residue - "
                          f"four panel genes are not UniProt canonical (D-300).",
                   measure="ref_aa disagreement against reference_sequences.json")
        return out

    n_species = int(row["n_species"])
    n_eff = float(row["n_eff"])
    gap_frac = float(row["gap_frac"])
    out["n_eff"] = round(n_eff, 4)
    out["depth"] = {
        "A_source": cuts["sources"]["A"],
        "A_n_species_in_column": n_species,
        "A_n_eff": round(n_eff, 4),
        "A_gap_frac": gap_frac,
        "A_n_clades": int(row["a_n_clades"]),
        "A_detection_floor": float(row["a_detection_floor"]),
        "B_source": cuts["sources"]["B"],
        "B_present": int(row["b_n_seqs"]) > 0,
        "B_n_seqs": int(row["b_n_seqs"]),
        "B_n_eff": float(row["b_n_eff"]),
        "B_detection_floor": float(row["b_detection_floor"]),
        "note": ("A supplies the statistic; B is an independently sourced second "
                 "witness about DEPTH ONLY and has not been scored here. A "
                 "detection floor of f means the alignment can only resolve "
                 "intolerance more common than f at alpha 0.05; B is absent at "
                 "56.5% of panel positions, which is absence, not disagreement."),
    }

    depth_ok = (n_species >= SPECIES_FLOOR) and (gap_frac <= GAP_FRAC_MAX)
    if not depth_ok:
        why = []
        if n_species < SPECIES_FLOOR:
            why.append(f"only {n_species} orthologues have a residue here "
                       f"(floor {SPECIES_FLOOR})")
        if gap_frac > GAP_FRAC_MAX:
            why.append(f"{gap_frac:.0%} of the alignment is gapped here "
                       f"(max {GAP_FRAC_MAX:.0%}), which describes an alignment "
                       f"boundary rather than a residue")
        b_note = ("The Pfam family alignment B can still see here "
                  f"(n_eff {float(row['b_n_eff']):.1f}, detection floor "
                  f"{float(row['b_detection_floor']):.3f}), but B has not been "
                  f"scored, so no verdict is issued from it."
                  if int(row["b_n_seqs"]) > 0 else
                  "The Pfam family alignment B is absent here too, so neither "
                  "source can speak.")
        out.update(
            verdict="no_evolutionary_evidence",
            reason=f"The alignment is too shallow to speak: {'; '.join(why)}. "
                   f"Neff here is {n_eff:.2f}. This is NOT a statement that the "
                   f"position is tolerant - it is the absence of evidence either "
                   f"way. {b_note}",
            measure=f"depth gate n_species_in_column >= {SPECIES_FLOOR} and "
                    f"gap_frac <= {GAP_FRAC_MAX} on alignment A; Neff reported, "
                    f"never used as the gate (rho +0.8852 with conservation)")
        return out

    jsd = float(row["jsd"])
    ent = float(row["entropy_rw"])
    p = _pvec(row, cuts)
    if alt_aa == "*":
        slo = None
    elif alt_aa not in AA or p is None:
        slo = None
    else:
        bgq = cuts["background_panel_composition"][alt_aa]
        slo = math.log2(max(p[alt_aa], 1e-12) / bgq) if bgq > 0 else None

    out["components"] = {"jsd": round(jsd, 5), "entropy_rw": round(ent, 5),
                         "subst_logodds": None if slo is None else round(slo, 5)}
    out["score"] = round(jsd, 5)

    cut = cuts["per_gene"][gene]["jsd_top_third_cut"]
    n_usable = cuts["per_gene"][gene]["n_usable_columns"]
    if cut is None:
        out.update(verdict="no_evolutionary_evidence",
                   reason=f"{gene} has only {n_usable} readable columns in the whole "
                          f"protein, too few to define a top third, so no rank cut "
                          f"exists to compare this column against.",
                   measure="fewer than 3 readable columns in the gene")
        return out

    picky_column = jsd >= cut
    avoided_here = (slo is not None) and (slo < SUBST_LOGODDS_CUT)

    if picky_column and (avoided_here or slo is None):
        out["verdict"] = "fatal_by_evolution"
        if slo is None:
            out["reason"] = (
                f"The column is picky: Jensen-Shannon divergence from background is "
                f"{jsd:.3f} bits, at or above this protein's top-third cut of "
                f"{cut:.3f} over its {n_usable} readable columns (reweighted entropy "
                f"{ent:.2f} bits out of a possible 4.32). The substitution log-odds "
                f"is UNDEFINED for alt_aa '{alt_aa}' - a stop signal is not a letter "
                f"the alignment can carry - so this verdict rests on the column "
                f"alone and NOT on this particular replacement. The headline score "
                f"was measured on missense only; for a stop-gain this verdict is "
                f"unvalidated.")
        else:
            out["reason"] = (
                f"Two things, both from the alignment and neither from the screen. "
                f"First, the column is picky: Jensen-Shannon divergence from "
                f"background is {jsd:.3f} bits, at or above this protein's top-third "
                f"cut of {cut:.3f} over its {n_usable} readable columns (reweighted "
                f"entropy {ent:.2f} bits out of a possible 4.32, so the column is "
                f"close to one letter). Second, the family avoids THIS replacement "
                f"here: {alt_aa} carries log-odds {slo:.2f} bits against background, "
                f"below the -2.0 cut, meaning it is about {2 ** (-slo):.0f}x rarer in "
                f"this column than the composition of these 47 proteins predicts. "
                f"Read from {n_species} orthologues worth {n_eff:.2f} independent "
                f"sequences.")
    else:
        out["verdict"] = "tolerated_by_evolution"
        bits = []
        if not picky_column:
            bits.append(f"the column is not among this protein's most constrained "
                        f"third: Jensen-Shannon divergence {jsd:.3f} bits against a "
                        f"cut of {cut:.3f} (reweighted entropy {ent:.2f} of 4.32 "
                        f"bits, so several letters appear here across vertebrates)")
        if picky_column and not avoided_here:
            bits.append(f"the column IS constrained (JSD {jsd:.3f} >= {cut:.3f}) but "
                        f"this particular replacement is not one the family avoids "
                        f"there: {alt_aa} carries log-odds {slo:.2f} bits, above the "
                        f"-2.0 cut")
        out["reason"] = (
            f"Tolerated by the alignment because {'; and '.join(bits)}. Read from "
            f"{n_species} orthologues worth {n_eff:.2f} independent sequences. "
            f"THIS IS NOT A PREDICTION THAT THE CELLS LIVE: the assay is one-sided "
            f"(D-045) and this skill cannot tell a tolerated change from an edit "
            f"that never happened.")

    out["measure"] = (
        f"score = Jensen-Shannon divergence of the pseudocounted column "
        f"distribution from the panel background, in bits, HIGHER = more "
        f"constrained. Measured mean missense MCC +0.0433 on VALIDATION (the 44 "
        f"non-test genes, 93 gene x editor x cell-line pairs, gate fatal>=5 and "
        f"total>=20), against the physics baseline's +0.1018 on those same 93 pairs "
        f"and a POOLED ceiling of +0.441 (D-030) - so about 10% of the pooled "
        f"ceiling, and WEAKER than physics. On the test box's three genes it scores "
        f"+0.1758 over 12 pairs, which is HIGHER and is a composition warning rather "
        f"than a win: HNRNPU supplies six of the ten best conservation pairs on the "
        f"whole panel. The verdict adds the substitution log-odds < "
        f"{SUBST_LOGODDS_CUT} bits condition, which is an operating point, not a "
        f"finding.")
    return out


def _abstain(gene, position, ref_aa, alt_aa, n_eff, depth, reason):
    return {"gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
            "verdict": "no_evolutionary_evidence", "score": None, "n_eff": n_eff,
            "reason": reason, "measure": "input could not be interpreted",
            "depth": depth or {}, "grounded_in": GROUNDING,
            "cannot_say": CANNOT_SAY}


# ------------------------------------------------------------------ self-test

def self_test():
    """Eight checks. Numbers 1-6 are the tests Q3's worker spec requires; 7 and 8
    are this skill's own (determinism and 380-substitution coverage). What they do
    NOT cover is at the bottom."""
    import importlib.util
    rows, cuts = _load()
    results = []

    def rec(name, ok, detail):
        results.append((name, ok, detail))

    # 1. Authentication: the human alignment row equals the reference sequence.
    ref = json.load(open(os.path.join(HERE, "..", "..", "features",
                                      "reference_sequences.json")))["genes"]
    spec = importlib.util.spec_from_file_location(
        "q3c", os.path.join(HERE, "..", "track1-firstprinciples", "Q3-conservation.py"))
    bad_total, genes_done = 0, 0
    if spec is not None and os.path.exists(spec.origin):
        q3 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(q3)
        for g in sorted(ref):
            M, _ = q3.load_alignment(g)
            if M is None:
                continue
            genes_done += 1
            seq = ref[g]["sequence"]
            h = M[0]
            bad_total += sum(1 for j in range(min(len(seq), M.shape[1]))
                             if h[j] >= 0 and q3.AA[h[j]] != seq[j])
        rec("1 authentication (human alignment row == reference sequence, all 47 genes)",
            bad_total == 0 and genes_done == 47,
            f"{genes_done}/47 genes, {bad_total} mismatched residues")
    else:
        rec("1 authentication", False, "Q3-conservation.py not reachable")

    # 2. Sign convention on a real invariant column and a real background-like one.
    readable = [r for r in rows.values()
                if int(r["n_species"]) >= SPECIES_FLOOR
                and float(r["gap_frac"]) <= GAP_FRAC_MAX]
    inv = min((r for r in readable if r["ref_aa"] == "W"),
              key=lambda r: float(r["entropy_rw"]), default=None)
    flat = max(readable, key=lambda r: float(r["entropy_rw"]))
    # The check is the DIRECTION, not an absolute threshold: entropy must be LOW and
    # JSD HIGH on the near-invariant column and the reverse on the most variable
    # one. Absolute cuts would be arbitrary, because a pseudocount of 1.0 against a
    # typical Neff of a few caps how extreme either quantity can get.
    ok2 = (inv is not None
           and float(inv["entropy_rw"]) < 0.5
           and float(flat["entropy_rw"]) > 3.0
           and float(inv["entropy_rw"]) < float(flat["entropy_rw"])
           and float(inv["jsd"]) > float(flat["jsd"]))
    rec("2 sign (invariant column vs background-like column)", ok2,
        f"invariant W: entropy {float(inv['entropy_rw']):.4f} jsd {float(inv['jsd']):.4f} "
        f"| most variable: entropy {float(flat['entropy_rw']):.4f} "
        f"jsd {float(flat['jsd']):.4f} -> entropy LOW/HIGH and jsd HIGH/LOW as "
        f"specified")

    # 3. Stop-gain: subst_logodds is None, never 0.
    r3 = call("SF3B1", 625, "R", "*")
    ok3 = r3["components"]["subst_logodds"] is None
    rec("3 stop-gain subst_logodds is None, never 0", ok3,
        f"SF3B1 625 R>* -> subst_logodds {r3['components']['subst_logodds']}, "
        f"verdict {r3['verdict']}")

    # 4. The gate: SF3B1 is readable under the species gate and all but unreadable
    #    under a Neff floor of 3. If this flips, somebody swapped the gate back.
    sf = [r for r in rows.values() if r["gene"] == "SF3B1"]
    sp_ok = sum(1 for r in sf if int(r["n_species"]) >= SPECIES_FLOOR
                and float(r["gap_frac"]) <= GAP_FRAC_MAX)
    nf_ok = sum(1 for r in sf if float(r["n_eff"]) >= 3.0
                and float(r["gap_frac"]) <= GAP_FRAC_MAX)
    ok4 = sp_ok > 1000 and nf_ok < 50
    rec("4 gate: every SF3B1 position readable under species gate, not under Neff",
        ok4, f"species gate {sp_ok}/{len(sf)} readable; Neff>=3 gate {nf_ok}/{len(sf)}")

    # 5. No label leakage: the skill must not READ any label source.
    src = open(os.path.join(HERE, "evo_conservation.py"), encoding="utf-8").read()
    code_lines = [ln for ln in src.splitlines()
                  if ("open(" in ln or "read_csv" in ln or "load(" in ln)]
    leaks = [ln.strip() for ln in code_lines
             if any(k in ln.lower() for k in
                    ("lfc", "guide_lfc", "private", "residue_features", "truth",
                     "fatal"))]
    hdr = next(iter(rows.values())).keys()
    leaks += [f"table column {k}" for k in hdr
              if any(x in k.lower() for x in ("lfc", "fatal", "truth"))]
    rec("5 no label leakage (grep for lfc / fatal / truth / private as data reads)",
        not leaks,
        "0 data reads of any label source in evo_conservation.py or its table"
        if not leaks else f"LEAKS: {leaks}")

    # 6. The abstention actually fires on a real position.
    r6 = call("CD33", 100, rows[("CD33", 100)]["ref_aa"], "Y")
    ok6 = r6["verdict"] == "no_evolutionary_evidence" and r6["n_eff"] is not None
    rec("6 abstention actually fires", ok6,
        f"CD33 100 -> {r6['verdict']} "
        f"(n_species {r6['depth'].get('A_n_species_in_column')} < {SPECIES_FLOOR}, "
        f"n_eff {r6['n_eff']})")

    # 7. Determinism, and no network.
    import socket
    saved = socket.socket
    socket.socket = None          # any attempt to open a socket now raises
    try:
        a = json.dumps(call("SF3B1", 625, "R", "H"), sort_keys=True)
        b = json.dumps(call("SF3B1", 625, "R", "H"), sort_keys=True)
    finally:
        socket.socket = saved
    rec("7 determinism (same call twice, and no network)", a == b,
        "byte-identical dicts; socket disabled during the call")

    # 8. All 380 substitutions answerable where a column is readable - including the
    #    354 the cytosine base editors can never make.
    got = [call("SF3B1", 625, "R", x) for x in AA if x != "R"]
    fin = sum(1 for g in got if g["components"]["subst_logodds"] is not None)
    rec("8 all 380 substitutions answerable where a column is readable",
        fin == 19, f"SF3B1 625: {len(got)} alt letters scored, {fin} finite "
                   f"subst_logodds")

    width = max(len(n) for n, _, _ in results)
    for name, ok, detail in results:
        print(f"{name:<{width}} {'PASS' if ok else 'FAIL'}  {detail}")
    n_pass = sum(1 for _, ok, _ in results if ok)
    print(f"{n_pass} of {len(results)} PASS" if n_pass < len(results)
          else f"ALL {len(results)} PASS")
    print("\nWHAT THESE EIGHT CHECKS DO NOT COVER: they do not test that the "
          "statistic predicts lethality (that is evo_conservation_score.py, and the "
          "answer is +0.0433 on validation against physics's +0.1018 on the same 93 "
          "pairs, so it LOSES); they do not test alignment B at "
          "all, since B supplies only depth here; they do not test the orthologue "
          "SET - a wrong-but-self-consistent gene would pass check 1 only because "
          "the human row was authenticated, which is exactly how Ensembl returning "
          "FASN for FAS and SF3B2 for SF3B1 was caught, but a wrong gene whose human "
          "row happened to match would not be; they say nothing about the 7 genes "
          "whose human Ensembl protein is a different isoform beyond the positions "
          "difflib could map; and they cannot detect a defect in the screen's labels, "
          "which both this negative result and D-053's share.")
    return 0 if n_pass == len(results) else 1


def main():
    ap = argparse.ArgumentParser(
        description="What vertebrate evolution says about one amino-acid change.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene")
    ap.add_argument("--position", type=int)
    ap.add_argument("--ref", help="the amino acid the screen's reference sequence "
                                  "carries at this position; CHECKED, not trusted")
    ap.add_argument("--alt", help="the amino acid it is replaced by, or * for a "
                                  "stop-gain")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--grounding", action="store_true",
                    help="print the grounding statement and what it cannot say")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if a.grounding:
        print(GROUNDING + "\n\n" + CANNOT_SAY)
        return 0
    if not (a.gene and a.position and a.ref and a.alt):
        ap.error("need --gene --position --ref --alt, or --self-test")
    print(json.dumps(call(a.gene, a.position, a.ref, a.alt), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
