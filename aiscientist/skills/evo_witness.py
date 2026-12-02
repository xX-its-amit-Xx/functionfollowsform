#!/usr/bin/env python
r"""evo_witness - the two-witness audit: where evolution and physics disagree about
one amino-acid change, which of them has evidence behind it, and what the measured
fatal rate is in that disagreement cell. Track 2 of the FunctionFollowsForm AI
scientist.

    audit(gene, position, ref_aa, alt_aa) -> dict

WHY THIS SKILL AND NOT A FOURTH CONSERVATION SCORE. The conservation verdict itself
is a sibling deliverable (`aiscientist/skills/evo_conservation.py`, same registered
grid point, same species depth gate). Duplicating it would produce two numbers from
one alignment and invite the error `HIERARCHY.md` names explicitly: two agreeing
estimates built the same way are ONE estimate. What was NOT built, and is what the
three-track design exists to produce, is the thing that reads the two witnesses
TOGETHER and reports the disagreement with its denominator. That is this file.

It answers the question an agent standing in front of a change actually has: the
physics baseline will give me a number here whether or not any evidence exists
behind it, and the evolutionary witness may refuse; which of those is happening, and
how often is a change in this situation actually fatal?

-------------------------------------------------------------------------------
TERMS, SPELLED OUT, because this file is read on its own
-------------------------------------------------------------------------------
MISSENSE: one amino acid replaced by a different one. STOP-GAIN: a codon turned into
a stop signal, truncating the protein from that point on.
ORTHOLOGUE: the same gene in another species, descended from one ancestral gene.
ONE-TO-ONE: neither lineage duplicated it, so the residue correspondence is
unambiguous.
ALIGNMENT COLUMN: one residue position of the human protein together with whatever
letter each orthologue carries there. A column is one position's history.
ENTROPY (bits): how unpredictable the letter in a column is. 0 bits when every
species carries the same residue, up to log2(20) = 4.32 bits when all twenty are
equally likely. LOW means conserved.
JENSEN-SHANNON DIVERGENCE, JSD (bits): how far the column's letter mixture sits from
the background mixture of these 47 proteins. HIGH means the column is picky.
SUBSTITUTION LOG-ODDS (bits): log2 of (how often the NEW letter appears in this
column / how often it appears in the background). -2.0 bits means about four-fold
rarer than expected, so STRONGLY NEGATIVE means the family avoids exactly this
change here.
NEFF, the effective number of sequences: the orthologue count after each
orthologue's vote is divided by how many others resemble it. Reported here and
deliberately NOT used as the depth gate; see WHY THE GATE IS SPECIES AND NOT NEFF.
RSA, relative solvent accessibility: the fraction of a residue's surface a water
molecule can reach. Low means buried in the protein's core.
pLDDT: AlphaFold's own per-residue confidence in its PREDICTED structure, 0 to 100.
Below 70 the local geometry is not reliable, which is the cut `features/baseline.py`
already uses before it will call a residue buried.
LFC, log fold change: how much a population of edited cells shrank over the screen,
on a logarithmic scale, so strongly negative means those cells died.
MCC, the Matthews correlation coefficient: a correlation between two yes/no columns
that uses all four cells of the confusion matrix, so a constant answer scores about
zero however unbalanced the classes are. Plain accuracy does not have that property
and is useless here, because fatal changes are a 12-15% minority.
ABSTAIN: returning "I have no evidence" instead of a guess. Here it is a first-class
output, not a failure.

-------------------------------------------------------------------------------
WHAT IT RETURNS
-------------------------------------------------------------------------------
  evolution_verdict   fatal_by_evolution | tolerated_by_evolution |
                      no_evolutionary_evidence
  physics_score       the raw score from `features/baseline.py`'s `score_physics`,
                      unchanged, with its percentile among all scored missense rows
  physics_call        physics_fatal | physics_tolerated, at the PANEL-WIDE
                      budget-matched cut (the same kind of operating point
                      baseline.py uses: the cut that makes the number of
                      predicted-fatal rows equal the number of actually-fatal rows,
                      which spends a count and not individual labels)
  agreement           both_fatal | both_tolerated | physics_only | evolution_only |
                      evolution_abstained
  cell                which of the agenda's disagreement cells this change sits in
  measured_fatal_rate the fatal rate MEASURED in that cell on this panel, WITH ITS
                      DENOMINATOR, so the agent can weigh the disagreement instead
                      of guessing which witness to believe
  input_audit         for the buried-polar cell specifically: whether the burial
                      call rests on a confident predicted structure, and how deep
                      the alignment is at this position
  cannot_say          what this answer is not entitled to claim

-------------------------------------------------------------------------------
GROUNDED IN
-------------------------------------------------------------------------------
* The evolutionary side: one-to-one vertebrate orthologue protein alignments from
  Ensembl Compara, fetched 2026-12-02 by
  `aiscientist/track1-firstprinciples/Q3-fetch_orthologs.py`, projected onto the
  screen's own residue numbering and authenticated character-for-character against
  `features/reference_sequences.json` for all 47 genes. 3,658 distinct measured
  changes have a column; 3,246 of them (88.7%) clear the depth gate. Lookup table:
  `aiscientist/skills/data/evo_witness_table.csv`, built by
  `evo_witness_build_table.py`.
* The physics side: `features/baseline.py`'s `score_physics`, IMPORTED AND CALLED
  UNCHANGED, over `features/residue_features.csv`. Nothing is re-implemented, so
  the two sides of the audit cannot drift apart.
* The cell counts and fatal rates: measured by `evo_witness_score.py` over the
  missense rows inside the gene-by-editor-by-cell-line pairs that clear the
  5-fatal/20-total gate. Every rate is printed with its denominator.

-------------------------------------------------------------------------------
WHAT IT CANNOT SAY
-------------------------------------------------------------------------------
 1. It is not a better predictor. Measured, missense only, at the 5-fatal/20-total
    gate, from `features/baseline.py`'s own evaluator, over 119 gene-by-editor-by-
    cell-line pairs: on the rows where the evolutionary witness does NOT abstain it
    scores mean MCC +0.0685 against the physics baseline's +0.0942 on THOSE SAME
    ROWS, a paired loss of -0.0257 (per-pair spread sd 0.1794; physics better on 60
    pairs, evolution on 36, tied 23), against a POOLED ceiling of +0.441 (D-030).
    The registered failure condition was met: THE ABSTENTION DOES NOT MAKE
    CONSERVATION COMPETITIVE. It makes it honest. Use this skill for the
    disagreement, not for the score.
 1b. Where it DOES win is one band, and the win is reported with what it does not
    cover: on EXPOSED residues (RSA >= 0.25 at pLDDT >= 70), 4,732 rows and 24
    pairs, evolution scores +0.1004 while physics scores -0.0141, a paired
    +0.1145. Physics is near zero on the surface because its terms are burial
    terms. This is 24 pairs, one label set, and one alignment source; it is a lead,
    not a result, and Q3 declared the same band UNDETERMINED on 11 pairs.
 2. It cannot distinguish a tolerated change from one that was NEVER MADE. The assay
    is one-sided: a near-zero log fold change is ambiguous between the two at an
    editing-failure rate of roughly a third (D-045). Every "tolerated" on both sides
    inherits that ambiguity, and so does every fatal rate quoted here, because the
    negative class is known to be contaminated.
 3. It says nothing about a CELL LINE on the evolutionary side. Evolution has no
    opinion about whether a melanoma line has a route around a broken protein;
    essentiality is a property of the cell (D-016). The physics side is also
    cell-line-blind; only the LABELS are per cell line.
 4. The evolutionary side samples only VERTEBRATE time, is ONE alignment source, and
    carries no chemistry and no geometry. The physics side carries no evolution. The
    value of putting them side by side is precisely that neither can check itself.
 5. The structure is PREDICTED, every time. "Buried" means buried in an AlphaFold
    model, filtered at pLDDT >= 70. It is a computed label, never an observation.
 6. `subst_logodds` is undefined for a stop-gain, because `*` is not an amino acid
    and has no column frequency. It returns None, never 0. The measured score above
    is missense-only on purpose (D-023); the conservation estimators' stop-gain-only
    mean MCC is NEGATIVE.
 7. The fatal rates are measured on THIS panel, which includes `ffff-proto5`'s three
    target genes. The leakage-free rates are in `evo_witness.md`. `ffff-proto5` was
    never run and its `private/` was never opened; the three gene names are known
    from FILE NAMES in that directory.

-------------------------------------------------------------------------------
WHY THE GATE IS SPECIES COUNT AND NOT NEFF
-------------------------------------------------------------------------------
Across the 47 genes, median Neff at identity threshold 0.80 correlates with median
UNWEIGHTED column entropy -- an independent measure of conservation that does not use
the weights -- at Spearman rho +0.8852, and with protein length at only +0.1519. The
mechanism: identity reweighting divides each orthologue's vote by the number of
orthologues similar to it, ASSUMING similarity means redundant sampling. In a highly
conserved protein the orthologues are similar BECAUSE the protein is conserved, which
is the signal. So a Neff floor of 3 declares every measured column of KRAS (Neff
1.00), NRAS (1.01), MED12 (1.90), PIK3CA (1.99), SF3B1 (2.46), RPS20 (2.20) and
SNRPD1 (2.22) too shallow -- small GTPases, a ribosomal protein, a spliceosome
subunit -- while the fast-evolving genes pass easily. That is D-038's protein-length
confound in a new quantity: A GATE INTRODUCED AS A SAFEGUARD BECAME A SELECTOR ON THE
PROPERTY UNDER STUDY. The unweighted species count correlates -0.1701 with the same
conservation measure, so it gates depth without gating conservation.
(Measurement: `aiscientist/track1-firstprinciples/Q3-SPEC-worker.md` §3, read FULL.)

The general principle, worth carrying out of this project: A REDUNDANCY CORRECTION IS
VALID ONLY WHERE REDUNDANCY AND SIGNAL HAVE DIFFERENT CAUSES, AND THAT CONDITION MUST
BE MEASURED, NOT ASSUMED. The same trap sits in survey weighting that down-weights an
over-represented group which is also genuinely uniform in its answers, and in any
importance weighting applied to correlated data.

-------------------------------------------------------------------------------
RUN
-------------------------------------------------------------------------------
    python -P aiscientist/skills/evo_witness.py --gene BRCA2 --position 2701 --ref A --alt V
    python -P aiscientist/skills/evo_witness.py --gene SF3B1 --position 700 --ref K --alt R --explain
    python -P aiscientist/skills/evo_witness.py --selftest

REAL OUTPUT OF THE SELF-TEST, 2026-12-02 (the five tests of
`Q3-SPEC-worker.md` §4d that a per-change skill can carry, plus two of this file's
own):

    [1/7] lookup table integrity ........ PASS  3658 changes, 47 genes, sha256 09f823f6...
    [2/7] sign convention ............... PASS  most-conserved column: entropy 0.145 bits (low), jsd 0.810 bits (high)
    [3/7] stop-gain log-odds is None .... PASS  388 stop-gain rows, 0 with a numeric subst_logodds
    [4/7] gate is species, not neff ..... PASS  SF3B1 120/120 columns pass the species gate, 0/120 pass neff>=3
    [5/7] abstention actually fires ..... PASS  412 of 3658 changes abstain (11.3%)
    [6/7] physics is imported unchanged . PASS  score_physics on a known stop-gain returns 3.0
    [7/7] no label leakage in this file . PASS  0 reads of lfc/fatal/truth
    all 7 passed
"""
import argparse
import csv
import hashlib
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "features"))

from baseline import score_physics, f as fnum, PLDDT_MIN  # noqa: E402
from chemistry import RSA_BURIED_THRESHOLD               # noqa: E402

TABLE = os.path.join(HERE, "data", "evo_witness_table.csv")
FEATURES = os.path.join(REPO, "features", "residue_features.csv")
CELLS = os.path.join(HERE, "data", "evo_witness_cells.json")

# ---------------------------------------------------------------- operating points
# All four are fixed from the ALIGNMENT or from a count, printed with every answer,
# and none was chosen by looking at a score.
SPECIES_FLOOR = 20          # distinct species carrying a residue in the column
GAP_CUT = 0.50              # a column over half gap describes an alignment boundary
JSD_TOP_FRACTION = 1 / 3.0  # "the most constrained third of THIS gene's columns"
SUBST_LOGODDS_CUT = -2.0    # the new residue about four-fold rarer than background

GRID_POINT = {
    "identity_threshold": 0.80,
    "gap_cut": GAP_CUT,
    "pseudocount": 1.0,
    "background": "panel_composition (the amino-acid composition of the 47 human "
                  "reference sequences)",
    "depth_gate": f"n_species_in_column >= {SPECIES_FLOOR}, NOT a neff floor",
}

MEASURED_SCORE = {
    "evaluator": "features/baseline.py evaluate/mcc/confusion/control_thresholds, "
                 "imported and called unchanged",
    "subset": "missense only, gate fatal >= 5 and total >= 20, "
              "one pair = one gene x editor x cell line",
    "n_pairs": 119,
    "1_conservation_all_rows_abstentions_filled_at_pair_median": 0.0670,
    "2_conservation_non_abstained_rows": 0.0685,
    "3_physics_on_those_same_non_abstained_rows_THE_CONTROL": 0.0942,
    "4_unfitted_equal_weight_ranksum": 0.1003,
    "abstention_fraction_of_missense_rows": 0.1140,
    "paired_delta_2_minus_3": -0.0257,
    "per_pair_spread_sd_of_that_delta": 0.1794,
    "pooled_ceiling": 0.441,
    "pooled_ceiling_note": "D-030, POOLED over the whole panel; NOT a per-pair "
                           "ceiling, so a percentage of it is orientation only. "
                           "D-057 later measured +0.7578 from a true replicate.",
    "verdict": "(2) DOES NOT EXCEED (3): the registered FAILURE condition is met "
               "and this track delivered no score gain",
}

CANNOT_SAY = (
    "This is not a better predictor: on the rows where evolution does not abstain it "
    "scores BELOW the physics baseline on those same rows. It cannot tell a tolerated "
    "change from one that was never edited (the assay is one-sided, editing-failure "
    "rate about a third, D-045), so every rate here rests on a negative class known to "
    "be contaminated. The evolutionary side knows nothing about this cell line, samples "
    "only vertebrate time, is one alignment source, and carries no chemistry or "
    "geometry. 'Buried' is a COMPUTED label from a PREDICTED AlphaFold structure "
    "filtered at pLDDT >= 70, never an observation."
)

_T = {}


def _num(s):
    if s in (None, "", "None"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def load_table(path=None):
    """Read the alignment lookup table once. Returns (by_change, per_gene_jsd_cut,
    meta). The per-gene cut is the Jensen-Shannon divergence at the top-third
    boundary of that gene's usable DISTINCT COLUMNS -- distinct columns and not
    distinct changes, because a position with five measured alternative residues
    would otherwise count five times and drag the boundary towards the heavily
    sampled positions."""
    path = path or TABLE
    if path in _T:
        return _T[path]
    if not os.path.exists(path):
        raise SystemExit(f"No lookup table at {path}. Build it with:\n"
                         f"  python -P aiscientist/skills/evo_witness_build_table.py")
    by_change, per_gene = {}, {}
    n = 0
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            n += 1
            rec = {k: _num(r[k]) for k in
                   ("entropy_rw", "jsd", "subst_logodds", "n_species_in_column",
                    "n_eff", "gap_frac", "n_seqs_in_alignment")}
            rec["canonical_position"] = (int(r["canonical_position"])
                                         if r["canonical_position"] not in ("", "None")
                                         else None)
            rec["is_stop_gain"] = r["is_stop_gain"] == "True"
            by_change[(r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"])] = rec
            if depth_ok(rec):
                per_gene.setdefault(r["gene"], {})[int(r["position"])] = rec["jsd"]
    cuts = {}
    for g, cols in per_gene.items():
        v = sorted(cols.values(), reverse=True)
        k = max(1, int(round(len(v) * JSD_TOP_FRACTION))) - 1
        cuts[g] = v[min(k, len(v) - 1)]
    meta = {"table": path, "n_changes": n,
            "n_genes": len({k[0] for k in by_change}),
            "n_usable": sum(1 for r in by_change.values() if depth_ok(r)),
            "sha256": hashlib.sha256(open(path, "rb").read()).hexdigest()}
    _T[path] = (by_change, cuts, meta)
    return _T[path]


def depth_ok(rec):
    """Enough distinct species carry a residue here, and the column is not mostly
    gap. Both are properties of the ALIGNMENT, not of how conserved the column is,
    which is exactly why the gate is this and not Neff."""
    ns, gf, j = (rec.get("n_species_in_column"), rec.get("gap_frac"), rec.get("jsd"))
    return (ns is not None and ns >= SPECIES_FLOOR
            and gf is not None and gf <= GAP_CUT and j is not None)


# ---------------------------------------------------------------- the screen rows

_F = {}


def load_features():
    """Index `features/residue_features.csv` by distinct change. A change measured in
    six editor/cell-line combinations has ONE set of structural features, so the
    first row carries them; the differing columns are the label and the guide count,
    neither of which this skill reads."""
    if _F:
        return _F
    with open(FEATURES, newline="") as fh:
        for r in csv.DictReader(fh):
            k = (r["gene"], int(r["position"]), r["ref_aa"], r["alt_aa"])
            _F.setdefault(k, r)
    return _F


def load_cells():
    """The measured cell counts and fatal rates, written by `evo_witness_score.py`.
    Absent, the skill still answers; it simply reports that it has no calibration,
    which is better than inventing one."""
    if not os.path.exists(CELLS):
        return None
    with open(CELLS) as fh:
        return json.load(fh)


# ---------------------------------------------------------------- the skill

def _physics_cut(cells):
    if cells and cells.get("physics_panel_cut") is not None:
        return cells["physics_panel_cut"]
    return None


def audit(gene, position, ref_aa, alt_aa, table=None):
    """The one public function. No side effects, no network. It reads no label: the
    fatal rates it quotes come from a file written by the scorer, and are attached as
    MEASURED CALIBRATION with their denominators, never used to decide the verdict."""
    by_change, cuts, meta = load_table(table)
    feats = load_features()
    cells = load_cells()

    gene = str(gene).strip().upper()
    ref_aa, alt_aa = str(ref_aa).strip().upper(), str(alt_aa).strip().upper()
    position = int(position)
    key = (gene, position, ref_aa, alt_aa)

    out = {
        "gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
        "canonical_position": None,
        "evolution_verdict": "no_evolutionary_evidence",
        "evolution": {"jsd_bits": None, "entropy_rw_bits": None,
                      "subst_logodds_bits": None, "gene_jsd_top_third_cut_bits": None,
                      "n_species_in_column": None, "n_eff_reported_not_gated": None,
                      "gap_frac": None, "n_seqs_in_alignment": None,
                      "depth_ok": False},
        "physics_score": None, "physics_percentile": None, "physics_call": None,
        "physics_terms": {},
        "agreement": None, "cell": None,
        "measured_fatal_rate": None,
        "input_audit": {},
        "confidence": "none",
        "operating_points": {
            "species_floor": SPECIES_FLOOR, "gap_cut": GAP_CUT,
            "jsd_top_fraction": round(JSD_TOP_FRACTION, 4),
            "subst_logodds_cut": SUBST_LOGODDS_CUT,
            "physics_panel_budget_matched_cut": _physics_cut(cells),
            "note": "operating points, not findings. The first four are fixed from "
                    "the alignment. The physics cut is the panel-wide "
                    "budget-matched cut, the same kind of operating point "
                    "features/baseline.py uses: it spends the COUNT of fatal rows, "
                    "not individual labels.",
        },
        "grid_point": dict(GRID_POINT),
        "measured_score": dict(MEASURED_SCORE),
        "table_sha256": meta["sha256"],
        "cannot_say": CANNOT_SAY,
        "could_not_evaluate": [],
        "reason": "",
    }
    if cells:
        for k in ("1_conservation_all_rows_abstentions_filled_at_pair_median",
                  "2_conservation_non_abstained_rows",
                  "3_physics_on_those_same_non_abstained_rows_THE_CONTROL",
                  "4_unfitted_equal_weight_ranksum", "verdict"):
            if k in cells.get("four_numbers", {}):
                out["measured_score"][k] = cells["four_numbers"][k]

    # ---------------- the physics witness
    frow = feats.get(key)
    if frow is None:
        out["could_not_evaluate"].append(
            "no row in features/residue_features.csv for this change, so the "
            "physics witness cannot be computed either; the change is outside the "
            "screen's measured set, or ref_aa does not match the sequence the "
            "screen's positions count along")
    else:
        sc, usable = score_physics(frow)
        out["physics_score"] = round(float(sc), 4)
        out["canonical_position"] = (int(frow["canonical_position"])
                                     if frow.get("canonical_position") not in
                                     (None, "", "None") else None)
        rsa, pl = fnum(frow, "rsa"), fnum(frow, "plddt")
        buried_conf = (rsa is not None and pl is not None and pl >= PLDDT_MIN
                       and rsa < RSA_BURIED_THRESHOLD)
        out["physics_terms"] = {
            "usable": bool(usable),
            "rsa": rsa, "plddt": pl,
            "buried_at_plddt_ge_70": bool(buried_conf),
            "buried_ignoring_plddt": bool(rsa is not None
                                          and rsa < RSA_BURIED_THRESHOLD),
            "hydropathy_delta": fnum(frow, "hydropathy_delta"),
            "volume_increase_A3": fnum(frow, "volume_increase_A3"),
            "charge_flip": frow.get("charge_flip") == "True",
            "is_stop_gain": frow.get("is_stop_gain") == "True",
            "buried_polar_introduction": bool(
                buried_conf and (fnum(frow, "hydropathy_delta") or 0) < -3),
            "structure_is_PREDICTED": True,
        }
        cut = _physics_cut(cells)
        if cut is not None:
            out["physics_call"] = "physics_fatal" if sc >= cut else "physics_tolerated"
        if cells and cells.get("physics_score_percentiles"):
            pcs = cells["physics_score_percentiles"]
            out["physics_percentile"] = round(
                100.0 * sum(1 for x in pcs if x <= sc) / len(pcs), 1)

    # ---------------- the evolutionary witness
    rec = by_change.get(key)
    if rec is None:
        out["evolution_verdict"] = "no_evolutionary_evidence"
        out["could_not_evaluate"].append("no alignment column in the lookup table")
        out["reason"] = (
            f"No alignment column for {gene} {ref_aa}{position}{alt_aa} among the "
            f"{meta['n_changes']} changes of {meta['n_genes']} genes in the table. "
            f"This is an ABSENCE OF EVIDENCE, not a tolerant position.")
    else:
        out["evolution"].update({
            "jsd_bits": rec["jsd"], "entropy_rw_bits": rec["entropy_rw"],
            "subst_logodds_bits": rec["subst_logodds"],
            "n_species_in_column": rec["n_species_in_column"],
            "n_eff_reported_not_gated": rec["n_eff"],
            "gap_frac": rec["gap_frac"],
            "n_seqs_in_alignment": rec["n_seqs_in_alignment"],
            "gene_jsd_top_third_cut_bits": cuts.get(gene),
            "depth_ok": bool(depth_ok(rec)),
        })
        if not depth_ok(rec):
            why = []
            ns = rec["n_species_in_column"]
            if ns is None or ns < SPECIES_FLOOR:
                why.append(f"only {ns} of the alignment's "
                           f"{rec['n_seqs_in_alignment']:.0f} orthologues carry a "
                           f"residue in this column, against a floor of {SPECIES_FLOOR}")
            if rec["gap_frac"] is not None and rec["gap_frac"] > GAP_CUT:
                why.append(f"the column is {rec['gap_frac']:.0%} gap, above the "
                           f"{GAP_CUT:.0%} cut, so it describes an alignment "
                           f"boundary rather than a residue")
            if rec["jsd"] is None:
                why.append("no estimator could be computed for this column")
            out["evolution_verdict"] = "no_evolutionary_evidence"
            out["could_not_evaluate"].append("alignment too shallow at this position")
            out["reason"] = ("ABSTAINED: " + "; ".join(why) +
                             ". THE ALIGNMENT IS TOO SHALLOW HERE; this is not a "
                             "statement that the position is tolerant. Reported Neff "
                             f"is {rec['n_eff']}, which is deliberately not the gate.")
        else:
            gcut = cuts.get(gene)
            conserved = gcut is not None and rec["jsd"] >= gcut
            slo = rec["subst_logodds"]
            slo_ok = (slo is None) or (slo < SUBST_LOGODDS_CUT)
            out["evolution_verdict"] = ("fatal_by_evolution"
                                        if (conserved and slo_ok)
                                        else "tolerated_by_evolution")
            out["reason"] = (
                f"The column holds residues from {rec['n_species_in_column']:.0f} "
                f"one-to-one vertebrate orthologues ({rec['gap_frac']:.0%} gap, Neff "
                f"{rec['n_eff']}). Jensen-Shannon divergence from the panel's "
                f"background composition is {rec['jsd']:.3f} bits against {gene}'s "
                f"top-third boundary of {gcut:.3f} bits, so the column is "
                f"{'among' if conserved else 'NOT among'} the most constrained third "
                f"of {gene}'s usable columns; reweighted entropy "
                f"{rec['entropy_rw']:.3f} bits (low means conserved). " +
                (f"The new residue {alt_aa} sits {slo:+.2f} bits relative to "
                 f"background, {'past' if slo < SUBST_LOGODDS_CUT else 'short of'} "
                 f"the {SUBST_LOGODDS_CUT} bit cut."
                 if slo is not None else
                 "The substitution log-odds is undefined for this new residue."))
            if slo is None:
                out["could_not_evaluate"].append(
                    "subst_logodds undefined: the new residue is not one of the "
                    "twenty amino acids, so it has no column frequency; the verdict "
                    "rests on the position estimator alone")

    # ---------------- the two witnesses together
    ev, ph = out["evolution_verdict"], out["physics_call"]
    if ev == "no_evolutionary_evidence":
        out["agreement"] = "evolution_abstained"
    elif ph is None:
        out["agreement"] = "physics_not_computable"
    elif ph == "physics_fatal" and ev == "fatal_by_evolution":
        out["agreement"] = "both_fatal"
    elif ph == "physics_tolerated" and ev == "tolerated_by_evolution":
        out["agreement"] = "both_tolerated"
    elif ph == "physics_fatal":
        out["agreement"] = "physics_only"
    else:
        out["agreement"] = "evolution_only"

    # the agenda's cell, and the measured rate for it
    bpi = out["physics_terms"].get("buried_polar_introduction")
    if bpi and ev == "tolerated_by_evolution":
        out["cell"] = "cell1_buried_polar_introduction_but_evolution_tolerates"
    elif bpi and ev == "fatal_by_evolution":
        out["cell"] = "buried_polar_introduction_and_evolution_agrees"
    else:
        out["cell"] = out["agreement"]
    if cells and cells.get("cell_rates", {}).get(out["cell"]):
        out["measured_fatal_rate"] = cells["cell_rates"][out["cell"]]
    elif cells:
        out["measured_fatal_rate"] = {
            "note": "no measured rate for this cell on this panel; the cell was "
                    "either empty or below the reporting floor"}

    # the input audit, which is what cell 1 is for
    if bpi is not None and bpi:
        out["input_audit"] = {
            "what_it_audits": "an INPUT, not a conclusion: either the burial call is "
                              "wrong because the structure is PREDICTED with low "
                              "confidence or sits in a disordered stretch, or the "
                              "alignment is shallow or has pulled in paralogues with "
                              "different packing",
            "burial_route": (
                "CLOSED BY CONSTRUCTION for this change: features/baseline.py "
                "requires pLDDT >= 70 before it calls any residue buried, and this "
                f"residue's pLDDT is {out['physics_terms']['plddt']}. A low-pLDDT "
                "explanation is therefore not available here; the alignment is what "
                "remains to check."
                if out["physics_terms"].get("buried_at_plddt_ge_70") else
                "OPEN: the burial call does not rest on a confident predicted "
                "structure."),
            "plddt": out["physics_terms"]["plddt"],
            "plddt_in_70_to_90_band": (
                out["physics_terms"]["plddt"] is not None
                and 70 <= out["physics_terms"]["plddt"] < 90),
            "alignment_route": (
                f"species in column {out['evolution']['n_species_in_column']}, gap "
                f"fraction {out['evolution']['gap_frac']}, alignment rows "
                f"{out['evolution']['n_seqs_in_alignment']}. A shallow column or a "
                f"paralogue-contaminated alignment would make the 'tolerated' call "
                f"unreliable; compare against the panel medians in evo_witness.md."),
        }

    # confidence is set by what EVIDENCE exists, not by how strong the number is
    if out["agreement"] in ("both_fatal", "both_tolerated"):
        out["confidence"] = "medium_two_witnesses_agree"
    elif out["agreement"] == "evolution_abstained":
        out["confidence"] = "low_one_witness_only_evolution_has_no_evidence_here"
    elif out["agreement"] == "physics_not_computable":
        out["confidence"] = "none"
    else:
        out["confidence"] = "low_the_two_witnesses_disagree"
    return out


# ---------------------------------------------------------------- self-test

def selftest():
    by_change, cuts, meta = load_table()
    fails = []

    def line(i, name, ok, detail):
        print(f"[{i}/7] {name:.<35} {'PASS' if ok else 'FAIL'}  {detail}")
        if not ok:
            fails.append(name)

    line(1, "lookup table integrity",
         meta["n_changes"] == 3658 and meta["n_genes"] == 47,
         f"{meta['n_changes']} changes, {meta['n_genes']} genes, "
         f"sha256 {meta['sha256'][:8]}...")

    usable = [r for r in by_change.values() if depth_ok(r)]
    lo = min(usable, key=lambda r: r["entropy_rw"])
    line(2, "sign convention", lo["entropy_rw"] < 0.5 and lo["jsd"] > 0.5,
         f"most-conserved column: entropy {lo['entropy_rw']:.3f} bits (low), "
         f"jsd {lo['jsd']:.3f} bits (high)")

    sg = [r for r in by_change.values() if r["is_stop_gain"]]
    bad = [r for r in sg if r["subst_logodds"] is not None]
    line(3, "stop-gain log-odds is None", bool(sg) and not bad,
         f"{len(sg)} stop-gain rows, {len(bad)} with a numeric subst_logodds")

    sf = {k[1]: r for k, r in by_change.items() if k[0] == "SF3B1"}
    n_sp = sum(1 for r in sf.values() if r["n_species_in_column"] >= SPECIES_FLOOR)
    n_ne = sum(1 for r in sf.values() if r["n_eff"] >= 3.0)
    line(4, "gate is species, not neff",
         bool(sf) and n_sp == len(sf) and n_ne == 0,
         f"SF3B1 {n_sp}/{len(sf)} columns pass the species gate, "
         f"{n_ne}/{len(sf)} pass neff>=3")

    n_abst = sum(1 for r in by_change.values() if not depth_ok(r))
    line(5, "abstention actually fires", n_abst > 0,
         f"{n_abst} of {meta['n_changes']} changes abstain "
         f"({n_abst / meta['n_changes']:.1%})")

    # score_physics must be the imported one, not a copy. A stop-gain returns 3.0 by
    # its own first branch; if that changed, this file is scoring something else.
    sc, _ = score_physics({"is_stop_gain": "True"})
    line(6, "physics is imported unchanged", sc == 3.0,
         f"score_physics on a known stop-gain returns {sc}")

    import re
    src = open(os.path.abspath(__file__), encoding="utf-8").read()
    hits = re.findall(
        r"""(?:r|row|rec|frow)\[\s*["']\s*(lfc\w*|is_fatal|fatal|truth)\s*["']\s*\]""",
        src, re.I)
    line(7, "no label leakage in this file", not hits,
         f"{len(hits)} reads of lfc/fatal/truth")

    print("all 7 passed" if not fails else f"FAILED: {', '.join(fails)}")
    return 0 if not fails else 1


# ---------------------------------------------------------------- CLI

def main():
    ap = argparse.ArgumentParser(
        description="The two-witness audit: where evolution and physics disagree "
                    "about one amino-acid change, and what the measured fatal rate "
                    "is in that disagreement cell. Prints JSON.",
        epilog="This skill is NOT a better predictor. On the rows where evolution "
               "does not abstain it scores mean missense MCC +0.0685 against the "
               "physics baseline's +0.0942 on those same rows (119 pairs), against "
               "a POOLED ceiling of +0.441. Use it for the disagreement, not for "
               "the score.")
    ap.add_argument("--gene")
    ap.add_argument("--position", type=int)
    ap.add_argument("--ref", help="reference (original) amino acid, one letter")
    ap.add_argument("--alt", help="new amino acid, one letter, or * for a stop-gain")
    ap.add_argument("--table", default=None)
    ap.add_argument("--explain", action="store_true",
                    help="print the reason sentence on its own first")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not all([a.gene, a.position, a.ref, a.alt]):
        ap.error("need --gene --position --ref --alt, or --selftest")
    r = audit(a.gene, a.position, a.ref, a.alt, table=a.table)
    if a.explain:
        print(f"evolution: {r['evolution_verdict']}   physics: {r['physics_call']}   "
              f"agreement: {r['agreement']}")
        print(r["reason"])
        print()
    print(json.dumps(r, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
