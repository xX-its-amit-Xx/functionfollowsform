#!/usr/bin/env python
"""physics_verdict - Track 1's scored tool. One three-valued verdict per amino-acid
change, from chemistry and predicted geometry alone, with the full reason chain and
every input it used.

WHAT IT DOES, in one line
    Given (gene, position, reference amino acid, new amino acid) it answers
    FATAL_BY_PHYSICS / TOLERATED_BY_PHYSICS / UNDETERMINED - or
    UNFALSIFIABLE_REGION when our base editors can never make that change at all -
    and hands back the numbers behind the answer.

WORDS SPELLED OUT, because a file is read alone
    *Missense change*: one amino acid swapped for a different one. *Amino acid*: one
    link of a protein chain; identical backbone (nitrogen - central carbon - carbonyl
    carbon), different side chain. *LFC (log fold change)*: how much a cell population
    carrying one change shrank over the screen; strongly negative means the cells died.
    *MCC (Matthews correlation coefficient)*: a score for a yes/no prediction computed
    from all four cells of the confusion table, so it sits near zero for any constant
    answer - which is why accuracy is never quoted here. *RSA (relative solvent
    accessibility)*: the fraction of a residue's surface still touching water once the
    protein folds; below 0.25 this project calls it buried. *pLDDT (predicted local
    distance difference test)*: AlphaFold's own 0-100 confidence in each residue of a
    PREDICTED structure. *phi / psi*: the two rotations the backbone can make at one
    residue - phi about the nitrogen-to-central-carbon bond, psi about the
    central-carbon-to-carbonyl bond. *Ramachandran plot*: the map of which phi/psi
    pairs real proteins actually occupy. *Beta carbon (C-beta)*: the first side-chain
    carbon, which every amino acid has EXCEPT glycine - the missing atom that makes
    glycine able to sit where nothing else can. *CBE (cytosine base editor)*: a
    DNA-targeting protein fused to an enzyme that strips the amine off carbon 4 of a
    cytosine, turning it into uracil, which replication reads as thymine - so a CBE
    makes C-to-T changes and only those. *Salt bridge*: an attraction between two
    oppositely charged side-chain groups a few angstroms apart.

GROUNDED IN (and in nothing else)
    No perturbation data whatsoever. That is the point: this tool never reads an LFC,
    so its score is an honest out-of-sample number on every box, including the test
    box. Its inputs are
      1. the standard genetic code (which substitutions a CBE can reach at all),
      2. side-chain chemistry - formal charge, van der Waals volume, hydropathy,
      3. AlphaFold PREDICTED structures (labelled predicted every time): RSA, pLDDT,
         phi, psi,
      4. the Richardson laboratory Top8000 Ramachandran densities (Williams et al.
         2018, Protein Science 27:293-315) via Q1,
      5. a Kabsch-Sander backbone hydrogen-bond assignment implemented from the DSSP
         paper over 46 predicted models, via Q2,
      6. UniProt EXPERIMENTAL helix annotations (evidence ECO:0007829, from the
         Protein Data Bank - observed, not predicted), via Q3,
      7. charged-partner geometry measured in the predicted models, via Q4,
      8. MobiDB-lite and curated disorder, plus the numbering witnesses, via Q5.

WHAT IT CANNOT SAY
    - Which cell line. Essentiality is a property of the cell, not the molecule
      (D-016); this tool has no cell-line input and returns the same answer for all
      five lines in the panel.
    - Whether the edit actually happened. The assay is ONE-SIDED (D-045): a near-zero
      LFC is ambiguous between "tolerated" and "never edited", at an editing-failure
      rate of roughly a third. Nothing here speaks to editing.
    - Whether the residue is conserved. That is Track 2.
    - Anything about a pathway, a partner protein bought as an assay, or essentiality.
      That is Track 3.
    - Anything about 354 of the 380 possible substitutions. Our CBEs reach 26; charge
      flips exist solely as E->K; proline is NEVER introduced (0 of 19,578 missense
      rows, because a proline codon is CCN and a C-to-T editor cannot create a
      cytosine) (D-015, D-015 addendum, D-306). Those substitutions are returned as
      UNFALSIFIABLE_REGION and are NOT scored. "Catalytic loss" is likewise untestable
      here: 0 of 3,537 measured positions touch a UniProt active site (D-020).
    - Anything residue-specific among 15 of the 16 installable residues at the
      Ramachandran layer: the reference contours pool all non-Gly/Pro/pre-Pro/Ile/Val
      residues into one density, so the geometry verdict is identical for C, D, E, F,
      H, K, L, M, N, Q, R, S, T, W and Y at a given position. Only isoleucine can
      differ. Every verdict carries `rama_residue_specific: false` to say so (Q1-SPEC
      section 5).

TWO TERMS THIS TOOL REFUSES TO CARRY, each with the number that killed it
    - Proline-loss subdivision (Q2): the five-class split is real as geometry and does
      NOT separate fatal from tolerated. The best-looking class (helix N-terminal cap,
      16.1% fatal) owes all of it to its P->F rows, and P->F is the most fatal
      substitution everywhere (13.9% against 4.0% for P->S). Weight 0.0, carried as a
      reason string only.
    - Beta-branch introduction in a helix interior (Q3): increment +0.0024 MCC in
      gene-split 5-fold cross-validation (baseline 0.0336 -> 0.0360), and the apparent
      enrichment rests on two protein changes (TFRC M436I, BAX M20I). Only 468 of
      19,578 rows genuinely introduce a beta branch, not 3,659. Weight 0.0.
    Keeping a term that measurement refused would be the project's own named failure
    mode, so both are declared here rather than quietly dropped.

CROSS-CHECKED AGAINST S1
    `backbone_geometry.py` (S1) landed from a sibling worker during this unit. It reads
    the six Richardson contour tables itself where this file reads Q1's joined row
    table, so the two are independent implementations of the same lookup:
    `--cross-check-s1 400` gives 400 of 400 agreement on the Ramachandran layer. Both
    read the same predicted phi/psi, so the check covers the lookup and the thresholds,
    not the angles (D-034). Its 44% agreement on ABSTAINING is a coverage difference,
    not a contradiction: S1 abstains only where it has no geometry, this file also
    abstains on disorder, pLDDT and the numbering witnesses.

HOW TO CALL IT
    As a library:
        from physics_verdict import verdicts
        verdicts([{"gene": "EEF2", "position": 581, "ref_aa": "G", "alt_aa": "S"}])
    As a command line:
        python -P aiscientist/skills/physics_verdict.py --self-test
        python -P aiscientist/skills/physics_verdict.py --change EEF2:581:G:S
        echo '[{"gene":"EEF2","position":581,"alt_aa":"S"}]' | \
            python -P aiscientist/skills/physics_verdict.py --stdin
    As a harness tool: aiscientist/skills/physics_verdict_adapter.py
    Scored by:          aiscientist/skills/physics_verdict_score.py

TEST ACTUALLY RUN (command and real output are in physics_verdict.md section "The
test I ran"; --self-test exercises 12 fixture cases including one from each of the
four non-canonical genes and asserts the D-300 accession guard fires).

NOTHING IN THIS FILE WAS TUNED AGAINST ffff-proto5 AND ITS private/ WAS NOT OPENED.
The two choices that were made by looking at a score (the abstention reason set and
the fatal-score cut) were made on the 44 panel genes that are NOT proto5 targets, and
both are swept in physics_verdict_score.py so the reader sees the whole curve rather
than the chosen point.
"""
import argparse
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FEAT = os.path.join(ROOT, "features")
T1 = os.path.join(ROOT, "aiscientist", "track1-firstprinciples")

# --------------------------------------------------------------------------- constants
RSA_BURIED = 0.25            # features/chemistry.py, the project's own threshold
PLDDT_FLOOR = 70.0           # D-020; independently confirmed by Q1's outlier rate
                             # (0 of 6,435 rows outlier above pLDDT 90, 27.5% below 50)
FATAL_SCORE_CUT = 1.30       # swept in physics_verdict_score.py, see --sweep
PROTO5_TARGETS = {"BRCA1", "HNRNPU", "MED12"}   # the test box: never tuned on

# D-300. These four genes are NOT UniProt canonical. A structure or annotation fetched
# under the bare accession shifts every residue number by the length of an internal
# indel, and the answer comes back CONFIDENTLY WRONG rather than missing. Q5 measured
# the damage: of 2,634 rows in these genes, 384 disorder calls change under the shifted
# lookup. So the guard is mechanical and fails loudly.
REQUIRED_SEQUENCE_ID = {
    "BRCA1": "P38398-7",
    "HNRNPU": "Q00839-2",
    "NF1": "P21359-2",
    "PELP1": "ENSP00000301396",
}

# The weights. Written down by hand from the mechanism, never fitted to an LFC, and
# every one of them swept in physics_verdict_score.py. The chemistry block reproduces
# features/baseline.py score_physics (missense branch) exactly, so that "did the
# geometry add anything" is answerable by subtraction rather than by argument.
W = {
    "rama_outlier": 1.00,        # the replacement cannot occupy this backbone shape
    "rama_downgrade": 0.30,      # favoured -> merely allowed
    "salt_reversal": 1.00,       # attraction turned into repulsion against a named partner
    "helix_interior": 0.60,      # inside an EXPERIMENTAL helix, >=2 residues from either end
    "proline_class": 0.00,       # refused, see the docstring
    "beta_branch": 0.00,         # refused, see the docstring
}

HARD_ABSTAIN = {
    "ref_aa_mismatch_vs_screen_sequence",
    "no_canonical_position",
    "no_structure_model",
    "structure_residue_identity_mismatch",
    "annotation_not_usable",
    "no_structural_measure",
}
# Disorder abstention is ON (Q5 variant `plddt_plus_disorder`, mean missense MCC
# +0.1119 at the 5-fatal/20-total gate against the baseline's +0.0879 on the same 105
# groups). The rule-class abstention is OFF: adding it cost score (+0.1029) while
# dropping coverage from 50.1% to 35.8%. Both are swept.
SOFT_ABSTAIN_DISORDER = {"mobidb_lite_disordered", "curated_disorder_experimental"}
SOFT_ABSTAIN_RULECLASS = {"no_track1_rule_class"}

WHAT_IT_CANNOT_SAY = (
    "No cell line (essentiality is a property of the cell, not the molecule, D-016). "
    "Not whether the edit occurred (the assay is one-sided, D-045: a near-zero log fold "
    "change is ambiguous between tolerated and never-edited, at an editing-failure rate "
    "of roughly a third). Not whether the residue is conserved (Track 2). Nothing about "
    "pathway or partner essentiality (Track 3). Nothing about 354 of 380 substitutions, "
    "which our cytosine base editors can never make (D-015 addendum) - those are "
    "returned as UNFALSIFIABLE_REGION, not scored. The Ramachandran verdict is NOT "
    "residue-specific for 15 of the 16 installable residues: the reference contours pool "
    "all non-Gly/Pro/pre-Pro/Ile/Val residues into one density. Every structure used is "
    "PREDICTED, never experimental, and pLDDT is a BACKBONE confidence, so it overstates "
    "how much is known about side-chain positions - the salt-bridge term is the one most "
    "exposed to that."
)


class AuthenticationError(RuntimeError):
    pass


# --------------------------------------------------------------------------- helpers
def fnum(v):
    if v in (None, "", "None", "nan"):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def inum(v):
    f = fnum(v)
    return None if f is None else int(f)


def tf(v):
    return v in ("True", "true", True, "TRUE")


def _dictread(path):
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            yield r


# --------------------------------------------------------------------------- the store
class Store(object):
    """Every curated table this skill needs, loaded once. No network at call time."""

    def __init__(self):
        self.refseq = json.load(open(os.path.join(FEAT, "reference_sequences.json"),
                                     encoding="utf-8"))
        self.accessions_checked = self._assert_accessions()
        self.feat = {}        # (gene, pos, alt) -> one feature row (chemistry is
                              # constant across editor and cell line)
        self.feat_rows = []   # every missense row, for the scorer
        for r in _dictread(os.path.join(FEAT, "residue_features.csv")):
            if tf(r.get("is_stop_gain")) or r.get("alt_aa") in ("*", "Ter", ""):
                continue
            self.feat_rows.append(r)
            self.feat.setdefault((r["gene"], inum(r["position"]), r["alt_aa"]), r)
        self.annot = {}
        for r in _dictread(os.path.join(FEAT, "residue_annotation.csv")):
            self.annot.setdefault((r["gene"], inum(r["position"])), r)
        self.rama = {}
        for r in _dictread(os.path.join(T1, "Q1-rama_rows.csv")):
            self.rama.setdefault((r["gene"], inum(r["position"]), r["alt_aa"]), r)
        self.pro = {}
        for r in _dictread(os.path.join(T1, "Q2-proline_classes.csv")):
            self.pro.setdefault((r["gene"], inum(r["position"]), r["alt_aa"]), r)
        self.branch = {}
        for r in _dictread(os.path.join(T1, "Q3-branch_rows.csv")):
            self.branch.setdefault((r["gene"], inum(r["position"]), r["alt_aa"]), r)
        self.charge = {}
        for r in _dictread(os.path.join(T1, "Q4-partner_table.csv")):
            self.charge.setdefault((r["gene"], inum(r["position"]), r["alt_aa"]), r)
        self.abst = {}
        for r in _dictread(os.path.join(T1, "Q5-abstain.csv")):
            self.abst.setdefault((r["gene"], inum(r["position"]), r["alt_aa"]), r)
        self.reach = {}
        for r in _dictread(os.path.join(T1, "Q5-reachability_380.csv")):
            self.reach[(r["ref_aa"], r["alt_aa"])] = r

    def _assert_accessions(self):
        """Fail loudly if a non-canonical gene is not on the isoform the screen counts
        along. A shifted residue number returns a confident wrong answer, which is
        worse than no answer."""
        problems = []
        for gene, want in REQUIRED_SEQUENCE_ID.items():
            g = self.refseq["genes"].get(gene, {})
            if g.get("sequence_id") != want:
                problems.append("%s: expected sequence_id %s, got %r"
                                % (gene, want, g.get("sequence_id")))
            if g.get("is_canonical") is not False:
                problems.append("%s: is_canonical should be False, is %r"
                                % (gene, g.get("is_canonical")))
        for gene, g in self.refseq["genes"].items():
            if gene in REQUIRED_SEQUENCE_ID:
                continue
            if g.get("is_canonical") is not True:
                problems.append("%s: not in the non-canonical list but is_canonical is %r"
                                % (gene, g.get("is_canonical")))
        if problems:
            raise AuthenticationError(
                "NON-CANONICAL ACCESSION CHECK FAILED (D-300). Refusing to run.\n  "
                + "\n  ".join(problems))
        return sorted(REQUIRED_SEQUENCE_ID)

    def sequence_ref_aa(self, gene, pos):
        """The second, independent numbering witness: the screen's own sequence."""
        g = self.refseq["genes"].get(gene)
        if not g:
            return None
        s = g.get("sequence") or ""
        if pos is None or pos < 1 or pos > len(s):
            return None
        return s[pos - 1]


_STORE = None


def store():
    global _STORE
    if _STORE is None:
        _STORE = Store()
    return _STORE


# --------------------------------------------------------------------------- chemistry
def chemistry_score(r):
    """features/baseline.py score_physics, missense branch, reproduced exactly.

    This is the +0.091 baseline being carried, not re-derived: the question Track 1
    has to answer is what GEOMETRY adds on top of it, and that is answerable by
    subtraction only if the chemistry block is identical. Mechanism of each line:
    bulk shoved into a packed core has nowhere to go, so the backbone must move; a
    charge reversal turns an attraction into a repulsion; a greasy group on a wet
    surface is a sticky patch that binds the wrong thing; a polar group forced into
    the oily core pays a desolvation penalty.
    """
    s, terms = 0.0, []
    rsa, pl = fnum(r.get("rsa")), fnum(r.get("plddt"))
    buried = rsa is not None and pl is not None and pl >= PLDDT_FLOOR and rsa < RSA_BURIED
    exposed = rsa is not None and pl is not None and pl >= PLDDT_FLOOR and rsa >= RSA_BURIED
    dv, dh = fnum(r.get("volume_increase_A3")), fnum(r.get("hydropathy_delta"))
    if dv is None:
        return 0.0, terms
    if buried:
        if dv:
            s += dv / 60.0
            terms.append(("chem_buried_bulk", round(dv / 60.0, 3),
                          "adds %.0f cubic angstroms of side chain in a packed core "
                          "(predicted RSA %.2f)" % (dv, rsa)))
        vd = fnum(r.get("volume_delta_A3"))
        if vd is not None and vd < -40:
            s += 0.5
            terms.append(("chem_cavity", 0.5,
                          "removes %.0f cubic angstroms from a packed core, leaving a void" % -vd))
    if tf(r.get("charge_flip")):
        w = 1.5 if buried else 1.0
        s += w
        terms.append(("chem_charge_flip", w,
                      "formal charge reverses sign%s" % (" while buried" if buried else "")))
    elif tf(r.get("charge_lost")):
        w = 0.8 if buried else 0.3
        s += w
        terms.append(("chem_charge_lost", w, "a formal charge is removed"))
    elif tf(r.get("charge_gained")):
        w = 1.0 if buried else 0.2
        s += w
        terms.append(("chem_charge_gained", w,
                      "a formal charge is introduced%s" % (" into the core" if buried else "")))
    if exposed and tf(r.get("to_hydrophobic_from_polar_or_charged")):
        s += 0.6
        terms.append(("chem_greasy_surface_patch", 0.6,
                      "a hydrophobic side chain on a solvent-exposed surface"))
    if buried and dh is not None and dh < -3:
        s += 0.4
        terms.append(("chem_polar_into_core", 0.4,
                      "hydropathy falls by %.1f with the residue buried" % -dh))
    if tf(r.get("proline_introduced")):
        # unreachable in this panel (0 of 19,578 rows); kept so the function stays
        # identical to the baseline it is being compared against
        ss = r.get("approx_secondary_structure") or ""
        w = 1.2 if ss in ("approx_helix", "approx_strand") else 0.5
        s += w
        terms.append(("chem_proline_introduced", w, "proline introduced"))
    if tf(r.get("glycine_lost")) and buried:
        s += 0.4
        terms.append(("chem_glycine_lost_buried", 0.4,
                      "glycine replaced at a buried position"))
    return s, terms


# --------------------------------------------------------------------------- geometry
def geometry_terms(key, weights=None):
    """S1 (Ramachandran + proline) and S2 (helix interior + salt bridge) merged.

    HOW THE MERGE IS ACTUALLY DONE, because the honest answer is not the obvious one.
    This file applies the queens' rules directly from their row-level deliverables
    (Q1-rama_rows.csv, Q2-proline_classes.csv, Q3-branch_rows.csv,
    Q4-partner_table.csv). It does NOT import `backbone_geometry.py` (S1) or
    `sidechain_environment.py` (S2): both landed from sibling workers while this file
    was being written and scored, and S2 needs the 47 predicted structure files on
    disk, which a scoring pass over 19,578 rows cannot depend on. The gain is that S1
    and this file are two INDEPENDENT implementations of the contour lookup, and
    `--cross-check-s1` measures their agreement: 400 of 400 sampled changes, with the
    caveat that both read the same predicted phi/psi, so the check covers the lookup
    and the thresholds, not the angles (D-034). Said plainly so no reader believes two
    modules were imported that were not."""
    w = dict(W, **(weights or {}))
    st = store()
    s, terms, used = 0.0, [], {}

    ram = st.rama.get(key)
    if ram:
        pl = fnum(ram.get("plddt"))
        used.update({"phi_deg": fnum(ram.get("phi")), "psi_deg": fnum(ram.get("psi")),
                     "plddt": pl, "rama_ref_plot": ram.get("ref_cat") or None,
                     "rama_alt_plot": ram.get("alt_cat") or None,
                     "rama_ref_call": ram.get("ref_call") or None,
                     "rama_alt_call": ram.get("alt_call") or None,
                     "rama_ref_density": fnum(ram.get("ref_density")),
                     "rama_alt_density": fnum(ram.get("alt_density")),
                     "next_residue_is_proline": tf(ram.get("next_is_pro"))})
        confident = pl is not None and pl >= PLDDT_FLOOR
        rc, ac = ram.get("ref_call"), ram.get("alt_call")
        if confident and rc in ("F", "A") and ac == "O":
            s += w["rama_outlier"]
            terms.append(("geom_rama_outlier", w["rama_outlier"],
                          "the predicted backbone here (phi %+.0f, psi %+.0f, pLDDT %.0f) "
                          "is a Ramachandran OUTLIER for %s (density %.2g) while it is "
                          "%s for %s - the replacement's beta carbon would have to occupy "
                          "space the backbone already fills"
                          % (fnum(ram.get("phi")) or 0.0, fnum(ram.get("psi")) or 0.0,
                             pl, ram.get("alt_aa"), fnum(ram.get("alt_density")) or 0.0,
                             "favoured" if rc == "F" else "allowed", ram.get("ref_aa"))))
        elif confident and rc == "F" and ac == "A":
            s += w["rama_downgrade"]
            terms.append(("geom_rama_downgrade", w["rama_downgrade"],
                          "this backbone shape is favoured for %s but only ALLOWED for %s "
                          "(density %.2g), so the chain is strained rather than forbidden"
                          % (ram.get("ref_aa"), ram.get("alt_aa"),
                             fnum(ram.get("alt_density")) or 0.0)))
        elif rc == "O":
            terms.append(("geom_rama_ref_is_outlier", 0.0,
                          "the predicted backbone is itself a Ramachandran outlier here, "
                          "so the comparison is unreliable even above the pLDDT floor"))

    pr = st.pro.get(key)
    if pr:
        used.update({"proline_class": pr.get("proline_class") or None,
                     "proline_hbond_axis": pr.get("hbond_axis") or None,
                     "proline_hinge_axis": pr.get("hinge_axis") or None})
        terms.append(("geom_proline_class_REFUSED", w["proline_class"],
                      "proline loss, class %s (%s; %s). Weight 0.0 ON PURPOSE: Q2 "
                      "measured that this five-class split does not separate fatal from "
                      "tolerated - its best class owes all of its 16.1%% fatal rate to "
                      "P->F rows, and P->F is the most fatal substitution everywhere "
                      "(13.9%% against 4.0%% for P->S)"
                      % (pr.get("proline_class"), pr.get("hbond_axis"),
                         pr.get("hinge_axis"))))

    br = st.branch.get(key)
    if br:
        in_helix = tf(br.get("exp_helix_element"))
        d_end = fnum(br.get("exp_helix_min_end_distance"))
        h_len = fnum(br.get("exp_helix_length"))
        used.update({"experimental_helix": in_helix,
                     "helix_min_end_distance": d_end, "helix_length": h_len,
                     "helix_evidence": br.get("exp_helix_evidence") or None,
                     "beta_branch_introduced": tf(br.get("beta_branch_introduced"))})
        if in_helix and d_end is not None and d_end >= 2 and (h_len or 0) >= 6:
            s += w["helix_interior"]
            terms.append(("geom_experimental_helix_interior", w["helix_interior"],
                          "the position sits %0.0f residues from either end of an "
                          "EXPERIMENTALLY OBSERVED helix of %0.0f residues (UniProt "
                          "evidence %s, from the Protein Data Bank - observed, not "
                          "predicted); a helix interior has no slack to absorb a change"
                          % (d_end, h_len or 0, br.get("exp_helix_evidence") or "?")))
        if tf(br.get("beta_branch_introduced")):
            terms.append(("geom_beta_branch_REFUSED", w["beta_branch"],
                          "a beta branch is introduced. Weight 0.0 ON PURPOSE: Q3 "
                          "measured the increment at +0.0024 MCC in gene-split 5-fold "
                          "cross-validation and found the apparent enrichment rests on "
                          "two protein changes (TFRC M436I, BAX M20I)"))

    ch = st.charge.get(key)
    if ch:
        call, tier = ch.get("call"), ch.get("pair_confidence_tier")
        used.update({"charge_partner_call": call or None,
                     "charge_pair_confidence_tier": tier or None,
                     "charge_partners_4A": ch.get("partners_4A_atom") or None,
                     "charge_anchor_atom": ch.get("anchor_atom") or None})
        if call == "charge_pair_reversed_into_repulsion" and tier in ("A", "B"):
            s += w["salt_reversal"]
            terms.append(("geom_salt_bridge_reversed", w["salt_reversal"],
                          "a buried salt bridge is reversed into a repulsion: the "
                          "reference side chain's charged group sits within 4 angstroms "
                          "of %s, and the replacement carries the SAME sign, so an "
                          "attraction becomes a repulsion in a pocket with no water to "
                          "screen it (pair confidence tier %s, from predicted aligned "
                          "error)" % (ch.get("partner_same_sign_as_alt_4A")
                                      or ch.get("partners_4A_atom") or "a charged partner",
                                      tier)))
        elif call == "not_measurable_no_side_chain":
            terms.append(("geom_salt_bridge_unmeasurable", 0.0,
                          "the reference residue is a glycine, whose side chain is a "
                          "single hydrogen atom, so the predicted model contains no "
                          "group to measure a salt bridge from - 378 of the 786 "
                          "buried-charge rows are in this position"))
    return s, terms, used


# --------------------------------------------------------------------------- abstention
def abstention(key, plddt_floor=PLDDT_FLOOR, use_disorder=True, use_rule_class=False):
    """Q5's channel. Returns (abstain, reasons). Every row stays in the denominator;
    abstaining moves the budget of fatal calls off rows physics cannot speak about."""
    st = store()
    a = st.abst.get(key)
    reasons = []
    if a is None:
        return True, ["not_in_curated_panel"]
    rs = [x for x in (a.get("abstain_reasons") or "").split(";") if x]
    hard = [x for x in rs if x in HARD_ABSTAIN]
    reasons.extend(hard)
    if use_disorder:
        reasons.extend([x for x in rs if x in SOFT_ABSTAIN_DISORDER])
    if use_rule_class:
        reasons.extend([x for x in rs if x in SOFT_ABSTAIN_RULECLASS])
    pl = fnum(a.get("plddt"))
    if pl is None or pl < plddt_floor:
        reasons.append("plddt_below_%g" % plddt_floor)
    return bool(reasons), reasons


# --------------------------------------------------------------------------- the verdict
def verdict(gene, position, alt_aa, ref_aa=None, fatal_cut=FATAL_SCORE_CUT,
            plddt_floor=PLDDT_FLOOR, use_disorder=True, use_rule_class=False,
            weights=None):
    """One three-valued verdict, with its reason chain and every input used."""
    st = store()
    position = inum(position)
    key = (gene, position, alt_aa)
    out = {
        "gene": gene, "position": position, "alt_aa": alt_aa, "ref_aa": ref_aa,
        "verdict": None, "score": None, "fatal_score_cut": fatal_cut,
        "confidence": None, "reasons": [], "inputs_used": {},
        "could_not_evaluate": [],
        "rama_residue_specific": False,
        "structures_are": "PREDICTED (AlphaFold), never experimental; pLDDT is a "
                          "BACKBONE confidence and says least about side-chain positions",
        "grounded_in": "no perturbation data of any kind",
        "what_it_cannot_say": WHAT_IT_CANNOT_SAY,
    }

    row = st.feat.get(key)
    seq_aa = st.sequence_ref_aa(gene, position)
    annot = st.annot.get((gene, position), {})
    witness_ref = row.get("ref_aa") if row else (annot.get("ref_aa") or seq_aa)
    out["ref_aa"] = ref_aa or witness_ref

    # numbering witnesses, checked not assumed (D-300)
    if ref_aa and witness_ref and ref_aa != witness_ref:
        out["verdict"] = "UNDETERMINED"
        out["reasons"] = [{"term": "numbering_disagreement", "weight": 0.0, "why":
                           "caller says the reference residue at %s %d is %s; our screen "
                           "sequence and annotation say %s. Refusing to answer: a shifted "
                           "residue number returns a confident wrong answer (D-300)."
                           % (gene, position, ref_aa, witness_ref)}]
        out["could_not_evaluate"] = ["everything: the position could not be authenticated"]
        out["confidence"] = "none"
        return out
    if seq_aa and witness_ref and seq_aa != witness_ref:
        out["could_not_evaluate"].append(
            "the two numbering witnesses disagree (screen sequence %s, feature table %s)"
            % (seq_aa, witness_ref))

    # the unfalsifiable region (D-015 addendum)
    rr = st.reach.get((out["ref_aa"], alt_aa)) if out["ref_aa"] else None
    if rr is not None and not tf(rr.get("reachable_cbe")) and inum(rr.get("panel_rows_observed")) == 0:
        out["verdict"] = "UNFALSIFIABLE_REGION"
        out["score"] = None
        out["confidence"] = "not_applicable"
        out["reasons"] = [{"term": "unfalsifiable_region", "weight": 0.0, "why":
                           "%s->%s needs %s nucleotide change(s) and is NOT reachable by a "
                           "cytosine base editor, and it appears 0 times in our 19,578 "
                           "curated missense rows. Our editors reach 26 of 380 "
                           "substitutions; 354 are outside anything this assay can test, so "
                           "this tool declares the region rather than guessing in it "
                           "(D-015 addendum)." % (out["ref_aa"], alt_aa,
                                                  rr.get("min_nt_changes"))}]
        out["could_not_evaluate"] = ["this substitution is not measurable in this assay at all"]
        out["inputs_used"] = {"reachable_by_cytosine_base_editor": False,
                              "panel_rows_observed": 0,
                              "min_nucleotide_changes": inum(rr.get("min_nt_changes"))}
        return out

    chem_s, chem_terms = chemistry_score(row) if row else (0.0, [])
    geom_s, geom_terms, used = geometry_terms(key, weights)
    score = chem_s + geom_s
    out["score"] = round(score, 4)
    out["reasons"] = [{"term": t, "weight": round(wt, 3), "why": why}
                      for t, wt, why in (chem_terms + geom_terms)]

    if row:
        used.update({"rsa_predicted": fnum(row.get("rsa")),
                     "plddt": fnum(row.get("plddt")),
                     "charge_delta": fnum(row.get("charge_delta")),
                     "volume_delta_A3": fnum(row.get("volume_delta_A3")),
                     "hydropathy_delta": fnum(row.get("hydropathy_delta")),
                     "protein_length": inum(row.get("protein_length")),
                     "uniprot_accession": row.get("uniprot_accession"),
                     "screen_sequence_id": row.get("screen_sequence_id"),
                     "alphafold_entry": row.get("alphafold_entry") or None})
    out["inputs_used"] = {k: v for k, v in used.items() if v is not None}

    ab, ab_reasons = abstention(key, plddt_floor, use_disorder, use_rule_class)
    if ab:
        out["verdict"] = "UNDETERMINED"
        out["confidence"] = "none"
        out["reasons"].append({"term": "abstained", "weight": 0.0, "why":
                               "physics has nothing trustworthy to say here: %s. The score "
                               "%.2f is reported but NOT used as a call; abstained rows are "
                               "predicted negative so they cannot consume the agent's budget "
                               "of fatal calls." % (", ".join(ab_reasons), score)})
        out["could_not_evaluate"] = ab_reasons
        return out

    out["verdict"] = "FATAL_BY_PHYSICS" if score >= fatal_cut else "TOLERATED_BY_PHYSICS"
    pl = used.get("plddt")
    n_geom = sum(1 for t, wt, _ in geom_terms if wt)
    if pl is not None and pl >= 90 and n_geom:
        out["confidence"] = "high"
    elif pl is not None and pl >= PLDDT_FLOOR and (n_geom or chem_s >= 1.0):
        out["confidence"] = "medium"
    else:
        out["confidence"] = "low"
    out["could_not_evaluate"] = [
        "whether the cytosine was actually edited (the assay is one-sided, D-045)",
        "the cell line (no cell-line input exists in this tool)",
        "conservation across species (Track 2)",
        "pathway position and partner essentiality (Track 3)",
    ]
    if not st.rama.get(key):
        out["could_not_evaluate"].append("backbone geometry: no predicted phi/psi for this position")
    return out


def verdicts(changes, **kw):
    return [verdict(c.get("gene"), c.get("position"), c.get("alt_aa"),
                    c.get("ref_aa"), **kw) for c in changes]


# --------------------------------------------------------- cross-check against S1
def cross_check_s1(n_sample=400, seed=0):
    """Two implementations, one answer - or the disagreement, named.

    `backbone_geometry.py` (S1) landed from a sibling worker while this file was being
    written. It reads the six Richardson contour tables itself; this file reads Q1's
    already-joined row table. So they are two independent paths to the same claim, and
    D-034 says agreement counts as corroboration only when the inputs are NOT shared.
    They DO share one input - Q1's phi and psi, which both take from the pipeline - so
    this check tests the CONTOUR LOOKUP and the thresholds, not the angles. Said
    explicitly because that is exactly the distinction D-034 exists to enforce.

    Returns counts; it never touches a score and is never on the scoring path."""
    import random
    if HERE not in sys.path:        # `python -P` keeps the script's own directory off
        sys.path.insert(0, HERE)    # sys.path, which is the point of -P
    try:
        import backbone_geometry as S1          # noqa: N814
    except Exception as e:
        return {"ok": False, "why": "S1 not importable: %s: %s" % (type(e).__name__, e)}
    st = store()
    keys = sorted(st.rama)
    random.Random(seed).shuffle(keys)
    out = {"ok": True, "n": 0, "geometry_agree": 0, "geometry_disagree": 0,
           "abstain_agree": 0, "abstain_disagree": 0, "s1_errors": 0,
           "disagreements": [],
           "shared_input_warning": "both sides read the same predicted phi/psi, so this "
                                   "checks the contour lookup and thresholds only, not "
                                   "the angles (D-034)",
           "abstain_comparison_is_NOT_a_contradiction":
               "the two abstain on DIFFERENT questions. S1 abstains when it has no "
               "backbone geometry to judge; this file also abstains on disorder, on a "
               "pLDDT below 70 and on the numbering witnesses (Q5's channel). So the "
               "abstain number below is a coverage difference, not a disagreement, and "
               "it must not be read as one."}
    for gene, pos, alt in keys[:n_sample]:
        row = st.rama.get((gene, pos, alt)) or {}
        ref = row.get("ref_aa")
        if not ref:
            continue
        try:
            s1 = S1.call_change(gene, pos, ref, alt)
        except Exception:
            out["s1_errors"] += 1
            continue
        mine = verdict(gene, pos, alt, ref)
        my_geom_fatal = any(r["term"] == "geom_rama_outlier" for r in mine["reasons"])
        s1_fatal = (s1.get("call") == "fatal_by_physics" and s1.get("layer") == "contour")
        my_abstain = mine["verdict"] == "UNDETERMINED"
        s1_abstain = s1.get("call") in ("abstain", "undetermined", "ABSTAIN")
        out["n"] += 1
        if my_geom_fatal == s1_fatal:
            out["geometry_agree"] += 1
        else:
            out["geometry_disagree"] += 1
            if len(out["disagreements"]) < 12:
                out["disagreements"].append(
                    {"change": "%s %s%d%s" % (gene, ref, pos, alt),
                     "mine_rama_outlier_fired": my_geom_fatal,
                     "s1_call": s1.get("call"), "s1_layer": s1.get("layer"),
                     "s1_reason": (s1.get("reason") or "")[:140]})
        if my_abstain == s1_abstain:
            out["abstain_agree"] += 1
        else:
            out["abstain_disagree"] += 1
    for k in ("geometry", "abstain"):
        a, d = out["%s_agree" % k], out["%s_disagree" % k]
        out["%s_agreement" % k] = round(a / (a + d), 4) if a + d else None
    return out


# --------------------------------------------------------------------------- self-test
FIXTURES = os.path.join(HERE, "physics_verdict_cases.json")


def self_test():
    st = store()
    print("accession check PASSED for", ", ".join(st.accessions_checked),
          "- it does NOT check the other 43 genes' isoform choice beyond is_canonical")
    cases = json.load(open(FIXTURES, encoding="utf-8"))
    bad = 0
    for c in cases:
        got = verdict(c["gene"], c["position"], c["alt_aa"], c.get("ref_aa"))
        ok = got["verdict"] == c["expect_verdict"]
        bad += 0 if ok else 1
        print("%-5s %-8s %5d %s->%-2s  %-22s score %-7s %s"
              % ("ok" if ok else "FAIL", c["gene"], c["position"],
                 got["ref_aa"], c["alt_aa"], got["verdict"],
                 "None" if got["score"] is None else "%.3f" % got["score"], c["note"]))
    # the guard must fire, not be trusted
    saved = dict(REQUIRED_SEQUENCE_ID)
    try:
        REQUIRED_SEQUENCE_ID["BRCA1"] = "P38398"      # the canonical accession: wrong here
        global _STORE
        _STORE = None
        try:
            store()
            print("FAIL  the D-300 accession guard did NOT fire on a wrong isoform")
            bad += 1
        except AuthenticationError:
            print("ok    the D-300 accession guard fires on the canonical BRCA1 accession")
    finally:
        REQUIRED_SEQUENCE_ID.clear()
        REQUIRED_SEQUENCE_ID.update(saved)
        _STORE = None
    print("\n%d case(s) failed of %d" % (bad, len(cases) + 1))
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--change", action="append", default=[],
                    help="GENE:POSITION:REF_AA:ALT_AA (REF_AA may be '?')")
    ap.add_argument("--stdin", action="store_true",
                    help="read a JSON list of {gene,position,ref_aa,alt_aa} on stdin")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--cross-check-s1", type=int, nargs="?", const=400, default=None,
                    metavar="N", help="compare the Ramachandran layer against "
                                      "backbone_geometry.py (S1) on N sampled changes")
    ap.add_argument("--fatal-cut", type=float, default=FATAL_SCORE_CUT)
    ap.add_argument("--plddt-floor", type=float, default=PLDDT_FLOOR)
    ap.add_argument("--no-disorder-abstain", action="store_true")
    ap.add_argument("--rule-class-abstain", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if a.cross_check_s1 is not None:
        print(json.dumps(cross_check_s1(a.cross_check_s1), indent=1))
        return 0
    changes = []
    for c in a.change:
        p = c.split(":")
        if len(p) != 4:
            print("--change wants GENE:POSITION:REF_AA:ALT_AA", file=sys.stderr)
            return 2
        changes.append({"gene": p[0], "position": int(p[1]),
                        "ref_aa": None if p[2] in ("?", "") else p[2], "alt_aa": p[3]})
    if a.stdin:
        changes.extend(json.load(sys.stdin))
    if not changes:
        print("nothing to do; try --self-test", file=sys.stderr)
        return 2
    print(json.dumps(verdicts(changes, fatal_cut=a.fatal_cut,
                              plddt_floor=a.plddt_floor,
                              use_disorder=not a.no_disorder_abstain,
                              use_rule_class=a.rule_class_abstain), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
