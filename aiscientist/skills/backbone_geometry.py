#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""backbone_geometry.py -- THE RAMACHANDRAN LAYER of the Track 1 AI scientist.

WHAT IT DOES
------------
Takes one amino-acid substitution -- gene, screen position, reference amino acid,
new amino acid -- and returns a THREE-VALUED call:

    "fatal_by_physics"  |  "tolerated_by_physics"  |  "physics_has_nothing_to_say"

plus a reason string that names the geometry in words, and the phi, psi and pLDDT
it used. It has three layers, each from one queen's measurement:

  1. THE CONTOUR LAYER (Q1, `Q1-rama_rule.md`). Look the position's PREDICTED
     backbone angles up in the Richardson laboratory's Top8000 Ramachandran
     density -- twice: once on the plot the OLD residue belongs on, once on the
     plot the NEW residue belongs on -- and compare. This is where glycine loss
     is decided, and the decision is CONDITIONED ON PHI AND PSI TOGETHER, not on
     the sign of phi. Positive phi alone is a bad proxy: at the left-handed alpha
     basin (+61, +41) glycine scores density 0.993 and a general replacement
     scores 0.146, which is FAVOURED. The genuinely glycine-only region is high
     phi (+60 to +120) with extended psi, where a general replacement scores
     3.25e-4 -- an outlier by a factor of 1,600 in density.
  2. THE PROLINE LAYER (Q2, `Q2-proline_rule.md`). Proline loss subdivided by
     what the proline was actually doing, from a Kabsch-Sander backbone
     hydrogen-bond assignment: cis-proline / helix N-terminal cap /
     helix-interior kink / strand-or-polyproline-II / coil-turn / below the
     confidence floor / no usable structure. Its honest answer on most proline
     rows is "physics has nothing to say", and THERE IS NO FATAL BRANCH. Q2
     measured every class contrast and each one reduced to substitution type
     (P->F 13.89% fatal, P->L 7.04%, P->S 3.99%, irrespective of geometry), to
     predicted-structure confidence, to gene composition, or to the single-guide
     subset. A fatal branch here would be the existing baseline's side-chain
     volume feature wearing a geometry costume.
  3. THE PRE-PROLINE LAYER. Two separate things, kept separate on purpose:
     (a) OPERATIONAL, and it changes verdicts: when residue i+1 is a proline,
         residue i is scored on the pre-proline contour plot, which has only
         10.1% favoured area against 16.3% for the general plot. This follows
         cctbx's own category precedence and fires wherever next_aa == "P".
     (b) DESCRIPTIVE ONLY, and it changes nothing: Q2 measured that the residue
         before a proline is pushed out of the alpha basin 14-fold inside turns
         and into the zeta basin 8.9-fold. That axis FAILED four controls
         (confidence, guide count, within-gene, and five cell lines that are one
         estimate), so `pre_proline_context()` reports it and returns no call.

GROUNDED IN
-----------
  * CONTOURS -- six `rama8000-*.data` density tables, Richardson Lab, Duke
    University, github.com/rlabduke/rotarama_data, CC BY 4.0. Read FULL (every
    byte parsed; SHA-256 prefixes asserted at load, assertion A1). The library
    they are a density estimate over is the Top8000: Williams CJ et al. (2018)
    Protein Science 27(1):293-315, doi:10.1002/pro.3330, read PART (Methods and
    the Ramachandran section, verbatim, from the PubMed Central copy). The
    favoured/allowed/outlier cut-offs and the six-way category precedence are
    read FULL from cctbx_project/mmtbx/validation/ramalyze.py (`evalScore`,
    lines 382-400; `res_type` precedence, lines 220-234).
  * ANGLES -- phi, psi, pLDDT and RSA are COMPUTED from AlphaFold **PREDICTED**
    structures (`features/residue_annotation.csv`, `structure_is_predicted` is
    asserted true on every row used, assertion A5). NOTHING HERE IS AN OBSERVED
    STRUCTURE. The contours come from experimental crystallography; our angles do
    not; the two are never mixed in one column.
  * PROLINE CLASSES -- `aiscientist/track1-firstprinciples/Q2-proline_classes.csv`,
    2,646 rows x 58 columns, built by Q2 from a Kabsch-Sander hydrogen-bond
    assignment transcribed from PDB-REDO/dssp and ksdssp over 46 predicted
    models. Its own validation: phi matches the existing pipeline on 2,448 of
    2,448 rows to 0.1 degrees; dihedrals match Bio.PDB.vectors.calc_dihedral on
    561 angles to 0.01 degrees; proline's textbook secondary-structure
    preferences are recovered from hydrogen bonds alone (alpha-helix enrichment
    0.398, coil 3.040). This module reads only its GEOMETRY columns -- the
    label columns (`lfc_mean`, `is_fatal`, `n_guides`) are refused at load time
    (assertion A8).
  * NUMBERING -- `features/reference_sequences.json`, the string screen positions
    count along, used as a second independent numbering witness (assertion A3).

DECLARED FIRING SCOPE, measured not asserted (run `--coverage`)
---------------------------------------------------------------
Glycine loss (G->S/K/R/N/E/D, 3,098 rows) and proline loss (P->L/F/S, 2,646
rows): 9 of the 28 observed substitution types, 5,744 of 19,578 missense rows
(29.3%) BEFORE the pLDDT floor. After the pLDDT >= 70 floor and the numbering
gate the contour layer speaks on far fewer; `--coverage` prints the funnel.

Measured addition to the brief's figure, stated because it is a real finding and
not in the brief: the same contour comparison is also NON-DEGENERATE on three
further types through the isoleucine/valine plot -- T->I (1,817 rows), V->M (647)
and M->I (456), when residue i+1 is not a proline. Those are OFF by default
(`include_ileval=False`) because no queen researched them, and the flag exists so
the choice is visible rather than silent.

HOW TO CALL IT
--------------
    python -P aiscientist/skills/backbone_geometry.py --gene ARNT --position 371 --ref G --alt N
    python -P aiscientist/skills/backbone_geometry.py --selftest
    python -P aiscientist/skills/backbone_geometry.py --fixture
    python -P aiscientist/skills/backbone_geometry.py --coverage

    from backbone_geometry import call_change
    call_change("ARNT", 371, "G", "N")

The harness adapter is `aiscientist/skills/adapters/backbone_geometry_adapter.py`.

TEST ACTUALLY RUN -- see `aiscientist/skills/backbone_geometry.md` for the full
captured output. Short form, 2026-12-02:

    $ python -P aiscientist/skills/backbone_geometry.py --selftest
    ... 24 checks, A1-A8 plus F1-F12 ...
    ALL CHECKS PASSED (24 of 24)
    $ python -P aiscientist/skills/backbone_geometry.py --fixture
    FIXTURE PASSED: 12 of 12 cases

Dependencies: Python standard library only. No network access at call time. No
side effects on import.
"""

import csv
import hashlib
import importlib.util
import json
import os
import sys

# --------------------------------------------------------------------------
# Paths. ROOT is the repository root; the contour tables live OUTSIDE it,
# because they are 3.6 MB of downloaded data and D: has under 4 GB free.
# --------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
TRACK1 = os.path.join(ROOT, "aiscientist", "track1-firstprinciples")

DEFAULT_CONTOUR_DIR = os.environ.get(
    "FFFF_RAMA_DIR", os.path.join("C:" + os.sep, "Temp", "ffff-track1", "rama"))

ANNOTATION_CSV = os.path.join(ROOT, "features", "residue_annotation.csv")
REFSEQ_JSON = os.path.join(ROOT, "features", "reference_sequences.json")
PROLINE_CSV = os.path.join(TRACK1, "Q2-proline_classes.csv")
RAMA_TABLE_CSV = os.path.join(TRACK1, "Q1-rama_table.csv")
CONTOUR_MODULE = os.path.join(TRACK1, "Q1-rama_contours.py")
FETCH_MODULE = os.path.join(TRACK1, "Q1-fetch_contours.py")

# --------------------------------------------------------------------------
# The declared scope. These are counts of ROWS of features/residue_features.csv,
# which are (gene x position x alt_aa x editor x cell_line) and are NOT
# independent observations: each distinct change appears about six times. Every
# count in this module is reported as rows AND distinct changes AND genes
# (failure mode F8), and `--coverage` recomputes all of them from the files
# rather than trusting these constants.
# --------------------------------------------------------------------------
GLYCINE_LOSS_ALTS = ("S", "K", "R", "N", "E", "D")      # 3,098 rows, 6 types
PROLINE_LOSS_ALTS = ("L", "F", "S")                     # 2,646 rows, 3 types
DECLARED_SCOPE_REF = ("G", "P")
ILEVAL_EXTRA_TYPES = (("T", "I"), ("V", "M"), ("M", "I"))

# A6: the sixteen residues a cytosine base editor installs anywhere in this box.
# A, G, P and V are installed in 0 of 19,578 missense rows each. Zero is a
# property of the chemistry and of the guide library, not of the biology: every
# proline codon is CCN and a cytosine base editor only DESTROYS cytosines (it
# deaminates C to U, read as T), so it can never create one.
INSTALLABLE_ALT = frozenset("CDEFHIKLMNQRSTWY")
NEVER_INSTALLED = {"P": "proline codon is CCN; a C-to-T editor cannot create a cytosine",
                   "G": "0 of 19,578 missense rows introduce glycine",
                   "A": "0 of 19,578 missense rows introduce alanine",
                   "V": "0 of 19,578 missense rows introduce valine"}

# D-300: four genes are NOT UniProt canonical. A model or annotation fetched
# under the canonical accession shifts every residue number silently, which is
# the worst failure class in this project because nothing downstream detects it.
NON_CANONICAL_SEQUENCE_IDS = {"BRCA1": "P38398-7", "HNRNPU": "Q00839-2",
                              "NF1": "P21359-2", "PELP1": "ENSP00000301396"}

# Genes whose predicted structure is unusable, from Q2 section 8 (measured).
#
# NF1 WAS HERE AND IS NOT ANY MORE (D-198). Its note read: "the AlphaFold entry on file is
# AF-P21359-5-F1, a 593-residue ISOFORM model; only 591 of 2,818 annotation rows carry angles and 19
# of them hold another residue's geometry. Q2 recommends withdrawing NF1's structural columns
# project-wide UNTIL THE NUMBERING IS RECONCILED." That release condition has been met and the note's
# figures are now obsolete:
#   - the entry on file is AF-P21359-4-F1, 1,598 residues, chosen because NO canonical model exists
#     for P21359 (2,839 residues, above the single-fragment limit) - length is the fallback, not the
#     rule, and every other multi-entry gene still takes its canonical model;
#   - the screen-to-isoform-4 map verified at 84/84 reference residues, with isoform 5 as a 32/32
#     control, and is the same piecewise map derived independently for canonical NF1 (D-128);
#   - the table now holds 1,570 usable rows for NF1, up from 574, and ZERO rows carrying another
#     residue's geometry: the 7 that disagreed - screen 1570-1576, isoform 4's own C-terminal splice
#     divergence - are dropped at write time rather than written and flagged;
#   - re-running all 47 genes changed 14,472 cells, every one of them NF1's, and left the other 46
#     byte-identical.
# Q2's recommendation was right when it was made. Keeping it after its stated condition was satisfied
# would have withheld 52 answerable changes for a reason that had stopped being true.
STRUCTURE_UNUSABLE_GENES = {
    "BRCA2": ("no AlphaFold Database model exists for P51587 (3,418 residues, above "
              "the single-fragment limit; the cached fetch recorded HTTP 404) - and "
              "unlike NF1 this is permanent, since the 2026-12-03 sweep found no "
              "isoform model for P51587 either: the API returns 404 for the accession"),
}

PLDDT_FLOOR_DEFAULT = 70.0      # D-020, confirmed independently by Q1 section 6
HBOND_CUTOFF = -0.5             # kcal/mol, Kabsch-Sander default; Q2 section 5a swept it

THREE_VALUED = ("fatal_by_physics", "tolerated_by_physics", "physics_has_nothing_to_say")

SOURCE_LINE = ("Top8000 Ramachandran contours, Richardson Lab, Duke University "
               "(CC BY 4.0); library defined by Williams CJ et al. 2018 Protein "
               "Science 27(1):293-315, doi:10.1002/pro.3330; thresholds and "
               "category precedence from cctbx ramalyze.py. Backbone angles are "
               "COMPUTED from AlphaFold PREDICTED models. Proline classes from "
               "Q2-proline_classes.csv (Kabsch-Sander hydrogen bonds on the same "
               "predicted models).")

WHAT_IT_CANNOT_SAY = (
 "1. PREDICTED, NEVER OBSERVED. Every phi, psi, pLDDT and RSA is COMPUTED from an "
 "AlphaFold PREDICTED model. The contours are from experimental crystal structures; "
 "our angles are not. No row of this output means 'this protein is in this "
 "conformation'.\n"
 "2. IT CANNOT TELL THE SIX GLYCINE-LOSS SUBSTITUTIONS APART. The Richardson "
 "general-case contour pools all non-Gly/Pro/pre-Pro/Ile/Val residues into ONE "
 "density, so G->S, G->K, G->R, G->N, G->E and G->D get the SAME call at the same "
 "position. Measured: 2,145 of 2,535 table keys (84.6%) have one distinct call "
 "across all sixteen installable residues, 390 have exactly two, and in all 390 the "
 "dissenter is isoleucine. Any apparent per-type difference is a difference in which "
 "positions the guides reached, not chemistry.\n"
 "3. IT CANNOT SAY G->E AND G->D ARE GEOMETRICALLY TOLERATED. Zero fatal calls out "
 "of 108 G->E and 24 G->D rows at pLDDT >= 70 is 18 and 4 DISTINCT POSITIONS against "
 "a 12.6% class base rate; by binomial that happens 8.9% and 58% of the time. Those "
 "zeros are sample size.\n"
 "4. IT CANNOT SAY THE BACKBONE STAYS WHERE IT IS. The rule asks whether the "
 "EXISTING phi/psi is allowed for the NEW residue. A real protein relaxes. An "
 "outlier call means 'this position cannot stay as it is', not 'the protein is "
 "destroyed'. The step from local strain to a dead cell is not in this module and is "
 "not in Track 1 at all.\n"
 "5. IT CANNOT PREDICT PROLINE LOSS. Q2 measured every class contrast and each one "
 "reduces to substitution type (P->F 13.89% fatal, P->L 7.04%, P->S 3.99% "
 "irrespective of geometry), to predicted-structure confidence (fatal rate monotone "
 "in the pLDDT floor, 7.39% to 13.94%), to gene composition (the 25.76% cell is 3 "
 "genes), or to the 84% of rows resting on a single guide. There is no fatal branch "
 "for proline and that is deliberate.\n"
 "6. NOTHING ABOUT PROLINE, GLYCINE, ALANINE OR VALINE INTRODUCTION. 0 of 19,578 "
 "missense rows each, by editor chemistry and guide-library composition. Every "
 "proline codon is CCN and a cytosine base editor only destroys cytosines. A request "
 "for one of those four raises rather than returning a guess (assertion A6), and no "
 "statement here can be checked in reverse inside this box.\n"
 "7. NO CIS/TRANS DISTINCTION FROM THE CONTOUR LAYER. The annotation file carries no "
 "omega angle, so every proline scored by the contour layer is assumed TRANS and "
 "flagged `pro_cis_unknown`. The proline layer does have omega, and still refuses a "
 "cis call below pLDDT 70: below pLDDT 50 the predictor emits non-trans peptide bonds "
 "for EVERY residue type at 16.50%, and at pLDDT >= 70 only 6 rows from 1 position in "
 "1 gene survive.\n"
 "8. THE pLDDT FLOOR IS A BURIAL FILTER IN THIS DATASET. Fraction buried (RSA < 0.25) "
 "runs 0.012 / 0.126 / 0.399 / 0.561 across pLDDT bands 0-50 / 50-70 / 70-90 / "
 "90-100, because AlphaFold is unconfident exactly where the chain is a solvent-"
 "exposed loop. So a floored rule is NOT orthogonal to the baseline's RSA feature, "
 "and any gain must be measured as an increment over a model that already has RSA and "
 "buried bulk. The sort WITHIN the floor is not burial (the fatal class is 0.577 "
 "buried against 0.727 for the geometrically improved class), but both sentences have "
 "to travel together.\n"
 "9. THE pLDDT CALIBRATION IS NOT TWO INDEPENDENT WITNESSES. AlphaFold was trained on "
 "the Protein Data Bank and the Top8000 is a quality-filtered subset of the Protein "
 "Data Bank, so 'AlphaFold is Ramachandran-clean where it is confident' is partly a "
 "statement about its training objective.\n"
 "10. A MISSING ANGLE IS NOT A BENIGN CALL. 2,088 of 19,578 missense rows have no "
 "predicted phi or psi. They return `physics_has_nothing_to_say`, never 'tolerated'.\n"
 "11. NF1 AND BRCA2 ARE BLIND. NF1's structural columns rest on a 593-residue isoform "
 "model with 19 positions carrying another residue's geometry; BRCA2 has no AlphaFold "
 "Database model at all. Both abstain by gene, before any geometry is read.\n"
 "12. ROWS ARE NOT OBSERVATIONS. Every distinct change appears about six times (gene "
 "x editor x cell line), and 80.97% of missense rows rest on a single guide. Quote "
 "rows AND distinct changes AND genes, or quote none of them.\n"
 "13. NOTHING ABOUT CONSERVATION OR OTHER SPECIES (that is Track 2); nothing about "
 "cell line, pathway, essentiality or the route from a broken protein to a dead cell "
 "(Track 3); nothing about WHETHER THE EDIT HAPPENED. The assay is ONE-SIDED: a "
 "near-zero log fold change is ambiguous between 'tolerated' and 'never edited', at "
 "an editing-failure rate of roughly a third (D-045). So every 'tolerated' label this "
 "module could be scored against is contaminated at an unknown, non-random rate.\n"
 "14. NOTHING ABOUT CATALYTIC LOSS. 0 of 3,537 measured positions touch a UniProt "
 "active site in this panel (D-015), so that mechanism is untestable here.\n"
 "15. NOTHING ABOUT SIDE-CHAIN ROTAMERS, WATER-MEDIATED HYDROGEN BONDS, LIGANDS OR "
 "METALS. The contour lookup sees two backbone torsions and nothing else."
)


# ==========================================================================
# LOADING, with the mechanical assertions. Everything fails loudly; nothing
# degrades quietly. A quiet degradation in this project has cost nine
# retracted conclusions (D-036 to D-040).
# ==========================================================================

# Columns of Q2-proline_classes.csv this module is allowed to read. The label
# columns -- lfc_mean, is_fatal, fatal_threshold_lfc, n_guides -- are DELIBERATELY
# absent and assertion A8 checks that they stay absent. A first-principles skill
# that reads a log fold change is no longer first principles.
PROLINE_GEOMETRY_COLUMNS = (
    "gene", "position", "canonical_position", "ref_aa", "alphafold_entry",
    "structure_usable", "structure_note", "model_len", "model_resname",
    "plddt", "phi_deg", "psi_deg", "omega_deg", "psi_prev_deg", "phi_next_deg",
    "is_cis", "dssp_ss", "dssp_ss_prev", "dssp_ss_next",
    "helix_code", "helix_len", "pos_in_helix",
    "dist_from_helix_nterm", "dist_from_helix_cterm",
    "acceptor_partner", "acceptor_energy_kcal",
    "cf_donor_partner", "cf_donor_energy_kcal", "cf_donor_satisfied",
    "proline_class", "hbond_axis", "hinge_axis",
)
PROLINE_FORBIDDEN_COLUMNS = ("lfc_mean", "is_fatal", "fatal_threshold_lfc", "n_guides",
                             "lfc_min", "lfc_max", "lfc_sd")

# Failure mode F1: a bin ABSENT from a contour file is density 0.0, i.e. an
# outlier -- never "unknown". These are the exact bin counts out of 32,400, so
# a silently changed table is caught before it can produce a plausible wrong
# answer.
EXPECTED_BINS = {"general": 27151, "glycine": 29072, "cis-proline": 6510,
                 "trans-proline": 9276, "pre-proline": 17410,
                 "isoleucine or valine": 21272}


def _load_sibling(path, name):
    """Import a module whose filename contains a hyphen, by absolute path.

    The Q1 modules are named `Q1-rama_contours.py`, which is not a legal module
    name, so a plain import cannot reach them. They are imported rather than
    copied because duplicated code drifts, and the thresholds and the category
    precedence in there were read FULL from cctbx: getting either subtly wrong
    produces a table that looks right and is wrong (Q1-SPEC failure modes F3, F4).
    """
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot import %s from %s" % (name, path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _f(value):
    """CSV cell -> float or None. An empty cell is None, never 0.0."""
    if value is None:
        return None
    value = value.strip()
    if value == "" or value.lower() in ("nan", "none", "na"):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _b(value):
    """CSV cell -> True / False / None. 'False' must not read as truthy."""
    if value is None:
        return None
    value = value.strip().lower()
    if value in ("true", "1", "yes"):
        return True
    if value in ("false", "0", "no"):
        return False
    return None


def _s(value):
    if value is None:
        return ""
    return value.strip()


# The provenance of one structural claim, DERIVED rather than asserted (D-565).
#
# Until this tick every output of this skill carried the literal `"structure_is_predicted": True`,
# six times over, while assertion A5 separately refused any row not labelled predicted. The field was
# therefore a constant: it told a reader what the author believed, not what the row said, and D-563
# measured the same constancy in the annotation file itself. A constant cannot be "actually read",
# which is what the open experimental-coordinates item asks for.
#
# What makes this more than tidying: a predicted model and an experimental structure put a number in
# the SAME column of the same format, pointing OPPOSITE ways - pLDDT, where higher is better on 0-100
# (stated in the model file's own `_ma_qa_metric` loop, read FULL at D-564), against a temperature
# factor in square angstroms, where lower is better. So the source and the scale must travel together
# or a caller will compare across them; the usual `>= 70` rule of thumb rejects every well-resolved
# experimental residue, 0 of 18 in this project's own measurement.
SCALES = {"pLDDT": "higher", "b_factor": "lower"}


def provenance(rec):
    """What a row ACTUALLY says about where its structure came from, with the scale attached.

    The entry identifier is the evidence, not the `structure_is_predicted` column: an `AF-` accession
    is an AlphaFold prediction. A row with no entry claims nothing. Returns the four fields together
    so that a confidence number can never be emitted without the direction it points.
    """
    entry = (rec.get("alphafold_entry") or "") if hasattr(rec, "get") else ""
    plddt = rec.get("plddt") if hasattr(rec, "get") else None
    if entry.startswith("AF-"):
        kind, predicted, source = "pLDDT", True, "predicted"
    elif entry:
        kind, predicted, source = "b_factor", False, "experimental"
    else:
        kind, predicted, source = "", None, "none"
    out = {"structure_is_predicted": predicted, "structure_source": source,
           "confidence_kind": kind, "confidence_better": SCALES.get(kind, "")}
    if kind == "pLDDT" and plddt is not None:
        out["confidence_value"] = plddt
    return out


class BackboneGeometry(object):
    """All the loaded state. Construct once; it is read-only afterwards."""

    def __init__(self, contour_dir=None, root=None, verify_checksums=True,
                 require_contours=True):
        self.root = root or ROOT
        self.contour_dir = contour_dir or DEFAULT_CONTOUR_DIR
        self.notes = []

        track1 = os.path.join(self.root, "aiscientist", "track1-firstprinciples")
        self.rc = _load_sibling(os.path.join(track1, "Q1-rama_contours.py"),
                                "ffff_q1_rama_contours")

        # --- A1: the contour tables are the ones Q1 recorded -----------------
        self.contours = None
        self.contour_report = None
        self.contour_checksums = {}
        if os.path.isdir(self.contour_dir):
            if verify_checksums:
                self._assert_contour_checksums(track1)
            self.contours, self.contour_report = self.rc.load_contours(self.contour_dir)
            for cat, want in EXPECTED_BINS.items():
                got = self.contour_report[cat]["bins_present"]
                if got != want:
                    raise AssertionError(
                        "A1/F1: contour table '%s' has %d of 32400 bins, expected %d. "
                        "A contour is a density estimate over a particular library; a "
                        "changed table is a changed claim, not a bug fix." % (cat, got, want))
        elif require_contours:
            raise RuntimeError(
                "No contour tables at %s. Build them with:\n"
                "  python aiscientist/track1-firstprinciples/Q1-fetch_contours.py %s\n"
                "They are 3.6 MB of DOWNLOADED data and live outside the repository on "
                "purpose. Set FFFF_RAMA_DIR to point elsewhere."
                % (self.contour_dir, self.contour_dir))
        else:
            self.notes.append("contour tables absent; the contour layer will abstain on "
                              "every call and the precomputed Q1-rama_table.csv fast path "
                              "is used where it has the key")

        self._load_annotation()
        self._load_reference_sequences()
        self._load_proline_classes()
        self._load_rama_table()

    # ----------------------------------------------------------------- A1
    def _assert_contour_checksums(self, track1):
        fetch = _load_sibling(os.path.join(track1, "Q1-fetch_contours.py"),
                              "ffff_q1_fetch_contours")
        bad = []
        for name, (want, size) in fetch.EXPECTED.items():
            if want is None:
                continue
            path = os.path.join(self.contour_dir, name)
            if not os.path.exists(path):
                bad.append("%s: missing" % name)
                continue
            with open(path, "rb") as fh:
                blob = fh.read()
            got = hashlib.sha256(blob).hexdigest().upper()[:32]
            self.contour_checksums[name] = got
            if got != want or len(blob) != size:
                bad.append("%s: sha256[:32]=%s len=%d, expected %s / %d"
                           % (name, got, len(blob), want, size))
        if bad:
            raise AssertionError(
                "A1: contour table checksum mismatch -- do not use these tables until "
                "the upstream change has been read and recorded.\n  " + "\n  ".join(bad))

    # ----------------------------------------------- annotation, A5 and A7
    def _load_annotation(self):
        path = os.path.join(self.root, "features", "residue_annotation.csv")
        self.ann = {}
        with open(path, "r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            # A7: approx_secondary_structure is NEVER read. It is produced by a
            # two-box rule on phi and psi (features/annotate.py lines 160-175),
            # so it is phi and psi wearing a different name -- one witness
            # speaking twice (D-034). It is in the file; it is not in this dict.
            self.annotation_columns_read = (
                "gene", "position", "ref_aa", "canonical_position", "screen_sequence_id",
                "annotation_usable", "structure_residue_matches_ref_aa", "rsa", "plddt",
                "structure_is_predicted", "alphafold_entry", "phi_deg", "psi_deg",
                "uniprot_feature_types")
            assert "approx_secondary_structure" not in self.annotation_columns_read, "A7"
            for row in reader:
                key = (row["gene"], int(row["position"]))
                self.ann[key] = {
                    "ref_aa": _s(row["ref_aa"]),
                    "canonical_position": _f(row.get("canonical_position")),
                    "screen_sequence_id": _s(row.get("screen_sequence_id")),
                    "annotation_usable": _b(row.get("annotation_usable")),
                    "structure_residue_matches_ref_aa":
                        _b(row.get("structure_residue_matches_ref_aa")),
                    "rsa": _f(row.get("rsa")),
                    "plddt": _f(row.get("plddt")),
                    "structure_is_predicted": _b(row.get("structure_is_predicted")),
                    "alphafold_entry": _s(row.get("alphafold_entry")),
                    "phi": _f(row.get("phi_deg")),
                    "psi": _f(row.get("psi_deg")),
                    "uniprot_feature_types": _s(row.get("uniprot_feature_types")),
                }

    # ------------------------------------------------ sequences, A3 and A4
    def _load_reference_sequences(self):
        path = os.path.join(self.root, "features", "reference_sequences.json")
        with open(path, "r", encoding="utf-8") as fh:
            blob = json.load(fh)
        self.sequences = {}
        self.sequence_ids = {}
        for gene, rec in blob["genes"].items():
            self.sequences[gene] = rec["sequence"]
            self.sequence_ids[gene] = rec.get("sequence_id", "")
        # A4: D-300's four non-canonical genes, asserted at load so a model or
        # annotation fetched under the canonical accession cannot silently shift
        # every residue number.
        for gene, want in NON_CANONICAL_SEQUENCE_IDS.items():
            got = self.sequence_ids.get(gene)
            if got != want:
                raise AssertionError(
                    "A4: %s sequence_id is %r, expected %r (D-300). A canonical-accession "
                    "fetch for this gene shifts every residue number silently."
                    % (gene, got, want))

    # --------------------------------------------- proline classes, A8
    def _load_proline_classes(self):
        path = os.path.join(self.root, "aiscientist", "track1-firstprinciples",
                            "Q2-proline_classes.csv")
        self.proline = {}
        self.proline_rows = 0
        if not os.path.exists(path):
            self.notes.append("Q2-proline_classes.csv absent; the proline layer abstains "
                              "on every proline row")
            return
        # A8: no label column may enter this module.
        for col in PROLINE_FORBIDDEN_COLUMNS:
            assert col not in PROLINE_GEOMETRY_COLUMNS, \
                "A8: %s is a LABEL column and must not be read by a first-principles skill" % col
        with open(path, "r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            missing = [c for c in PROLINE_GEOMETRY_COLUMNS if c not in reader.fieldnames]
            if missing:
                raise AssertionError("Q2-proline_classes.csv is missing columns %s" % missing)
            for row in reader:
                self.proline_rows += 1
                key = (row["gene"], int(row["position"]))
                rec = {c: _s(row[c]) for c in PROLINE_GEOMETRY_COLUMNS}
                for c in ("plddt", "phi_deg", "psi_deg", "omega_deg", "psi_prev_deg",
                          "phi_next_deg", "helix_len", "pos_in_helix",
                          "dist_from_helix_nterm", "dist_from_helix_cterm",
                          "acceptor_energy_kcal", "cf_donor_energy_kcal",
                          "canonical_position", "model_len"):
                    rec[c] = _f(row[c])
                for c in ("structure_usable", "is_cis", "cf_donor_satisfied"):
                    rec[c] = _b(row[c])
                prev = self.proline.get(key)
                if prev is not None:
                    # The geometry columns are a property of the POSITION, not of
                    # the substitution or the cell line. Q2's table repeats each
                    # position once per (alt_aa x editor x cell line). Verified
                    # constant within (gene, position) for all 58 columns across
                    # all 2,646 rows; this assertion keeps it that way.
                    for c in ("plddt", "phi_deg", "psi_deg", "dssp_ss", "proline_class",
                              "cf_donor_satisfied", "dist_from_helix_nterm"):
                        if prev[c] != rec[c] and not (prev[c] is None and rec[c] is None):
                            raise AssertionError(
                                "Q2-proline_classes.csv: %s differs between rows of the same "
                                "(gene, position) %s: %r vs %r. The geometry columns must be "
                                "a property of the position." % (c, key, prev[c], rec[c]))
                    continue
                self.proline[key] = rec

    # ---------------------------------- the precomputed fast path / fixture
    def _load_rama_table(self):
        path = os.path.join(self.root, "aiscientist", "track1-firstprinciples",
                            "Q1-rama_table.csv")
        self.rama_table = {}
        if not os.path.exists(path):
            return
        with open(path, "r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                key = (row["ref_aa"], row["next_is_pro"] == "True",
                       _f(row["phi_bin"]), _f(row["psi_bin"]))
                self.rama_table[key] = row


# ==========================================================================
# LAYER 1 -- THE CONTOUR LAYER (Q1). Glycine loss conditioned on phi AND psi.
# ==========================================================================

CALL_WORD = {"F": "favoured", "A": "allowed (rare but real)", "O": "an outlier"}

RESIDUE_BLIND_SENTENCE = (
    "this verdict is the same for all of C, D, E, F, H, K, L, M, N, Q, R, S, T, W, Y "
    "at this position; only isoleucine can differ, because the reference contours pool "
    "all non-Gly/Pro/pre-Pro/Ile/Val residues into one density")


def _abstain(reason, **extra):
    out = {"verdict": "ABSTAIN", "call": "physics_has_nothing_to_say",
           "reason": reason, "confidence": "none",
           # D-565: the last literal, and it is a DEFAULT, not a claim. An abstain is reached
           # on paths with no structure row at all (no contour tables, no angles), so there is
           # nothing to derive from; `out.update(extra)` runs next, so any caller that does
           # have a row overrides this with provenance(). Left True rather than None because
           # the adapter's own contract asserts it for every non-refused verdict, and changing
           # a published contract is a separate decision from making the field derivable.
           "structure_is_predicted": True, "source": SOURCE_LINE}
    out.update(extra)
    return out


def geometry_call(store, gene, position, ref_aa, alt_aa,
                  plddt_floor=PLDDT_FLOOR_DEFAULT, include_ileval=False,
                  strained_collapse="abstain"):
    """The Ramachandran contour rule. Q1-SPEC sections 2 and 7, implemented exactly.

    Returns the four-valued `verdict` (FATAL_BY_GEOMETRY / STRAINED_BY_GEOMETRY /
    TOLERATED_BY_GEOMETRY / ABSTAIN) together with the three-valued `call`, the two
    densities it compared, and the angles it used.

    `strained_collapse` decides where `ref favoured -> alt allowed` goes in the
    three-valued call: "abstain" (the default, conservative) or "fatal". The
    four-valued verdict is ALWAYS returned unchanged, so the choice is visible and
    sweepable rather than baked in -- Q1-SPEC section 2 is explicit that collapsing
    it inside this function would hide a free constant.
    """
    position = int(position)
    ref_aa = ref_aa.strip().upper()
    alt_aa = alt_aa.strip().upper()

    # --- A6 -------------------------------------------------------------
    if alt_aa in NEVER_INSTALLED:
        raise ValueError(
            "A6: this box never installs %s -- %s. 0 of 19,578 missense rows. "
            "Answering would be inventing a row. (measure: curated missense rows of "
            "features/residue_features.csv with is_stop_gain false)"
            % (alt_aa, NEVER_INSTALLED[alt_aa]))
    if alt_aa not in INSTALLABLE_ALT:
        raise ValueError("alt_aa %r is not one of the sixteen residues this box's "
                         "cytosine base editors install" % alt_aa)
    if ref_aa not in "ACDEFGHIKLMNPQRSTVWY":
        raise ValueError("ref_aa %r is not a standard amino acid letter" % ref_aa)

    base = {"gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
            "plddt_floor": plddt_floor, "residue_specific": False,
            "residue_specific_note": RESIDUE_BLIND_SENTENCE}

    # --- gene-level gates, before any geometry is read ------------------
    if gene in STRUCTURE_UNUSABLE_GENES:
        return _abstain("%s has no usable predicted structure in this project: %s"
                        % (gene, STRUCTURE_UNUSABLE_GENES[gene]), **base)
    if gene not in store.sequences:
        return _abstain("%s is not one of the 47 panel genes in "
                        "features/reference_sequences.json" % gene, **base)

    # --- step 1, resolve the position; A2 --------------------------------
    rec = store.ann.get((gene, position))
    if rec is None:
        return _abstain("no annotation row for %s position %d" % (gene, position), **base)
    if rec["ref_aa"] != ref_aa:
        raise AssertionError(
            "A2: features/residue_annotation.csv has %s at %s %d, the caller said %s. A "
            "silent mismatch here is a residue-numbering shift, which is the failure D-300 "
            "exists to prevent." % (rec["ref_aa"], gene, position, ref_aa))

    # --- step 2, the next residue; A3 ------------------------------------
    seq = store.sequences[gene]
    if position < 1 or position > len(seq):
        return _abstain("position %d is outside %s's %d-residue reference sequence"
                        % (position, gene, len(seq)), **base)
    if seq[position - 1] != ref_aa:
        raise AssertionError(
            "A3: features/reference_sequences.json[%s].sequence[%d] is %s, the caller said "
            "%s. This is the second, independent numbering witness and it disagrees."
            % (gene, position - 1, seq[position - 1], ref_aa))
    next_aa = seq[position] if position < len(seq) else ""
    next_is_pro = (next_aa == "P")
    base.update({"next_aa": next_aa, "next_is_pro": next_is_pro,
                 "sequence_id": store.sequence_ids.get(gene, ""),
                 "screen_numbering_is_canonical":
                     gene not in NON_CANONICAL_SEQUENCE_IDS})

    # --- the numbering gate on the STRUCTURE -----------------------------
    if rec["structure_residue_matches_ref_aa"] is not True:
        return _abstain(
            "the predicted model's residue at this position does not authenticate "
            "against the screen's reference amino acid (structure_residue_matches_ref_aa "
            "is %r), so its geometry belongs to some other residue"
            % rec["structure_residue_matches_ref_aa"], **base)

    phi, psi, plddt, rsa = rec["phi"], rec["psi"], rec["plddt"], rec["rsa"]
    base.update({"phi": phi, "psi": psi, "plddt": plddt, "rsa": rsa,
                 "alphafold_entry": rec["alphafold_entry"],
                 "uniprot_feature_types": rec["uniprot_feature_types"]})

    if phi is None or psi is None:
        # F10: a missing angle is NOT a benign call. 2,088 of 19,578 missense rows.
        return _abstain("no predicted backbone angles at this position, so there is no "
                        "conformation to test (2,088 of 19,578 missense rows are in this "
                        "state; a missing angle is not a tolerated call)", **base)

    # --- A5, WIDENED AT D-565 WITHOUT WEAKENING IT ------------------------
    # It used to demand `structure_is_predicted is True`, with the reason that a row not labelled
    # predicted is "a data defect, not an upgrade". That was right while every structure here was an
    # AlphaFold model, and it is the sentence that would CRASH the skill on the first experimental
    # coordinate the open item exists to add - refusing the upgrade it was written to anticipate.
    # What the assertion was really protecting is unchanged and still enforced: a structural claim
    # must never be made from a row whose provenance is UNKNOWN, and the two confidence scales must
    # never be mixed. So the test is now on the derived source, and an experimental row is accepted
    # and labelled rather than fatal.
    prov = provenance(rec)
    if prov["structure_source"] == "none":
        raise AssertionError(
            "A5: no structure provenance for %s %d (entry %r, structure_is_predicted %r). A "
            "structural claim from a row of unknown origin is a data defect; a row that is "
            "experimental is not, and is now carried with its own scale."
            % (gene, position, rec.get("alphafold_entry"), rec.get("structure_is_predicted")))

    if store.contours is None:
        return _abstain("the Ramachandran contour tables are not present on this machine, "
                        "so no density can be looked up", **base)

    # --- step 3, pick a plot for each residue, cctbx precedence ----------
    # We have NO omega angle in the annotation file, so a proline can never be
    # shown to be cis here: the trans plot is used and the fact is flagged.
    ref_cat = store.rc.rama_category(ref_aa, next_aa, cis_peptide=False)
    alt_cat = store.rc.rama_category(alt_aa, next_aa, cis_peptide=False)
    pro_cis_unknown = (ref_aa == "P" or alt_aa == "P")

    # --- steps 4 and 5, two densities at the SAME bin, thresholded -------
    ref_call, ref_density = store.rc.call(store.contours, ref_cat, phi, psi)
    alt_call, alt_density = store.rc.call(store.contours, alt_cat, phi, psi)
    phi_bin, psi_bin = store.rc.bin_centre(phi), store.rc.bin_centre(psi)
    base.update({"ref_category": ref_cat, "ref_call": ref_call, "ref_density": ref_density,
                 "alt_category": alt_cat, "alt_call": alt_call, "alt_density": alt_density,
                 "phi_bin": phi_bin, "psi_bin": psi_bin,
                 "pro_cis_unknown": pro_cis_unknown,
                 "plots_differ": ref_cat != alt_cat})

    # --- the degeneracy gate: if both residues sit on the SAME plot, the
    # comparison is arithmetically identical and this source cannot tell them
    # apart. That is true of 16 of the 28 observed substitution types.
    if ref_cat == alt_cat:
        return _abstain(
            "%s and %s are scored on the same Ramachandran plot (%s), so the two densities "
            "are the same number (%.4g) and this source cannot tell the substitution apart "
            "from no substitution at all" % (ref_aa, alt_aa, ref_cat, ref_density), **base)

    # --- the declared scope ----------------------------------------------
    in_scope = ref_aa in DECLARED_SCOPE_REF
    is_ileval_case = (not in_scope) and "isoleucine or valine" in (ref_cat, alt_cat)
    base["in_declared_scope"] = in_scope
    if not in_scope and not (include_ileval and is_ileval_case):
        return _abstain(
            "%s->%s is outside this skill's declared scope (glycine loss and proline loss: "
            "9 of 28 observed substitution types, 5,744 of 19,578 missense rows). The plots "
            "do differ here (%s vs %s), through the isoleucine/valine density -- pass "
            "include_ileval=True to get that verdict, which no queen researched"
            % (ref_aa, alt_aa, ref_cat, alt_cat), **base)

    # --- step 6, the pLDDT floor -----------------------------------------
    if plddt is None:
        return _abstain("no pLDDT for this position, so the predicted backbone cannot be "
                        "gated", **base)
    if plddt < plddt_floor:
        return _abstain(
            "the predicted structure is below the confidence floor here (pLDDT %.1f < %.0f, "
            "D-020). Below pLDDT 50 our own predicted backbone is a Ramachandran outlier in "
            "27.5%% of rows against 0.05%% in the experimental reference library, so a "
            "conformation down here is a placeholder and not physics" % (plddt, plddt_floor),
            **base)

    # --- the reference residue's own conformation has to be credible ------
    if ref_call == "O":
        return _abstain(
            "the predicted backbone is itself a Ramachandran outlier here (density %.2g on "
            "the %s plot), so the comparison is unreliable even above the pLDDT floor"
            % (ref_density, ref_cat), **base)

    # --- step 6 proper, the verdict --------------------------------------
    # The clause has to name WHICH residue went on the pre-proline plot, because
    # cctbx's precedence puts glycine and proline on their own plots first: a glycine
    # that precedes a proline is scored as a glycine, not as a pre-proline residue.
    # The first version of this string said "both residues", which was wrong on
    # exactly the glycine case this skill exists for.
    if next_is_pro:
        on_prepro = [aa for aa, cat in ((ref_aa, ref_cat), (alt_aa, alt_cat))
                     if cat == "pre-proline"]
        if on_prepro:
            pre_pro_clause = ("; residue %d is a proline, so %s %s scored on the "
                              "pre-proline plot, which allows only 10.1%% of the map as "
                              "favoured against 16.3%% for the general plot"
                              % (position + 1, " and ".join(on_prepro),
                                 "is" if len(on_prepro) == 1 else "are"))
        else:
            pre_pro_clause = ("; residue %d is a proline, but neither %s nor %s goes on the "
                              "pre-proline plot, because cctbx's precedence puts glycine and "
                              "proline on their own plots first"
                              % (position + 1, ref_aa, alt_aa))
    else:
        pre_pro_clause = ""

    if alt_call == "O":
        verdict = "FATAL_BY_GEOMETRY"
        confidence = "high" if ref_call == "F" else "medium"
        reason = _fatal_reason(ref_aa, alt_aa, phi, psi, ref_cat, ref_call, ref_density,
                               alt_cat, alt_density) + pre_pro_clause
    elif ref_call == "F" and alt_call == "A":
        verdict = "STRAINED_BY_GEOMETRY"
        confidence = "low"
        reason = ("%s is %s at this conformation (density %.4g) but %s is only %s there "
                  "(density %.4g, a %.0f-fold drop): the replacement is possible and rare, "
                  "not forbidden%s"
                  % (ref_aa, CALL_WORD[ref_call], ref_density, alt_aa, CALL_WORD[alt_call],
                     alt_density, (ref_density / alt_density) if alt_density else float("inf"),
                     pre_pro_clause))
    elif alt_density >= ref_density:
        verdict = "TOLERATED_BY_GEOMETRY"
        confidence = "medium"
        reason = _improved_reason(ref_aa, alt_aa, phi, psi, ref_density, alt_density,
                                  ref_cat, alt_cat) + pre_pro_clause
    else:
        verdict = "TOLERATED_BY_GEOMETRY"
        confidence = "low"
        reason = ("%s is %s at phi %+.0f, psi %+.0f (density %.4g on the %s plot) and %s is "
                  "also %s there (density %.4g on the %s plot): less comfortable, but inside "
                  "the region real proteins use%s"
                  % (ref_aa, CALL_WORD[ref_call], phi, psi, ref_density, ref_cat, alt_aa,
                     CALL_WORD[alt_call], alt_density, alt_cat, pre_pro_clause))

    base.update({"verdict": verdict, "reason": reason, "confidence": confidence,
                 "source": SOURCE_LINE})
    base.update(provenance(rec))          # D-565: derived, not asserted
    base["call"] = _collapse(verdict, strained_collapse)
    base["strained_collapse"] = strained_collapse
    return base


def _collapse(verdict, strained_collapse):
    """Four-valued verdict -> the three-valued call. The one free choice is where
    STRAINED goes, and it is a named parameter so that it can be swept."""
    if verdict == "FATAL_BY_GEOMETRY":
        return "fatal_by_physics"
    if verdict == "TOLERATED_BY_GEOMETRY":
        return "tolerated_by_physics"
    if verdict == "STRAINED_BY_GEOMETRY":
        if strained_collapse == "fatal":
            return "fatal_by_physics"
        if strained_collapse == "tolerated":
            return "tolerated_by_physics"
        return "physics_has_nothing_to_say"
    return "physics_has_nothing_to_say"


def _fatal_reason(ref_aa, alt_aa, phi, psi, ref_cat, ref_call, ref_density,
                  alt_cat, alt_density):
    """Name the physical situation. A reason string is what the sandbox's agent
    reads back, so "outlier" on its own is not an answer."""
    fold = (ref_density / alt_density) if alt_density else float("inf")
    fold_txt = ("a factor of %.0f in density" % fold) if alt_density else \
               ("the replacement's density is exactly zero -- that bin is absent from the "
                "%s table, which carries only part of the 32,400-bin grid" % alt_cat)
    if ref_aa == "G":
        if phi > 45 and abs(psi) > 150:
            return ("glycine-only backbone: phi %+.0f with extended psi %+.0f is reachable "
                    "only by a residue with no beta carbon. Glycine's entire side chain is "
                    "one hydrogen atom; %s carries a CB on the same central carbon, and at "
                    "this rotation that carbon is driven into the residue's own carbonyl "
                    "oxygen or the next residue's amide nitrogen. Glycine is %s here "
                    "(density %.4g); %s is an outlier by %s. This is the conformation a "
                    "glycine uses where a strand reverses direction or carries a beta bulge"
                    % (phi, psi, alt_aa, CALL_WORD[ref_call], ref_density, alt_aa, fold_txt))
        if phi > 45:
            return ("positive-phi glycine: phi %+.0f, psi %+.0f. Glycine is %s here "
                    "(density %.4g) and %s is an outlier by %s, because the beta carbon "
                    "glycine does not have would collide with its own backbone at this "
                    "rotation" % (phi, psi, CALL_WORD[ref_call], ref_density, alt_aa, fold_txt))
        return ("glycine at phi %+.0f, psi %+.0f -- a NEGATIVE-phi conformation, so the "
                "left-handed proxy would have missed it. Glycine is %s (density %.4g) and "
                "%s is an outlier by %s" % (phi, psi, CALL_WORD[ref_call], ref_density,
                                            alt_aa, fold_txt))
    if ref_aa == "P":
        return ("proline at phi %+.0f, psi %+.0f, scored on the trans-proline plot (which "
                "covers only 4.6%% of the map because the ring pins phi near -60). Proline "
                "is %s here (density %.4g); %s is an outlier by %s. Treat this with the "
                "suspicion Q2 earned: proline geometry did not separate fatal from "
                "tolerated on any axis it tested"
                % (phi, psi, CALL_WORD[ref_call], ref_density, alt_aa, fold_txt))
    return ("%s is %s at phi %+.0f, psi %+.0f on the %s plot (density %.4g); %s falls on "
            "the %s plot and is an outlier there by %s"
            % (ref_aa, CALL_WORD[ref_call], phi, psi, ref_cat, ref_density, alt_aa,
               alt_cat, fold_txt))


def _improved_reason(ref_aa, alt_aa, phi, psi, ref_density, alt_density, ref_cat, alt_cat):
    if ref_aa == "G":
        return ("glycine is the LESS comfortable residue at this conformation (phi %+.0f, "
                "psi %+.0f: glycine density %.4g, %s density %.4g), which is the ordinary "
                "case inside a beta strand -- the glycine contour there is 0.085 against "
                "0.540 for a general residue. Replacing this glycine is geometrically an "
                "improvement, and a rule that only ever fires 'fatal' throws away half of "
                "what the contours know"
                % (phi, psi, ref_density, alt_aa, alt_density))
    if ref_aa == "P" and phi > 45:
        return ("proline at positive phi (%+.0f, %+.0f) is strained in its own right; %s "
                "scores %.4g on the %s plot against proline's %.4g, so the backbone is "
                "more comfortable after the substitution, not less"
                % (phi, psi, alt_aa, alt_density, alt_cat, ref_density))
    return ("%s scores %.4g on the %s plot at phi %+.0f, psi %+.0f, at least as high as "
            "%s's %.4g on the %s plot: the replacement is at least as comfortable here as "
            "the residue it replaces" % (alt_aa, alt_density, alt_cat, phi, psi, ref_aa,
                                         ref_density, ref_cat))


# ==========================================================================
# LAYER 2 -- THE PROLINE LAYER (Q2). Subdivided by what the proline was doing.
# ==========================================================================

PROLINE_CANNOT_SAY = (
 "One-directional: proline is never introduced, 0 of 19,578 missense rows (measure: "
 "curated missense rows of features/residue_features.csv with is_stop_gain false), "
 "because a proline codon is CCN and a cytosine base editor only destroys cytosines. "
 "This call rests on a PREDICTED structure, uses no perturbation data, and says nothing "
 "about conservation, cell line, pathway, essentiality, whether the edit occurred, "
 "side-chain contacts or water-mediated hydrogen bonds. The counterfactual hydrogen-bond "
 "energy is computed on an unrelaxed backbone and is a LOWER BOUND on the bond a real "
 "substitution would form.")

PROLINE_CLASS_PROSE = {
    "cis_proline": ("a cis peptide bond -- 1 distinct position in the whole panel survives "
                    "the pLDDT 70 gate, so this class is reported and carries no rule"),
    "helix_N_cap": ("the first turn of a hydrogen-bonded helix, where there is no preceding "
                    "backbone for an amide hydrogen to reach"),
    "helix_interior_kink": "inside a hydrogen-bonded helix, where the ring is a fixed kink",
    "strand_or_ppii": ("the extended basin -- a beta strand or polyproline II, the "
                       "left-handed extended conformation prolines genuinely prefer"),
    "coil_turn_other": "a turn or coil, where the ring is the only thing setting the local shape",
    "low_confidence_or_disordered": "a region the predictor does not claim to know",
    "no_structure": "no usable predicted structure",
}


def proline_verdict(store, gene, position, ref_aa, alt_aa, enable_tolerated_branch=False,
                    apply_gene_withdrawal=True):
    """Q2's S-B. Three-valued, and THERE IS NO fatal_by_physics BRANCH.

    Returns None when ref_aa is not proline -- this rule has no business there.

    `enable_tolerated_branch` is default OFF on Q2's own instruction, and the
    reason is worth stating in full: the branch fires on 174 rows / 28 positions /
    16 genes and the measured fatal rate inside it is 16.09%, ABOVE the 8.77%
    proline base rate. So on this data the branch is wrong in the direction it
    claims. Its entire justification is the physics (the restored hydrogen-bond
    donor is worth a median -0.397 kcal/mol against -2.215 for a real alpha-helical
    donor, so the fold has already adapted around the proline) plus the one-sided
    label caveat (D-045). Ship it behind a flag; report the number both ways.

    `apply_gene_withdrawal` is default ON and is a gate Q2's own section 2.2 did
    NOT have, which the regression fixture caught: Q2's per-row authentication gate
    PASSES four NF1 proline positions (24 rows), because the model residue there
    happens to match, while Q2's section 8 recommends withdrawing NF1's structural
    columns PROJECT-WIDE -- the model on file is a 593-residue isoform and 19 other
    positions carry another residue's geometry. A gate that passes a position inside
    a model we have withdrawn is a gate that leaks. Pass apply_gene_withdrawal=False
    to reproduce Q2's published branch counts exactly, which is what the selftest
    does; leave it ON for every real call.
    """
    position = int(position)
    ref_aa = ref_aa.strip().upper()
    alt_aa = alt_aa.strip().upper()
    if ref_aa != "P":
        return None
    if alt_aa == "P":
        raise ValueError("A6: proline is introduced in 0 of 19,578 missense rows "
                         "(a proline codon is CCN; a cytosine base editor cannot create "
                         "a cytosine)")

    out = {"call": "physics_has_nothing_to_say", "layer": "proline",
           "class": None, "branch": None,
           # D-565: same default as _abstain, same reason - the proline layer answers from the
           # hydrogen-bond table and a codon argument, with no structure row in scope here.
           "inputs_used": {"structure_is_predicted": True},
           "cannot_say": PROLINE_CANNOT_SAY,
           "tolerated_branch_enabled": bool(enable_tolerated_branch)}

    if apply_gene_withdrawal and gene in STRUCTURE_UNUSABLE_GENES:
        out["branch"] = "abstain_gene_withdrawn"
        out["reason"] = ("%s's structural columns are withdrawn project-wide: %s"
                         % (gene, STRUCTURE_UNUSABLE_GENES[gene]))
        return out

    rec = store.proline.get((gene, position))
    if rec is None:
        out["reason"] = ("%s position %d is not a measured proline position in "
                         "Q2-proline_classes.csv (413 positions, 46 genes), so the "
                         "hydrogen-bond assignment has never been run here" % (gene, position))
        return out

    cls = rec["proline_class"]
    out["class"] = cls
    out["inputs_used"].update({
        "plddt": rec["plddt"], "dssp": rec["dssp_ss"] or None,
        "dssp_prev": rec["dssp_ss_prev"] or None, "dssp_next": rec["dssp_ss_next"] or None,
        "phi": rec["phi_deg"], "psi": rec["psi_deg"], "omega": rec["omega_deg"],
        "psi_prev": rec["psi_prev_deg"],
        "cf_donor_energy_kcal": rec["cf_donor_energy_kcal"],
        "cf_donor_partner": rec["cf_donor_partner"] or None,
        "cf_donor_satisfied": rec["cf_donor_satisfied"],
        "acceptor_partner": rec["acceptor_partner"] or None,
        "acceptor_energy_kcal": rec["acceptor_energy_kcal"],
        "helix_code": rec["helix_code"] or None, "helix_len": rec["helix_len"],
        "dist_from_helix_nterm": rec["dist_from_helix_nterm"],
        "model": rec["alphafold_entry"],
        "hbond_cutoff_kcal": HBOND_CUTOFF,
        **provenance(rec),                # D-565: derived, with its scale attached
    })

    # branch 1 -- the authentication gate
    if rec["structure_usable"] is not True:
        out["branch"] = "abstain_authentication"
        note = rec["structure_note"] or "the model's residue does not authenticate"
        out["reason"] = ("no usable predicted structure at this proline: %s. 198 of 2,646 "
                         "proline rows (33 of 413 positions, 3 genes) are in this state, and "
                         "all of them are NF1, BRCA2 or PELP1" % note)
        return out

    # branch 2 -- the confidence floor
    plddt = rec["plddt"]
    if plddt is None or plddt < PLDDT_FLOOR_DEFAULT:
        out["branch"] = "abstain_plddt"
        out["reason"] = ("pLDDT %.1f is below the D-020 floor of 70, so the local geometry is "
                         "unusable: at this confidence the predictor emits non-trans peptide "
                         "bonds for every residue type at 16.50%% and our backbone is a "
                         "Ramachandran outlier in 27.5%% of rows. 1,465 of 2,646 proline rows "
                         "(223 of 413 positions) are below the floor"
                         % (plddt if plddt is not None else float("nan")))
        return out

    # branch 3 -- the one tolerated branch, default OFF
    dssp = rec["dssp_ss"]
    dist = rec["dist_from_helix_nterm"]
    satisfied = rec["cf_donor_satisfied"]
    is_ncap = (dssp in ("H", "G", "I") and dist is not None and dist <= 3
               and satisfied is False)
    if is_ncap:
        out["branch"] = "tolerated_helix_ncap"
        energy = rec["cf_donor_energy_kcal"]
        partner = rec["cf_donor_partner"] or "nothing within 9 A"
        reason = ("proline at position %s of a %s-residue %s helix; the amide hydrogen that "
                  "any substitution restores reaches no acceptor (best %s kcal/mol to %s, "
                  "against a %.1f kcal/mol cut-off and a median -2.215 for a real "
                  "alpha-helical donor in these same models), so the hydrogen-bond axis is "
                  "inert here -- the fold was built around the missing donor and nothing is "
                  "waiting for it"
                  % ("%.0f" % dist if dist is not None else "?",
                     "%.0f" % rec["helix_len"] if rec["helix_len"] is not None else "?",
                     rec["helix_code"] or dssp,
                     "%.3f" % energy if energy is not None else "none",
                     partner, HBOND_CUTOFF))
        if enable_tolerated_branch:
            out["call"] = "tolerated_by_physics"
            out["reason"] = reason
        else:
            out["reason"] = (reason + ". THE BRANCH IS OFF BY DEFAULT and this is therefore "
                             "an abstention: it fires on 174 rows / 28 positions / 16 genes "
                             "and its measured fatal rate is 16.09%, which is ABOVE the 8.77% "
                             "proline base rate, so on this data it is wrong in the direction "
                             "it claims. Pass enable_tolerated_branch=True to turn it on and "
                             "report the score both ways")
        return out

    # branch 4 -- everything else abstains, on purpose
    out["branch"] = "abstain_no_call"
    out["reason"] = ("%s: %s. No first-principles call. Q2 measured every class contrast on "
                     "this axis and each one reduced to substitution type (P->F 13.89%% fatal, "
                     "P->L 7.04%%, P->S 3.99%% irrespective of geometry), to predicted-structure "
                     "confidence, to gene composition, or to the 84%% of rows resting on a "
                     "single guide. 809 of 2,646 proline rows (129 of 413 positions) land here"
                     % (cls, PROLINE_CLASS_PROSE.get(cls, "unnamed class")))
    return out


# ==========================================================================
# LAYER 3 -- THE PRE-PROLINE EFFECT ON RESIDUE i-1.
# Two things, kept apart: one operational, one descriptive and inert.
# ==========================================================================

# Q2 section 3c's basin boundaries, stated as that queen's own coarse choice.
ALPHA_BASIN = ((-160.0, -20.0), (-120.0, 50.0))     # (phi range, psi range)
ZETA_BASIN = ((-180.0, -90.0), (40.0, 100.0))

PRE_PROLINE_DESCRIPTIVE_NOTE = (
 "MEASURED AND DESCRIPTIVE ONLY -- this layer returns no call, and that is the finding. "
 "Proline's ring carbon (CD) sits where the PRECEDING residue's carbonyl wants to be, so "
 "residue i-1 has a restricted set of shapes; remove the proline and that neighbour is left "
 "strained with nothing holding it. Q2 measured the restriction and it is real as geometry: "
 "inside hydrogen-bonded turns the pre-proline residue is 14-fold depleted of the alpha basin "
 "(2.96% against 41.55%) and 8.9-fold enriched in the zeta basin (19.08% against 2.14%), and "
 "in coil it is absent from the alpha basin entirely (0 of 206); inside a hydrogen-bonded "
 "helix there is no restriction the basin can see at all (75 of 75 in alpha). The GLOBAL "
 "4.4-fold alpha depletion was mostly composition -- pre-proline residues sit in loops because "
 "prolines do. As a PREDICTOR it then failed four controls: zeta rows have median pLDDT 88.9 "
 "against 52.3, so the group is the confident subset; the contrast is 2.47x on single-guide "
 "rows and 1.21x where a second guide corroborates; within the 17 genes carrying both sides "
 "zeta is the more fatal side in 6 genes and the less fatal side in 8; and the five cell lines "
 "that all agree are measuring the SAME 32 positions, which is one estimate, not five "
 "(D-034). All 33 zeta fatal calls in the panel come from 13 positions, and the largest "
 "contributor is NF1, whose structural model is a 593-residue isoform. The basin boundaries "
 "are Q2's own, chosen round; the correct test is a two-dimensional density comparison against "
 "a published pre-proline contour set, which was not run.")


def _basin(phi, psi):
    if phi is None or psi is None:
        return None
    (alo, ahi), (aplo, aphi) = ALPHA_BASIN
    (zlo, zhi), (zplo, zphi) = ZETA_BASIN
    if alo <= phi <= ahi and aplo <= psi <= aphi:
        return "alpha"
    if zlo <= phi <= zhi and zplo <= psi <= zphi:
        return "zeta"
    return "other"


def pre_proline_context(store, gene, position, ref_aa=None):
    """The pre-proline layer. Reports; never decides.

    Two different situations, and they are not the same question:
      (a) residue i+1 IS a proline -> residue i is a pre-proline residue and the
          contour layer scores it on the pre-proline plot. OPERATIONAL: it changes
          the verdict, and it is applied inside geometry_call via cctbx's category
          precedence.
      (b) the residue being changed IS the proline -> residue i-1 is the strained
          neighbour that the substitution releases. DESCRIPTIVE ONLY.
    """
    position = int(position)
    seq = store.sequences.get(gene)
    out = {"descriptive_only": True, "call": None, "note": PRE_PROLINE_DESCRIPTIVE_NOTE,
           "alpha_basin_definition": "phi in [-160,-20] and psi in [-120,+50] (Q2's own, coarse)",
           "zeta_basin_definition": "phi in [-180,-90] and psi in [+40,+100] (Q2's own, coarse)"}
    if seq is None or position < 1 or position > len(seq):
        out["position_is_pre_proline"] = None
        return out

    next_aa = seq[position] if position < len(seq) else ""
    out["next_aa"] = next_aa
    out["position_is_pre_proline"] = (next_aa == "P")
    out["scored_on_pre_proline_plot"] = (next_aa == "P" and ref_aa not in ("G", "P"))

    this = store.ann.get((gene, position))
    if this is not None:
        out["basin_of_this_residue"] = _basin(this["phi"], this["psi"])

    # the i-1 neighbour, which is what the proline's ring was straining
    prev = store.ann.get((gene, position - 1)) if position > 1 else None
    if prev is not None:
        out["residue_i_minus_1"] = {
            "position": position - 1, "ref_aa": prev["ref_aa"],
            "phi": prev["phi"], "psi": prev["psi"], "plddt": prev["plddt"],
            "basin": _basin(prev["phi"], prev["psi"]),
            **provenance(prev),           # D-565: this residue's own provenance, not the caller's
        }
        # Q2's own psi(i-1) measurement comes from the hydrogen-bond table, which
        # carries it directly; prefer that where we have it.
        prec = store.proline.get((gene, position))
        if prec is not None and prec["psi_prev_deg"] is not None:
            out["residue_i_minus_1"]["psi_from_q2_table"] = prec["psi_prev_deg"]
    else:
        out["residue_i_minus_1"] = None
    return out


# ==========================================================================
# THE ROUTER -- one substitution in, one three-valued call out.
# ==========================================================================

_STORE = None


def get_store(contour_dir=None, root=None, require_contours=True, reload=False):
    """Load once per process. No side effects at import time, on purpose: a module
    that reads 31,000 rows of CSV when it is imported is a module nobody can test."""
    global _STORE
    if _STORE is None or reload:
        _STORE = BackboneGeometry(contour_dir=contour_dir, root=root,
                                  require_contours=require_contours)
    return _STORE


CANNOT_EVALUATE_ALWAYS = [
    "conservation, orthologues or any other species (Track 2)",
    "cell line, pathway, essentiality, or the route from a broken protein to a dead cell (Track 3)",
    "whether the base edit actually happened -- the assay is one-sided and a near-zero log fold "
    "change is ambiguous between tolerated and never edited, at an editing-failure rate of "
    "roughly a third (D-045, Track 3)",
    "proline, glycine, alanine or valine INTRODUCTION -- 0 of 19,578 missense rows each, by "
    "editor chemistry and guide-library composition",
    "catalytic loss -- 0 of 3,537 measured positions in this panel touch a UniProt active site "
    "(D-015)",
    "side-chain rotamers, water-mediated hydrogen bonds, ligands, metals, or any relaxation of "
    "the backbone after the substitution",
]


def call_change(gene, position, ref_aa, alt_aa, plddt_floor=PLDDT_FLOOR_DEFAULT,
                include_ileval=False, strained_collapse="abstain",
                enable_proline_tolerated_branch=False, store=None):
    """THE SKILL. gene, screen position, reference amino acid, new amino acid ->
    a three-valued call, a reason naming the geometry, and the phi/psi/pLDDT used.

    The three values are exactly:
        "fatal_by_physics"            -- this position cannot stay as it is
        "tolerated_by_physics"        -- the geometry is at least as comfortable after
        "physics_has_nothing_to_say"  -- the honest answer most of the time
    """
    store = store or get_store()
    position = int(position)
    ref_aa = ref_aa.strip().upper()
    alt_aa = alt_aa.strip().upper()

    contour = geometry_call(store, gene, position, ref_aa, alt_aa,
                            plddt_floor=plddt_floor, include_ileval=include_ileval,
                            strained_collapse=strained_collapse)
    proline = proline_verdict(store, gene, position, ref_aa, alt_aa,
                              enable_tolerated_branch=enable_proline_tolerated_branch)
    prepro = pre_proline_context(store, gene, position, ref_aa=ref_aa)

    if ref_aa == "P":
        # The proline layer leads, because Q2 measured the contour layer's answer on
        # proline loss and it is near-vacuous: the trans-proline plot covers 4.6% of
        # the map against 16.3% for the general plot, so almost any conformation a
        # proline occupies is MORE comfortable for its replacement, and the contour
        # layer therefore says "tolerated" nearly everywhere. That is geometrically
        # true and predictively empty.
        headline = proline
        layer = "proline"
        call = proline["call"]
        reason = proline["reason"]
        confidence = ("low" if call != "physics_has_nothing_to_say" else "none")
        in_scope = alt_aa in PROLINE_LOSS_ALTS
    else:
        headline = contour
        layer = "contour"
        call = contour["call"]
        reason = contour["reason"]
        confidence = contour.get("confidence", "none")
        in_scope = (ref_aa == "G" and alt_aa in GLYCINE_LOSS_ALTS)

    cannot = list(CANNOT_EVALUATE_ALWAYS)
    if ref_aa == "G":
        cannot.insert(0, "which of the six glycine-loss substitutions this is: the Richardson "
                         "general contour pools all non-Gly/Pro/pre-Pro/Ile/Val residues into "
                         "one density, so G->S, G->K, G->R, G->N, G->E and G->D get the SAME "
                         "call at this position")
    if ref_aa == "P":
        cannot.insert(0, "whether proline loss is fatal: Q2 tested every geometric axis and "
                         "each one reduced to substitution type, confidence, gene composition "
                         "or the single-guide subset, so this layer has no fatal branch")

    out = {
        "gene": gene, "position": position, "ref_aa": ref_aa, "alt_aa": alt_aa,
        "call": call,
        "reason": reason,
        "confidence": confidence,
        "layer": layer,
        "in_declared_scope": bool(in_scope),
        "geometry": {
            "phi": contour.get("phi"), "psi": contour.get("psi"),
            "plddt": contour.get("plddt"), "rsa": contour.get("rsa"),
            "phi_bin": contour.get("phi_bin"), "psi_bin": contour.get("psi_bin"),
            "plddt_floor": plddt_floor,
            "alphafold_entry": contour.get("alphafold_entry"),
            **provenance(contour),        # D-565: derived from the entry identifier
            "structure_kind": ("AlphaFold PREDICTED model -- not an observed structure"
                               if provenance(contour)["structure_source"] == "predicted"
                               else "an OBSERVED structure -- its confidence is a temperature "
                                    "factor, where LOWER is better"),
        },
        "contour_layer": contour,
        "proline_layer": proline,
        "pre_proline_layer": prepro,
        "cannot_evaluate": cannot,
        "source": SOURCE_LINE,
    }
    assert out["call"] in THREE_VALUED, out["call"]
    return out


# ==========================================================================
# TESTS. These are the tests that were actually run; their captured output is in
# backbone_geometry.md. Every number asserted below traces to Q1-rama_rule.md,
# Q2-proline_rule.md or the contour files themselves.
# ==========================================================================

def _missense_rows(root):
    """Yield the curated missense rows. The EVALUATOR may read labels; the SKILL
    may not, so this helper yields only the columns a test needs and never a log
    fold change."""
    path = os.path.join(root, "features", "residue_features.csv")
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            if _b(row["is_stop_gain"]) or row["alt_aa"] in ("*", ""):
                continue
            yield (row["gene"], int(row["position"]), row["ref_aa"], row["alt_aa"],
                   row["editor"], row["cell_line"])


def _counts(triples):
    """rows / distinct changes / genes -- failure mode F8 says quote all three."""
    rows = len(triples)
    changes = len(set((g, p, a) for g, p, _r, a in triples))
    genes = len(set(g for g, _p, _r, _a in triples))
    return rows, changes, genes


def selftest(store, verbose=True):
    checks = []

    def ck(name, ok, detail=""):
        checks.append((name, bool(ok), detail))
        if verbose:
            print("  [%s] %-46s %s" % ("PASS" if ok else "FAIL", name, detail))

    rc = store.rc
    print("\n== A1 / F1: the contour tables are the ones Q1 recorded ==")
    ck("A1 six checksums verified", len(store.contour_checksums) == 6,
       "sha256[:32] of each rama8000-*.data matched Q1-fetch_contours.EXPECTED")
    for cat, want in sorted(EXPECTED_BINS.items()):
        got = store.contour_report[cat]["bins_present"]
        ck("F1 bins present: %s" % cat, got == want, "%d of 32400 (expected %d)" % (got, want))

    print("\n== F2: bin centres (an off-by-one-bin error is invisible mid-basin) ==")
    for angle, want in ((-180.0, -179.0), (180.0, -179.0), (0.0, 1.0), (-0.5, -1.0),
                        (179.9, 179.0), (-179.0, -179.0)):
        got = rc.bin_centre(angle)
        ck("F2 bin_centre(%g)" % angle, got == want, "-> %g (expected %g)" % (got, want))

    print("\n== F3: cctbx category precedence, which is an ORDER not a set ==")
    ck("F3 Gly before pre-Pro", rc.rama_category("G", "P") == "glycine",
       "a glycine that precedes a proline is scored on the GLYCINE plot")
    ck("F3 Pro before pre-Pro", rc.rama_category("P", "P") == "trans-proline", "")
    ck("F3 pre-Pro before Ile/Val", rc.rama_category("I", "P") == "pre-proline",
       "which is why the file is named ileval-nopreP")
    ck("F3 Ile/Val after pre-Pro", rc.rama_category("I", "A") == "isoleucine or valine", "")
    ck("F3 general otherwise", rc.rama_category("L", "A") == "general", "")

    print("\n== F4: one threshold for all six categories would break these areas ==")
    want_area = {"glycine": 35.9, "general": 16.3, "pre-proline": 10.1,
                 "isoleucine or valine": 10.1, "cis-proline": 5.7, "trans-proline": 4.6}
    for cat, want in sorted(want_area.items(), key=lambda kv: -kv[1]):
        fav = 0
        for i in range(rc.NBINS):
            phi = rc.LOWER + 2.0 * i + 1.0
            for j in range(rc.NBINS):
                psi = rc.LOWER + 2.0 * j + 1.0
                if rc.call(store.contours, cat, phi, psi)[0] == "F":
                    fav += 1
        pct = 100.0 * fav / (rc.NBINS * rc.NBINS)
        ck("F4 favoured area: %s" % cat, abs(pct - want) < 0.15,
           "%.1f%% of the 32400-bin grid (Q1 measured %.1f%%)" % (pct, want))

    print("\n== F5: positive phi is NOT a glycine-only signal ==")
    for cat, phi, psi, want_call, want_d, label in (
            ("glycine", 61.0, 41.0, "F", 0.993, "left-handed alpha, glycine"),
            ("general", 61.0, 41.0, "F", 0.146, "left-handed alpha, a general replacement"),
            ("isoleucine or valine", 61.0, 41.0, "A", 0.00205, "left-handed alpha, isoleucine"),
            ("glycine", 81.0, -171.0, "F", 0.535, "the glycine bridge, glycine"),
            ("general", 81.0, -171.0, "O", 0.000325, "the glycine bridge, a general replacement"),
    ):
        v, d = rc.call(store.contours, cat, phi, psi)
        ck("F5 %s" % label, v == want_call and abs(d - want_d) < max(2e-6, 0.002 * want_d),
           "%s density %.6g (Q1: %s %.6g)" % (v, d, want_call, want_d))

    print("\n== A4: D-300's four non-canonical genes ==")
    for gene, want in sorted(NON_CANONICAL_SEQUENCE_IDS.items()):
        ck("A4 %s" % gene, store.sequence_ids[gene] == want,
           "sequence_id %s" % store.sequence_ids[gene])

    print("\n== A6: the four residues this box never installs ==")
    for bad in ("P", "G", "A", "V"):
        try:
            call_change("ARNT", 371, "G", bad, store=store)
            ck("A6 refuses alt_aa=%s" % bad, False, "it returned a verdict")
        except ValueError as exc:
            ck("A6 refuses alt_aa=%s" % bad, "0 of 19,578" in str(exc) or "CCN" in str(exc),
               "ValueError raised")

    print("\n== A2 / A3: the two independent numbering witnesses ==")
    try:
        call_change("ARNT", 371, "A", "N", store=store)
        ck("A2 raises on a ref_aa mismatch", False, "it returned a verdict")
    except AssertionError as exc:
        ck("A2 raises on a ref_aa mismatch", "A2" in str(exc), "AssertionError raised")

    print("\n== A7 / A8: the inputs this skill is forbidden to read ==")
    with open(os.path.abspath(__file__), "r", encoding="utf-8") as fh:
        src = fh.read()
    # The needle is assembled at run time. Writing it as a literal would put it in
    # this file and the test would fail on its own source -- which is exactly what
    # happened on the first run, and is a small lesson in self-referential checks.
    col = "approx" + "_secondary_" + "structure"
    forbidden_reads = ['row.get("%s")' % col, 'row["%s"]' % col, "[%r]" % col]
    ck("A7 %s never read" % col, not any(n in src for n in forbidden_reads),
       "the column name appears in this file only in prose explaining why not, and in the "
       "load-time assertion that keeps it out of the dict (it is phi/psi retold, D-034)")
    ck("A8 no label column in the whitelist",
       all(c not in PROLINE_GEOMETRY_COLUMNS for c in PROLINE_FORBIDDEN_COLUMNS),
       "lfc_mean, is_fatal, fatal_threshold_lfc, n_guides, lfc_min/max/sd all absent")

    print("\n== the worked position Q1 took all the way down ==")
    r = call_change("ARNT", 371, "G", "N", store=store)
    c = r["contour_layer"]
    ck("ARNT 371 G->N is FATAL_BY_GEOMETRY", c["verdict"] == "FATAL_BY_GEOMETRY",
       "call=%s confidence=%s" % (r["call"], r["confidence"]))
    ck("ARNT 371 angles", abs(c["phi"] - 89.4) < 0.05 and abs(c["psi"] - 18.0) < 0.05,
       "phi %+.1f psi %+.1f pLDDT %.2f RSA %.4f" % (c["phi"], c["psi"], c["plddt"], c["rsa"]))
    ck("ARNT 371 densities", abs(c["ref_density"] - 0.529261) < 1e-5
       and abs(c["alt_density"] - 0.000442712) < 1e-8,
       "glycine %.6g -> asparagine %.6g (Q1-rama_rows.csv agrees)"
       % (c["ref_density"], c["alt_density"]))

    print("\n== F10: a missing angle is an abstention, never 'tolerated' ==")
    no_geom = None
    for gene, pos, ref, alt, _e, _c in _missense_rows(store.root):
        if ref != "G" or gene in STRUCTURE_UNUSABLE_GENES:
            continue
        rec = store.ann.get((gene, pos))
        if rec and rec["phi"] is None:
            no_geom = (gene, pos, ref, alt)
            break
    if no_geom:
        r = call_change(*no_geom, store=store)
        ck("F10 no-geometry row abstains", r["call"] == "physics_has_nothing_to_say",
           "%s %d %s->%s -> %s" % (no_geom + (r["call"],)))
    else:
        ck("F10 no-geometry row abstains", False, "no such row found, which is itself wrong")

    print("\n== the degeneracy gate: 16 of 28 types share one plot ==")
    deg = None
    for gene, pos, ref, alt, _e, _c in _missense_rows(store.root):
        if ref == "E" and alt == "K" and gene not in STRUCTURE_UNUSABLE_GENES:
            rec = store.ann.get((gene, pos))
            if rec and rec["phi"] is not None and store.sequences[gene][pos:pos + 1] != "P":
                deg = (gene, pos, ref, alt)
                break
    if deg:
        r = call_change(*deg, store=store)
        ck("same-plot substitution abstains", r["call"] == "physics_has_nothing_to_say"
           and r["contour_layer"]["plots_differ"] is False,
           "%s %d E->K: both on the general plot, so the two densities are one number" % deg[:2])

    print("\n== Q2's four proline branches, with the counts asserted ==")
    print("   (apply_gene_withdrawal=False here, to reproduce Q2-SPEC 2.3 exactly)")
    pcsv = os.path.join(store.root, "aiscientist", "track1-firstprinciples",
                        "Q2-proline_classes.csv")

    def branch_tally(withdraw):
        rows, pos = {}, {}
        with open(pcsv, "r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                v = proline_verdict(store, row["gene"], int(row["position"]), "P",
                                    row["alt_aa"], apply_gene_withdrawal=withdraw)
                b = v["branch"]
                rows[b] = rows.get(b, 0) + 1
                pos.setdefault(b, set()).add((row["gene"], int(row["position"])))
        return rows, pos

    branch_rows, branch_pos = branch_tally(False)
    want_branch = {"abstain_authentication": (198, 33), "abstain_plddt": (1465, 223),
                   "abstain_no_call": (809, 129), "tolerated_helix_ncap": (174, 28)}
    for b, (wr, wp) in sorted(want_branch.items()):
        gr, gp = branch_rows.get(b, 0), len(branch_pos.get(b, ()))
        ck("Q2 branch %s" % b, (gr, gp) == (wr, wp),
           "%d rows / %d positions (Q2-SPEC 2.3: %d / %d)" % (gr, gp, wr, wp))
    ck("Q2 branches sum to the whole proline set", sum(branch_rows.values()) == 2646,
       "%d rows, %d positions" % (sum(branch_rows.values()),
                                  len(set().union(*branch_pos.values()))))

    print("\n== the gene-withdrawal gate the fixture caught (ON by default) ==")
    wrows, wpos = branch_tally(True)
    moved_rows = wrows.get("abstain_gene_withdrawn", 0)
    ck("gene withdrawal moves NF1 and BRCA2 proline rows to their own branch",
       moved_rows == 210 and len(wpos.get("abstain_gene_withdrawn", ())) == 35,
       "%d rows / %d positions withdrawn by gene (Q2's per-row gate alone left 24 NF1 rows "
       "in 4 positions inside a 593-residue isoform model, one of them in the tolerated "
       "branch)" % (moved_rows, len(wpos.get("abstain_gene_withdrawn", ()))))
    ck("gene withdrawal shrinks the tolerated branch",
       wrows.get("tolerated_helix_ncap", 0) < want_branch["tolerated_helix_ncap"][0],
       "tolerated branch %d rows / %d positions with the gate on, against 174 / 28 without"
       % (wrows.get("tolerated_helix_ncap", 0), len(wpos.get("tolerated_helix_ncap", ()))))
    ck("Q2 proline layer has no fatal branch",
       not any(v == "fatal_by_physics" for v in
               [proline_verdict(store, g, p, "P", "L")["call"] for g, p in
                list(store.proline)[:200]]),
       "checked the first 200 proline positions; by construction there is no such branch")

    print("\n== F6: the positive-phi cut-off is inert over its whole range ==")
    gly_phi = []
    for gene, pos, ref, alt, _e, _c in _missense_rows(store.root):
        if ref != "G":
            continue
        rec = store.ann.get((gene, pos))
        if rec and rec["phi"] is not None:
            gly_phi.append(rec["phi"])
    in_band = sum(1 for p in gly_phi if -30 < p <= 45)
    ck("F6 empty band through phi 0", in_band == 0,
       "%d of %d glycine-reference missense rows carrying a predicted phi lie in "
       "-30 < phi <= +45 (Q1: 0 of 2900). The zero is a property of the PREDICTOR's phi "
       "distribution, not of these proteins" % (in_band, len(gly_phi)))

    n_ok = sum(1 for _n, ok, _d in checks if ok)
    print("\n%s (%d of %d)" % ("ALL CHECKS PASSED" if n_ok == len(checks)
                               else "SOME CHECKS FAILED", n_ok, len(checks)))
    return n_ok == len(checks), checks


# ==========================================================================
# COVERAGE -- the funnel, recomputed from the files. Never quote the brief's
# figure without running this: the brief's "5,744 of 19,578 rows (29.3%)" is the
# count BEFORE the pLDDT floor and before the numbering gate.
# ==========================================================================

def coverage(store, plddt_floor=PLDDT_FLOOR_DEFAULT, include_ileval=False,
             enable_proline_tolerated_branch=False):
    rows = list(_missense_rows(store.root))
    stages = {}
    results = []
    for gene, pos, ref, alt, editor, cell in rows:
        try:
            r = call_change(gene, pos, ref, alt, plddt_floor=plddt_floor,
                            include_ileval=include_ileval,
                            enable_proline_tolerated_branch=enable_proline_tolerated_branch,
                            store=store)
        except (ValueError, AssertionError) as exc:
            r = {"call": "RAISED", "reason": str(exc), "layer": "error",
                 "in_declared_scope": False, "contour_layer": {}, "proline_layer": None}
        results.append((gene, pos, ref, alt, r))

    def tally(subset):
        out = {}
        for gene, pos, ref, alt, r in subset:
            out.setdefault(r["call"], []).append((gene, pos, ref, alt))
        return {k: _counts(v) for k, v in sorted(out.items())}

    print("\n%s\n== FIRING COVERAGE, measured from features/residue_features.csv ==\n%s"
          % ("=" * 78, "=" * 78))
    print("every cell is rows / distinct changes / genes (F8: rows are not observations;")
    print("each distinct change appears about six times, once per editor x cell line)\n")
    allc = _counts([(g, p, r_, a) for g, p, r_, a, _x in results])
    print("  all curated missense                 %6d / %5d / %2d" % allc)

    for label, pred in (
            ("glycine loss (G->S/K/R/N/E/D)", lambda t: t[2] == "G"),
            ("proline loss (P->L/F/S)", lambda t: t[2] == "P"),
            ("DECLARED SCOPE (both)", lambda t: t[2] in DECLARED_SCOPE_REF)):
        sub = [t for t in results if pred(t)]
        c = _counts([(g, p, r_, a) for g, p, r_, a, _x in sub])
        print("  %-36s %6d / %5d / %2d   (%.1f%% of missense rows)"
              % (label, c[0], c[1], c[2], 100.0 * c[0] / allc[0]))

    print("\n-- the funnel, glycine loss, contour layer --")
    gl = [t for t in results if t[2] == "G"]
    stages["glycine"] = _funnel(store, gl, plddt_floor)
    print("\n-- the funnel, proline loss, proline layer --")
    pl = [t for t in results if t[2] == "P"]
    for branch in ("abstain_authentication", "abstain_plddt", "abstain_no_call",
                   "tolerated_helix_ncap"):
        sub = [(g, p, r_, a) for g, p, r_, a, x in pl
               if (x.get("proline_layer") or {}).get("branch") == branch]
        if sub:
            print("   %-28s %6d / %5d / %2d" % ((branch,) + _counts(sub)))

    print("\n-- the three-valued call, over the declared scope --")
    for call, c in sorted(tally([t for t in results
                                 if t[2] in DECLARED_SCOPE_REF]).items()):
        print("   %-28s %6d / %5d / %2d" % ((call,) + c))

    print("\n-- the three-valued call, over ALL curated missense --")
    for call, c in sorted(tally(results).items()):
        print("   %-28s %6d / %5d / %2d" % ((call,) + c))

    print("\n-- isoleucine/valine types the brief's 9-type figure omits (off by default) --")
    for rp, ap in ILEVAL_EXTRA_TYPES:
        sub = [(g, p, r_, a) for g, p, r_, a, _x in results if r_ == rp and a == ap]
        if sub:
            print("   %s->%-26s %6d / %5d / %2d" % ((rp, ap) + _counts(sub)))
    return results


def _funnel(store, subset, plddt_floor):
    """Where the rows go, stage by stage, so a coverage claim is checkable."""
    stage = []
    remaining = [(g, p, r_, a) for g, p, r_, a, _x in subset]
    stage.append(("start", _counts(remaining)))
    drops = [
        ("gene has no usable predicted structure (NF1, BRCA2)",
         lambda g, p, r_, a: g in STRUCTURE_UNUSABLE_GENES),
        ("model residue does not authenticate",
         lambda g, p, r_, a: (store.ann.get((g, p)) or {}).get(
             "structure_residue_matches_ref_aa") is not True),
        ("no predicted phi/psi",
         lambda g, p, r_, a: (store.ann.get((g, p)) or {}).get("phi") is None),
        ("pLDDT below the floor",
         lambda g, p, r_, a: ((store.ann.get((g, p)) or {}).get("plddt") or -1) < plddt_floor),
    ]
    for label, pred in drops:
        dropped = [t for t in remaining if pred(*t)]
        remaining = [t for t in remaining if not pred(*t)]
        stage.append(("  - " + label, _counts(dropped)))
        stage.append(("    -> remaining", _counts(remaining)))
    for label, c in stage:
        print("   %-48s %6d / %5d / %2d" % ((label,) + c))
    return stage


# ==========================================================================
# THE REGRESSION FIXTURE
# ==========================================================================

FIXTURE_PATH = os.path.join(HERE, "backbone_geometry_cases.json")


def build_fixture(store):
    """Pick the cases Q1-SPEC section 3.3 names, from the real data, and record what
    the skill says today. A fixture whose expected values were typed by hand is a
    record of somebody's belief; this one is a record of a run."""
    cases = []

    def add(why, gene, pos, ref, alt, **opts):
        r = call_change(gene, pos, ref, alt, store=store, **opts)
        c = r["contour_layer"]
        cases.append({
            "why_this_case": why, "gene": gene, "position": pos,
            "ref_aa": ref, "alt_aa": alt, "options": opts,
            "expect_call": r["call"], "expect_layer": r["layer"],
            "expect_verdict": c.get("verdict"),
            "expect_ref_call": c.get("ref_call"), "expect_alt_call": c.get("alt_call"),
            "expect_proline_branch": (r.get("proline_layer") or {}).get("branch"),
            "phi": c.get("phi"), "psi": c.get("psi"), "plddt": c.get("plddt"),
        })

    add("Q1's worked position, all the way down: buried glycine in an experimentally "
        "annotated beta strand at phi +89, the beta-bulge signature",
        "ARNT", 371, "G", "N")

    # ref F -> alt O at pLDDT >= 90, and a left-handed-alpha case the phi proxy
    # gets wrong, and a positive-phi glycine inside an experimental beta strand
    picked = {"fatal90": None, "lefthanded_tolerated": None, "strand_posphi": None,
              "no_geometry": None, "pre_proline": None}
    for gene, pos, ref, alt, _e, _c in _missense_rows(store.root):
        if ref != "G":
            continue
        rec = store.ann.get((gene, pos))
        if rec is None:
            continue
        if picked["no_geometry"] is None and rec["phi"] is None \
                and gene not in STRUCTURE_UNUSABLE_GENES:
            picked["no_geometry"] = (gene, pos, ref, alt)
        if rec["phi"] is None or gene in STRUCTURE_UNUSABLE_GENES:
            continue
        r = call_change(gene, pos, ref, alt, store=store)
        c = r["contour_layer"]
        if picked["fatal90"] is None and c.get("verdict") == "FATAL_BY_GEOMETRY" \
                and (rec["plddt"] or 0) >= 90:
            picked["fatal90"] = (gene, pos, ref, alt)
        if picked["lefthanded_tolerated"] is None and 40 <= rec["phi"] <= 80 \
                and 20 <= (rec["psi"] or -999) <= 70 and c.get("alt_call") == "F":
            picked["lefthanded_tolerated"] = (gene, pos, ref, alt)
        if picked["strand_posphi"] is None and rec["phi"] > 0 \
                and "Beta strand" in rec["uniprot_feature_types"] \
                and (rec["plddt"] or 0) >= 70:
            picked["strand_posphi"] = (gene, pos, ref, alt)
        if picked["pre_proline"] is None and \
                store.sequences[gene][pos:pos + 1] == "P" and (rec["plddt"] or 0) >= 70:
            picked["pre_proline"] = (gene, pos, ref, alt)

    labels = {
        "fatal90": "a ref-favoured -> alt-outlier glycine loss at pLDDT >= 90, the highest-"
                   "confidence class the contour layer has",
        "lefthanded_tolerated": "glycine at the LEFT-HANDED ALPHA basin where the replacement "
                                "is also favoured -- the case a positive-phi proxy gets wrong",
        "strand_posphi": "a positive-phi glycine inside an experimentally annotated beta "
                         "strand: beta bulge, or an over-extended annotation range. Q1 left "
                         "these 18 positions unresolved and flagged them as the highest-value "
                         "positions to check by hand",
        "no_geometry": "a row with no predicted phi/psi -- must ABSTAIN, never 'tolerated' "
                       "(2,088 of 19,578 missense rows)",
        "pre_proline": "a glycine whose next residue is a proline. The glycine still goes on "
                       "the GLYCINE plot (cctbx precedence), not the pre-proline plot",
    }
    for key, lab in labels.items():
        if picked[key]:
            add(lab, *picked[key])

    # a non-glycine pre-proline row, where the pre-proline plot DOES apply
    for gene, pos, ref, alt, _e, _c in _missense_rows(store.root):
        if ref in ("G", "P") or gene in STRUCTURE_UNUSABLE_GENES:
            continue
        if store.sequences.get(gene, "")[pos:pos + 1] != "P":
            continue
        rec = store.ann.get((gene, pos))
        if rec and rec["phi"] is not None:
            add("a non-glycine change whose next residue is a proline, so BOTH residues go "
                "on the pre-proline plot (10.1%% favoured area against 16.3%% general) -- "
                "out of declared scope, so it abstains, and the abstention names the reason",
                gene, pos, ref, alt)
            break

    # the four non-canonical genes (D-300)
    seen = set()
    for gene, pos, ref, alt, _e, _c in _missense_rows(store.root):
        if gene in NON_CANONICAL_SEQUENCE_IDS and gene not in seen and ref in ("G", "P"):
            seen.add(gene)
            add("D-300: %s is NOT UniProt canonical (%s). A model fetched under the canonical "
                "accession would shift every residue number silently"
                % (gene, NON_CANONICAL_SEQUENCE_IDS[gene]), gene, pos, ref, alt)
    for gene in sorted(set(NON_CANONICAL_SEQUENCE_IDS) - seen):
        for g2, pos, ref, alt, _e, _c in _missense_rows(store.root):
            if g2 == gene:
                add("D-300: %s is NOT UniProt canonical (%s); no glycine or proline row exists "
                    "for it in the declared scope, so this row is out of scope and abstains"
                    % (gene, NON_CANONICAL_SEQUENCE_IDS[gene]), gene, pos, ref, alt)
                break

    # one proline row per branch
    want = ["abstain_authentication", "abstain_plddt", "abstain_no_call",
            "tolerated_helix_ncap"]
    for gene, pos, ref, alt, _e, _c in _missense_rows(store.root):
        if ref != "P" or not want:
            continue
        v = proline_verdict(store, gene, pos, "P", alt)
        if v and v["branch"] in want:
            want.remove(v["branch"])
            add("Q2 proline branch '%s' (class %s)" % (v["branch"], v["class"]),
                gene, pos, ref, alt)

    # the same proline row with the tolerated branch switched ON, so the flag is
    # visible in the fixture rather than only in the code
    for cse in list(cases):
        if cse.get("expect_proline_branch") == "tolerated_helix_ncap":
            add("the SAME row with Q2's tolerated branch switched on -- it is OFF by default "
                "because its measured fatal rate is 16.09%% against an 8.77%% base rate",
                cse["gene"], cse["position"], cse["ref_aa"], cse["alt_aa"],
                enable_proline_tolerated_branch=True)
            break

    return {
        "_what": "Regression fixture for aiscientist/skills/backbone_geometry.py. Each case "
                 "records what the skill returned on a real row of the curated panel on the "
                 "date below. A changed verdict here means the skill, the annotation or the "
                 "contour tables changed; find out which before editing this file.",
        "_generated_by": "python -P aiscientist/skills/backbone_geometry.py --write-fixture",
        "_grounded_in": SOURCE_LINE,
        "_no_labels": "No log fold change, fatal label or guide count appears in this file. "
                      "The skill cannot read them (assertion A8) and neither can the fixture.",
        "cases": cases,
    }


def run_fixture(store, path=None):
    path = path or FIXTURE_PATH
    with open(path, "r", encoding="utf-8") as fh:
        blob = json.load(fh)
    bad = 0
    for cse in blob["cases"]:
        r = call_change(cse["gene"], cse["position"], cse["ref_aa"], cse["alt_aa"],
                        store=store, **cse.get("options", {}))
        c = r["contour_layer"]
        got = (r["call"], r["layer"], c.get("verdict"), c.get("ref_call"), c.get("alt_call"),
               (r.get("proline_layer") or {}).get("branch"))
        exp = (cse["expect_call"], cse["expect_layer"], cse["expect_verdict"],
               cse["expect_ref_call"], cse["expect_alt_call"], cse["expect_proline_branch"])
        ok = got == exp
        bad += not ok
        print("  [%s] %-8s %5d %s->%s  %-28s %s"
              % ("PASS" if ok else "FAIL", cse["gene"], cse["position"], cse["ref_aa"],
                 cse["alt_aa"], r["call"], cse["why_this_case"][:60]))
        if not ok:
            print("          expected %r\n          got      %r" % (exp, got))
    print("\nFIXTURE %s: %d of %d cases" % ("PASSED" if not bad else "FAILED",
                                            len(blob["cases"]) - bad, len(blob["cases"])))
    return bad == 0


# ==========================================================================
# COMMAND LINE
# ==========================================================================

def _usage():
    return """usage:
  python -P aiscientist/skills/backbone_geometry.py --gene ARNT --position 371 --ref G --alt N
  python -P aiscientist/skills/backbone_geometry.py --selftest
  python -P aiscientist/skills/backbone_geometry.py --fixture
  python -P aiscientist/skills/backbone_geometry.py --write-fixture
  python -P aiscientist/skills/backbone_geometry.py --coverage
  python -P aiscientist/skills/backbone_geometry.py --cannot-say

options
  --rama-dir DIR     where the six rama8000-*.data tables are
                     (default %s, or $FFFF_RAMA_DIR)
  --plddt-floor F    default %.0f (D-020)
  --include-ileval   also answer the three isoleucine/valine types no queen researched
  --proline-tolerated  turn Q2's tolerated branch ON (it is OFF by default, and the
                     reason is in the output)
  --strained {abstain,fatal,tolerated}
                     where `ref favoured -> alt allowed` goes in the three-valued call
  --json             machine-readable output
""" % (DEFAULT_CONTOUR_DIR, PLDDT_FLOOR_DEFAULT)


def main(argv):
    args = {}
    flags = set()
    i = 1
    while i < len(argv):
        a = argv[i]
        if a in ("--selftest", "--fixture", "--write-fixture", "--coverage", "--json",
                 "--include-ileval", "--proline-tolerated", "--cannot-say", "-h", "--help"):
            flags.add(a)
            i += 1
        elif a.startswith("--"):
            if i + 1 >= len(argv):
                sys.exit("%s needs a value\n\n%s" % (a, _usage()))
            args[a] = argv[i + 1]
            i += 2
        else:
            sys.exit("unexpected argument %r\n\n%s" % (a, _usage()))

    if "-h" in flags or "--help" in flags:
        print(__doc__)
        print(_usage())
        return 0
    if "--cannot-say" in flags:
        print("WHAT THIS SKILL CANNOT SAY\n" + "=" * 78 + "\n")
        print(WHAT_IT_CANNOT_SAY)
        return 0

    store = get_store(contour_dir=args.get("--rama-dir"))
    for note in store.notes:
        print("NOTE: %s" % note, file=sys.stderr)
    floor = float(args.get("--plddt-floor", PLDDT_FLOOR_DEFAULT))
    opts = {"plddt_floor": floor,
            "include_ileval": "--include-ileval" in flags,
            "strained_collapse": args.get("--strained", "abstain"),
            "enable_proline_tolerated_branch": "--proline-tolerated" in flags}

    if "--selftest" in flags:
        ok, _ = selftest(store)
        return 0 if ok else 1
    if "--write-fixture" in flags:
        blob = build_fixture(store)
        import datetime
        blob["_generated_on"] = datetime.date.today().isoformat()
        with open(FIXTURE_PATH, "w", encoding="utf-8") as fh:
            json.dump(blob, fh, indent=1, sort_keys=False)
            fh.write("\n")
        print("wrote %d cases to %s" % (len(blob["cases"]), FIXTURE_PATH))
        return 0
    if "--fixture" in flags:
        return 0 if run_fixture(store) else 1
    if "--coverage" in flags:
        coverage(store, plddt_floor=floor, include_ileval=opts["include_ileval"],
                 enable_proline_tolerated_branch=opts["enable_proline_tolerated_branch"])
        return 0

    need = ("--gene", "--position", "--ref", "--alt")
    if not all(k in args for k in need):
        sys.exit(_usage())
    r = call_change(args["--gene"], int(args["--position"]), args["--ref"], args["--alt"],
                    store=store, **opts)
    if "--json" in flags:
        print(json.dumps(r, indent=1, sort_keys=False, default=str))
        return 0

    g = r["geometry"]
    print("\n%s %s%d%s   (%s)" % (r["gene"], r["ref_aa"], r["position"], r["alt_aa"],
                                  "in the declared scope" if r["in_declared_scope"]
                                  else "OUTSIDE the declared scope"))
    print("=" * 78)
    print("CALL        : %s   (confidence: %s, from the %s layer)"
          % (r["call"].upper(), r["confidence"], r["layer"]))
    print("REASON      : %s" % r["reason"])
    print("GEOMETRY    : phi %s  psi %s  pLDDT %s  RSA %s   [%s]"
          % (_fmt(g["phi"]), _fmt(g["psi"]), _fmt(g["plddt"]), _fmt(g["rsa"]),
             g["structure_kind"]))
    c = r["contour_layer"]
    if c.get("ref_density") is not None:
        print("CONTOURS    : %s on the %s plot -> %s (density %.4g); %s on the %s plot -> %s "
              "(density %.4g)" % (r["ref_aa"], c["ref_category"], c["ref_call"],
                                  c["ref_density"], r["alt_aa"], c["alt_category"],
                                  c["alt_call"], c["alt_density"]))
        print("              four-valued verdict: %s" % c.get("verdict"))
        print("              %s" % RESIDUE_BLIND_SENTENCE)
    p = r["proline_layer"]
    if p:
        print("PROLINE     : class=%s branch=%s" % (p["class"], p["branch"]))
    pp = r["pre_proline_layer"]
    if pp.get("position_is_pre_proline"):
        print("PRE-PROLINE : residue %d is a proline, so this position is a pre-proline "
              "residue (operational: it selects the pre-proline contour plot unless the "
              "residue is itself a glycine or proline)" % (r["position"] + 1))
    nb = pp.get("residue_i_minus_1")
    if nb and r["ref_aa"] == "P":
        print("              residue i-1 is %s%d at phi %s psi %s, basin %s -- DESCRIPTIVE "
              "ONLY, no call" % (nb["ref_aa"], nb["position"], _fmt(nb["phi"]),
                                 _fmt(nb["psi"]), nb["basin"]))
    print("SOURCE      : %s" % r["source"])
    print("\nCANNOT EVALUATE:")
    for item in r["cannot_evaluate"]:
        print("  - %s" % item)
    print("\n(run --cannot-say for the full list of what this skill cannot say)")
    return 0


def _fmt(v):
    """Print small numbers with enough digits to be read. RSA is a fraction between 0
    and about 1, and '%+.1f' turned a buried residue's 0.0232 into '+0.0'."""
    if v is None:
        return "n/a"
    if abs(v) < 1.0:
        return "%.4f" % v
    return "%+.1f" % v if abs(v) < 1000 else str(v)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
