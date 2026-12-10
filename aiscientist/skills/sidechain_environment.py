#!/usr/bin/env python
"""sidechain_environment -- THE SIDE-CHAIN LAYER (Track 1, data-agnostic first principles).

WHAT IT DOES
------------
For one amino-acid change (gene, residue position, replacement amino acid) it answers three
questions about the side chain's immediate physical surroundings, all computed from the SAME
AlphaFold **predicted** monomer model, and all three with their own abstention:

  LAYER 1  `hbond_environment` -- a real backbone hydrogen-bond assignment.
      A *hydrogen bond* here is the Kabsch & Sander electrostatic energy between a backbone
      amide N-H (the donor) and a backbone carbonyl C=O (the acceptor): E = Q/d(H,O) - Q/d(H,C)
      + Q/d(N,C) - Q/d(N,O) with Q = -27.888 kcal/mol/Angstrom, counted as a bond when
      E < -0.5 kcal/mol.  That is four point charges, two on each peptide unit: the partial
      positive on the amide hydrogen and nitrogen, the partial negative on the carbonyl oxygen
      and carbon.  No DSSP binary exists on this machine, so the algorithm is IMPLEMENTED here
      (via aiscientist/track1-firstprinciples/scripts/Q2-ks_hbond.py, transcribed from two
      readable descendants of Kabsch & Sander 1983).  From the bond set it derives the DSSP
      secondary-structure code (H alpha-helix, G 3-10 helix, I pi-helix, E extended strand,
      B isolated bridge, T turn, '-' none), the element the residue sits in, how far it is from
      that element's nearer end, and whether the residue's OWN backbone is hydrogen-bond
      satisfied -- donating one bond and accepting one.
      This is the part that makes the layer a *measurement* rather than a lookup: the secondary
      structure is derived from hydrogen-bond energies in the coordinates, not copied from an
      annotation and not inferred from the backbone dihedral angles phi and psi.

  LAYER 2  `beta_branch_in_hbonded_element` -- a beta-branched side chain introduced INSIDE a
      hydrogen-bonded helical element.  *Beta-branched* means the second carbon of the side
      chain (C-beta, the one attached to the backbone's alpha carbon) carries two further
      carbons instead of one: isoleucine, valine, threonine.  Two substituents on C-beta
      restrict the side chain's rotation about the C-alpha-C-beta bond, and in a coiled
      alpha-helix one of the allowed rotations collides with the backbone carbonyl of the
      preceding turn, so a helix pays an entropic and steric price it does not pay in an
      extended strand.  SHIPPED AS A MEASURED NEGATIVE RESULT: see CANNOT SAY item 3.

  LAYER 3  `buried_charge_partner` -- a charge introduced at a buried position, checked against a
      NAMED partner residue at a MEASURED distance.  The protein interior has an effective
      dielectric constant near 4-10 against water's ~80, so the same pair of charges interacts
      roughly ten times more strongly when buried.  The layer finds the reference residue's own
      charged group (glutamate/aspartate carboxylate oxygens, lysine ammonium nitrogen, arginine
      guanidinium nitrogens), finds every oppositely charged group within 4.0 Angstrom
      nearest-heavy-atom distance, names each partner with its residue number and distance, and
      fires only when the substitution turns that attraction into a repulsion -- in this library
      reachable only as glutamate to lysine.

GROUNDED IN
-----------
  * `C:\\Temp\\ffff-track1\\pdb\\<GENE>.pdb` -- AlphaFold Protein Structure Database monomer
    models, model_v6, the exact pdbUrl recorded in `features/cache/<GENE>.json`, so the
    coordinates are the same model that produced the `rsa` and `plddt` columns of
    `features/residue_features.csv`.  46 of 47 genes; BRCA2 has no model (3,418 residues, over
    the database's length limit).  THESE STRUCTURES ARE PREDICTED, and every response says so.
  * Kabsch & Sander 1983 (PMID 6667333, DOI 10.1002/bip.360221211) -- the hydrogen-bond energy
    and the secondary-structure patterns.  The paper itself is behind Wiley's paywall:
    read method NOT-OPENED.  The constants and the pattern rules were transcribed from
    PDB-REDO/dssp `libdssp/src/dssp.cpp` lines 243-249 and from ksdssp 040728, both read FULL.
  * Helix propensities: O'Neil & DeGrado, Science 250:646-651 (1990), PMID 2237415, via AAindex
    entry ONEK900102.  Numbers read SECONDHAND (AAindex entry, read FULL); primary paper
    NOT-OPENED (paywall).  HOST SYSTEM RECORDED AND CARRIED IN EVERY RESPONSE: a designed
    non-covalent alpha-helical coiled-coil dimer with one solvent-exposed guest site surrounded
    by small neutral side chains, aqueous, reference residue glycine = 0.00 kcal/mol, more
    negative = more helix-stabilising.  The second scale (Koehl & Levitt, AAindex KOEP990101/2)
    is carried alongside and NEVER averaged with it -- different host, different assay, different
    zero.  Where the two disagree in SIGN the response says so and states no direction.
  * The 4.0 Angstrom salt-bridge criterion: Barlow & Thornton 1983, J Mol Biol 168:867-885,
    DOI 10.1016/s0022-2836(83)80079-5, whose abstract says "less than or equal to 4 A between
    charged groups" -- read ABSTRACT only, full text paywalled, NOT-OPENED.  Donald et al. 2011
    (Proteins 79:898-915, DOI 10.1002/prot.22927, read FULL) characterises that cutoff as
    between nearest nitrogen-oxygen atom pairs; Kumar & Nussinov's as between group centroids.
    THE DISAGREEMENT COULD NOT BE RESOLVED FROM THE ORIGIN PAPER, so both distances are measured
    and returned and every response names which criterion made the call.
  * `features/residue_features.csv` (21,900 rows; 19,578 missense) for the residue numbering,
    the predicted relative solvent accessibility `rsa`, the predicted-model confidence `plddt`,
    and the guide count.  `aiscientist/track1-firstprinciples/Q4-partner_table.csv` (786 rows)
    and `Q4-pae_pairs.json` for the predicted aligned error of the specific pair.
    `aiscientist/track1-firstprinciples/Q3-secondary_structure_elements.csv` (1,571 PDB-evidenced
    UniProt elements) as the independent OBSERVED witness that layer 1 is checked against.
  * Numbering: always `canonical_position`, never the screen's `position`.  Four genes are not
    UniProt canonical -- BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396
    (DECISIONS.md D-300) -- and the AlphaFold models are built on the canonical accession.

CANNOT SAY
----------
 1. NOTHING ABOUT A PROTEIN-PROTEIN INTERFACE AS A MECHANISM CLASS beyond what the geometry of a
    single chain gives it.  Over 2,181 fatal and 11,878 non-fatal missense rows, an annotated
    protein-protein interface is enriched among the fatal rows at only 1.15x, against 2.29x for a
    buried polar group and 2.15x for buried bulk (D-306).  Destabilisation is the testable
    mechanism here; an interface is not.  And a NAMED partner protein bought as an assay is
    Track 3's territory, not this layer's.  Where this layer says `no_partner_found` it means
    "no partner in this single-chain predicted model" and nothing more: the models are monomers,
    and 24 of 114 such glutamate-to-lysine rows sit at an annotated interface where the partner
    would be on another chain (2.6x the 8.1% rate among partner-found rows).
 2. NOTHING ABOUT SIDE-CHAIN ROTAMER ACCURACY.  A *rotamer* is which of the few favoured
    rotations the side chain actually takes about its single bonds.  pLDDT is the model's
    confidence in the ALPHA-CARBON position -- Jumper et al. 2021 (read FULL) states it "reliably
    predicts the C-alpha local-distance difference test (lDDT-C-alpha) accuracy" and its Methods
    define that test on alpha carbons only.  The carboxylate oxygen and ammonium nitrogen that
    make a salt bridge are three and four rotatable bonds away from that alpha carbon, predicted
    by a separate head of the network that pLDDT does not score.  The paper's own CASP14 numbers
    put all-atom error at 1.5 A against 0.96 A for the backbone; a rotamer correct only to within
    40 degrees (the paper's own criterion) moves a glutamate oxygen by more than 1 A, a quarter of
    the 4 A budget.  A PREDICTED SIDE CHAIN'S ROTAMER IS THE LEAST RELIABLE PART OF A PREDICTED
    MODEL AND IT IS EXACTLY WHAT LAYER 3 DEPENDS ON.  There is no per-atom confidence to look up:
    AlphaFold 2 emits one number per residue and one per residue pair, and the pair number is
    rounded to whole angstroms, so 1 A is the resolution floor.
    NOTE: layer 1 is the one part of this skill that does NOT depend on a rotamer -- it uses only
    N, CA, C and O, which are backbone atoms, which is what pLDDT does score.  That is the
    strongest claim in this file and the reason layer 1 exists.
 3. THE BETA-BRANCH RULE DOES NOT WORK AND IS NOT SHIPPED AS A PREDICTOR.  Measured increment over
    the comparator `buried_bulk + rsa + volume_delta`, grouped 5-fold cross-validation by gene at
    the same-budget threshold, 19,578 missense rows: Matthews correlation coefficient 0.0336 ->
    0.0360, an increment of +0.0024.  The control that kills it: in BETA STRANDS, where the
    mechanism cannot operate (the backbone is extended, not coiled, and Kim & Berg's experimental
    sheet scale makes isoleucine the MOST sheet-favouring of all twenty amino acids at -0.56
    kcal/mol), the same gate gives a fatal-rate ratio of 2.63 against the helix ratio of 1.60.
    A rule that fires at least as well where its own physics does not apply is measuring
    structural context, not propensity.  Leave-one-gene-out: dropping TFRC takes the helix ratio
    1.60 -> 1.18, dropping BAX -> 1.23.  It is carried as a labelled, low-weight, abstaining
    feature so a caller can see it and switch it off, never as evidence.
 4. IT CANNOT SAY A HYDROGEN BOND OR A SALT BRIDGE IS REALLY THERE.  Every coordinate is
    predicted; no experimental structure was consulted for any of the 47 genes.  The models
    contain no hydrogen atoms: layer 1 PLACES the amide hydrogen 1.0 A from the nitrogen along
    the unit vector from the preceding residue's carbonyl oxygen to its carbonyl carbon, which is
    DSSP's own rule, and that placement is a geometric construction, not an observation.
 5. IT CANNOT RANK ENERGIES OF SUBSTITUTION.  Layer 1 reports hydrogen-bond energies in kcal/mol
    for the WILD-TYPE backbone.  No mutant structure was built or relaxed, no desolvation free
    energy, no pKa shift, no explicit dielectric model.  "Repulsion" in layer 3 is a sign argument
    about two formal charges.  Nothing here is a delta-delta-G of folding.
 6. IT IS NOT INDEPENDENT OF EVOLUTION, SO IT IS NOT INDEPENDENT OF TRACK 2.  AlphaFold is driven
    by multiple sequence alignments and its accuracy collapses below about 30 aligned sequences
    (Jumper et al. 2021, FULL, Fig. 5a), so a predicted contact partly encodes co-evolutionary
    coupling between the two positions.  "Data-agnostic first principles" is true of the chemistry
    in the rules and FALSE of the coordinates they run on.  If this skill and a conservation
    feature agree, that is ONE estimate, not two (D-034).
 7. IT CANNOT SAY WHY THE CELL DIED.  It names a proximate molecular defect.  The screen's log
    fold change cannot grade the step from defect to death at all (D-018, D-045).
 8. IT CANNOT SAY A CHANGE IS TOLERATED.  The assay is one-sided: a near-zero log fold change is
    ambiguous between "tolerated" and "never edited", at an editing-failure rate of roughly a
    third (D-045).  Non-firing is never reported as evidence of tolerance.
 9. IT CANNOT TEST MOST OF THE CHEMISTRY IT BELONGS TO.  The cytosine base editors reach 26 of 380
    possible substitutions.  Glutamate to lysine is the ONLY charge flip in either direction;
    the other seven need an adenine editor or codon-level saturation.  Proline is NEVER introduced
    -- 0 of 19,578 missense rows -- because a proline codon is CCN and a cytosine-to-thymine editor
    cannot create a cytosine.  Valine is never introduced either, so layer 2's rule can never be
    checked in the reverse direction.  0 of 3,537 measured positions touch a UniProt active site
    (D-015, D-020, D-306).  The layer is NARROW because of the library, not weak because the
    mechanism is unimportant.  Those are different claims.
10. COVERAGE GAPS ARE NOT NEGATIVE RESULTS.  BRCA2 has no model and contributes nothing.  NF1's
    model is AF-P21359-5-F1, 593 residues of a different isoform, so NF1 is covered only over
    roughly its first 593 canonical positions; beyond that the answer is `no_model_coverage`.

APPLICABILITY (the domain, not a hit rate)
------------------------------------------
Measured over the 19,578 missense rows of `features/residue_features.csv`:
isoleucine introduction 3,659 rows + buried charge introduction 786 rows = 4,445 rows, 22.7%.
Run `--census` to reproduce these counts and the firing counts; they are printed with the
measure that produced them.

NO SCORE IS REPORTED, AND THE REASON IS THAT THERE IS NO VALIDATION BOX YET
--------------------------------------------------------------------------
`aiscientist/HIERARCHY.md` requires every skill to be developed and scored on `ffff-val`, the
validation box, and `aiscientist/BACKLOG.md` lists "Build `ffff-val`" as still open and as
blocking all skill tuning.  `sandboxes/` contains ffff-proto, -proto2, -proto3, -proto4 and
-proto5 and no `ffff-val`.  `ffff-proto5` is the TEST box and nothing here was tuned against it;
its `private/` was not read.  So no number is quoted against the +0.441 **pooled** ceiling
(D-030) or the +0.7578 **pooled** replicate ceiling (D-057).
What IS reported by `--holdout`, clearly labelled as NOT a validation box: the fatal rate inside
and outside each layer's firing set restricted to the eight panel genes that are NOT among
ffff-proto5's 39 (ELOF1, HPRT1, KRAS, MCL1, PSMA6, RPS20, SNRPD1, SOX10).  That subset is
leak-free with respect to the test box but it is small, and a zero in it is a property of the
sample size, not a finding.  Every constant in this file is fixed from geometry or copied from a
primary record; none was chosen by looking at any log fold change.

HOW TO CALL IT
--------------
    python -P aiscientist/skills/sidechain_environment.py --gene BAX --position 20 --alt I
    python -P aiscientist/skills/sidechain_environment.py --gene RNH1 --position 231 --alt K
    python -P aiscientist/skills/sidechain_environment.py --selftest
    python -P aiscientist/skills/sidechain_environment.py --census
    python -P aiscientist/skills/sidechain_environment.py --holdout
As a library:  from sidechain_environment import sidechain_environment
As a harness tool:  aiscientist/skills/sidechain_environment_adapter.py

TESTED
------
See `aiscientist/skills/sidechain_environment.md` for the commands and their real output.
Dependencies: python standard library only (and `csv`), so it runs under `python -P`.
"""

import argparse
import csv
import importlib.util
import json
import math
import os
import sys

# ------------------------------------------------------------------ paths
_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(_HERE))
T1 = os.path.join(ROOT, "aiscientist", "track1-firstprinciples")

FEATURES_CSV = os.path.join(ROOT, "features", "residue_features.csv")
PROPENSITY_CSV = os.path.join(T1, "Q3-propensity_table.csv")
ELEMENTS_CSV = os.path.join(T1, "Q3-secondary_structure_elements.csv")
PARTNER_CSV = os.path.join(T1, "Q4-partner_table.csv")
PAE_JSON = os.path.join(T1, "Q4-pae_pairs.json")
KS_PY = os.path.join(T1, "scripts", "Q2-ks_hbond.py")
PDB_DIR_DEFAULT = os.environ.get("FFFF_PDB_DIR", r"C:\Temp\ffff-track1\pdb")

# ------------------------------------------------------------------ constants
# Layer 1: Kabsch-Sander hydrogen-bond cutoff, kcal/mol.  E strictly below this is a bond.
# From ksdssp 040728 (`static float hBondCutoff = -0.5;`), attributed there to Kabsch & Sander.
HBOND_CUTOFF = -0.5

# Layer 2: fixed from geometry, NOT tuned.  An alpha-helix needs about 1.5 turns before an
# i -> i+4 backbone hydrogen bond exists at all, and the first and last turn of any helix has no
# partner backbone on one side.  The 50-cell sweep in Q3-branch_rule_results.json gives every
# setting a standalone MCC between 0.007 and 0.029: there is no choice in it worth making, and
# choosing one would be tuning on a panel that is a superset of the test box.
BETA_BRANCHED = frozenset("IVT")
MIN_ELEMENT_LENGTH = 6
MIN_END_DISTANCE = 2
HELICAL_CODES = frozenset("HGI")      # DSSP alpha, 3-10 and pi helices
STRAND_CODES = frozenset("EB")        # DSSP extended strand and isolated bridge

# Layer 3: the buried-charge gate and the salt-bridge criterion.  Conventions, not optima.
RSA_BURIED = 0.25
SALT_BRIDGE_A = 4.0
CHARGE_INTRODUCING = frozenset("DEKR")
# formal charge of the side-chain group at pH about 7.2, and the atoms that carry it
CHARGED_GROUP = {
    "GLU": (-1, ("OE1", "OE2")),      # carboxylate oxygens
    "ASP": (-1, ("OD1", "OD2")),
    "LYS": (+1, ("NZ",)),             # ammonium nitrogen
    "ARG": (+1, ("NE", "NH1", "NH2")),  # guanidinium nitrogens
}
# Histidine is deliberately NOT in CHARGED_GROUP.  Its side-chain pKa is near 6.0, so at pH 7.2
# most of the population is neutral; counting it as a full charge manufactures partners.  It is
# reported separately in `weak_histidine_partners`.
HIS_GROUP = ("ND1", "NE2")
ONE_LETTER_CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1}
THREE = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU",
    "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE",
    "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}
ONE = {v: k for k, v in THREE.items()}
ONE["MSE"] = "M"

# The eight panel genes that are NOT among ffff-proto5's 39 (named in Q3-SPEC.md part D, which
# took them from file names, not from the box's private/).  Used only by --holdout.
NON_TESTBOX_GENES = ("ELOF1", "HPRT1", "KRAS", "MCL1", "PSMA6", "RPS20", "SNRPD1", "SOX10")

PROPENSITY_PROVENANCE = {
    "helix_scale_primary": "O'Neil KT & DeGrado WF, Science 250:646-651 (1990), PMID 2237415",
    "helix_scale_numbers_from": "AAindex ONEK900102",
    "helix_scale_read_method": "SECONDHAND (AAindex entry read FULL); primary paper NOT-OPENED (paywall)",
    "helix_scale_host_system": ("designed non-covalent alpha-helical coiled-coil dimer in "
                                "equilibrium with random-coil monomer; one solvent-exposed guest "
                                "site surrounded by small neutral side chains; aqueous"),
    "helix_scale_units": "kcal/mol, reference residue glycine = 0.00, more negative = more helix-stabilising",
    "second_scale": "Koehl & Levitt, AAindex KOEP990101 (helix) / KOEP990102 (sheet)",
    "never_averaged": "helix and sheet scales are different experiments in different hosts with different zeroes",
}


# ------------------------------------------------------------------ small utilities
def _load_ks():
    """Import the Kabsch-Sander module by file path (its filename contains a hyphen)."""
    spec = importlib.util.spec_from_file_location("q2_ks_hbond", KS_PY)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


KS = None


def _ks():
    global KS
    if KS is None:
        KS = _load_ks()
    return KS


def _d2(a, b):
    dx, dy, dz = a[0] - b[0], a[1] - b[1], a[2] - b[2]
    return dx * dx + dy * dy + dz * dz


def _dist(a, b):
    return math.sqrt(_d2(a, b))


def _centroid(points):
    n = float(len(points))
    return (sum(p[0] for p in points) / n,
            sum(p[1] for p in points) / n,
            sum(p[2] for p in points) / n)


# ------------------------------------------------------------------ PDB (all heavy atoms)
def read_pdb_all_atoms(path):
    """One dict per residue, keeping EVERY heavy atom, in file order.

    Shape is deliberately the same as Q2-ks_hbond.read_pdb_backbone's, so the Kabsch-Sander
    functions in that module can run on these residues unchanged -- they only ever index
    'N', 'CA', 'C', 'O' out of r['atoms'].  pLDDT is the B-factor column of AlphaFold pdb files.
    """
    residues, index = [], {}
    with open(path, "r") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "ENDMDL":
                break
            if rec not in ("ATOM  ", "HETATM"):
                continue
            if line[16] not in (" ", "A"):          # altloc
                continue
            element = line[76:78].strip().upper()
            name = line[12:16].strip()
            if element == "H" or name.startswith("H"):
                continue                             # heavy atoms only
            resname = line[17:20].strip()
            key = (line[21], int(line[22:26]), line[26])
            if key not in index:
                index[key] = len(residues)
                residues.append({"chain": key[0], "resseq": key[1], "icode": key[2],
                                 "resname": resname, "aa": ONE.get(resname, "X"),
                                 "atoms": {}, "bfactor": None})
            r = residues[index[key]]
            r["atoms"][name] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            if name == "CA":
                try:
                    r["bfactor"] = float(line[60:66])
                except ValueError:
                    r["bfactor"] = None
    return residues


def hbond_energies_gridded(residues, allow_proline=False):
    """Same output as Q2-ks_hbond.all_hbond_energies, with a 9 A cell hash on the CA atoms.

    The reference implementation scans all n(n-1)/2 residue pairs, which is 2.4 million pairs
    for MED12's 2,177 residues.  A cell hash whose cell edge equals the CA-CA screen distance
    enumerates only the 27 neighbouring cells, so the work becomes linear in the number of
    residues.  `--selftest` test 1 asserts the SET of (donor, acceptor, energy) triples is
    identical to the reference's on a whole protein; if it ever is not, the reference wins.
    It compares sets rather than the dict, because the per-donor lists are sorted by energy and
    the two enumeration orders break an exact tie differently -- BAX donor 164 has two acceptors
    at -0.028 kcal/mol that come out in opposite order.  Ties that far above the -0.5 cutoff
    cannot change a single secondary-structure code, and the sort below is made deterministic on
    (energy, acceptor index) so the output no longer depends on enumeration order at all.
    """
    ks = _ks()
    cell = ks.K_MINIMAL_CA_DISTANCE
    lim2 = cell * cell
    cas = [r["atoms"].get("CA") for r in residues]
    buckets = {}
    for i, ca in enumerate(cas):
        if ca is None:
            continue
        buckets.setdefault((int(math.floor(ca[0] / cell)),
                            int(math.floor(ca[1] / cell)),
                            int(math.floor(ca[2] / cell))), []).append(i)
    out = {}
    seen = set()
    for (bx, by, bz), members in buckets.items():
        cand = []
        for ox in (-1, 0, 1):
            for oy in (-1, 0, 1):
                for oz in (-1, 0, 1):
                    cand.extend(buckets.get((bx + ox, by + oy, bz + oz), ()))
        for i in members:
            for j in cand:
                if j <= i:
                    continue
                if (i, j) in seen:
                    continue
                if _d2(cas[i], cas[j]) > lim2:
                    continue
                seen.add((i, j))
                e = ks.hbond_energy(residues[i], residues[j], allow_proline)
                if e < 0:
                    out.setdefault(i, []).append((j, e))
                if j != i + 1:
                    e = ks.hbond_energy(residues[j], residues[i], allow_proline)
                    if e < 0:
                        out.setdefault(j, []).append((i, e))
    for k in out:
        out[k].sort(key=lambda t: (t[1], t[0]))
    return out


# ------------------------------------------------------------------ per-gene model cache
_MODEL_CACHE = {}


def load_model(gene, pdb_dir=PDB_DIR_DEFAULT):
    """Parse the predicted model for one gene, run the hydrogen-bond assignment, index charges.

    Cached per process.  Returns None when the gene has no model (BRCA2).
    """
    key = (gene, pdb_dir)
    if key in _MODEL_CACHE:
        return _MODEL_CACHE[key]
    path = os.path.join(pdb_dir, gene + ".pdb")
    if not os.path.exists(path):
        _MODEL_CACHE[key] = None
        return None
    ks = _ks()
    residues = read_pdb_all_atoms(path)
    ks.assign_hydrogens(residues, force_all=False)
    energies = hbond_energies_gridded(residues, allow_proline=False)
    ss, bonded = ks.secondary_structure(residues, energies, HBOND_CUTOFF)

    # contiguous runs of one DSSP code = the element
    elements = [None] * len(residues)
    i = 0
    while i < len(residues):
        j = i
        while j + 1 < len(residues) and ss[j + 1] == ss[i]:
            j += 1
        if ss[i] != "-":
            for t in range(i, j + 1):
                elements[t] = {"code": ss[i], "start_resseq": residues[i]["resseq"],
                               "end_resseq": residues[j]["resseq"], "length": j - i + 1,
                               "end_distance": min(t - i, j - t)}
        i = j + 1

    # donor -> acceptor bonds, both directions, keyed by residue index
    donates, accepts = {}, {}
    for d, a in bonded:
        donates.setdefault(d, []).append(a)
        accepts.setdefault(a, []).append(d)
    energy_of = {}
    for d, lst in energies.items():
        for a, e in lst:
            energy_of[(d, a)] = e

    # charged groups: side chains, plus the model's own termini
    charged = []
    for idx, r in enumerate(residues):
        spec = CHARGED_GROUP.get(r["resname"])
        if not spec:
            continue
        q, names = spec
        pts = [r["atoms"][n] for n in names if n in r["atoms"]]
        if pts:
            charged.append({"idx": idx, "resname": r["resname"], "resseq": r["resseq"],
                            "charge": q, "atoms": pts, "centroid": _centroid(pts),
                            "plddt": r["bfactor"], "kind": "side_chain"})
    if residues and "N" in residues[0]["atoms"]:
        charged.append({"idx": 0, "resname": "NTERM", "resseq": residues[0]["resseq"],
                        "charge": +1, "atoms": [residues[0]["atoms"]["N"]],
                        "centroid": residues[0]["atoms"]["N"],
                        "plddt": residues[0]["bfactor"], "kind": "n_terminus"})
    if residues:
        last = residues[-1]
        pts = [last["atoms"][n] for n in ("O", "OXT") if n in last["atoms"]]
        if pts:
            charged.append({"idx": len(residues) - 1, "resname": "CTERM",
                            "resseq": last["resseq"], "charge": -1, "atoms": pts,
                            "centroid": _centroid(pts), "plddt": last["bfactor"],
                            "kind": "c_terminus"})
    his = []
    for idx, r in enumerate(residues):
        if r["resname"] != "HIS":
            continue
        pts = [r["atoms"][n] for n in HIS_GROUP if n in r["atoms"]]
        if pts:
            his.append({"idx": idx, "resseq": r["resseq"], "atoms": pts,
                        "centroid": _centroid(pts), "plddt": r["bfactor"]})

    by_resseq = {r["resseq"]: i for i, r in enumerate(residues)}
    model = {"gene": gene, "path": path, "residues": residues, "ss": ss, "elements": elements,
             "donates": donates, "accepts": accepts, "energy_of": energy_of,
             "charged": charged, "his": his, "by_resseq": by_resseq,
             "n_residues": len(residues)}
    _MODEL_CACHE[key] = model
    return model


# ------------------------------------------------------------------ tabular inputs
_SCREEN = None
_PROP = None
_PARTNER = None
_ELEMENTS = None


def screen_rows():
    """features/residue_features.csv, keyed (gene, screen position) -> list of rows."""
    global _SCREEN
    if _SCREEN is None:
        idx = {}
        with open(FEATURES_CSV, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                idx.setdefault((row["gene"], row["position"]), []).append(row)
        _SCREEN = idx
    return _SCREEN


def propensities():
    """{scale_key: {aa: kcal/mol}} for the two helix scales and the one sheet scale."""
    global _PROP
    if _PROP is None:
        out = {}
        with open(PROPENSITY_CSV, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                key = row["scale"] + "|" + row["numeric_source"]
                v = row["value"].strip()
                out.setdefault(key, {})[row["amino_acid_1letter"]] = (
                    float(v) if v else None)
        _PROP = out
    return _PROP


def partner_table():
    """Q4-partner_table.csv keyed (gene, screen position, ref, alt) -> one row (first seen)."""
    global _PARTNER
    if _PARTNER is None:
        idx = {}
        with open(PARTNER_CSV, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                idx.setdefault((row["gene"], row["position"], row["ref_aa"], row["alt_aa"]),
                               row)
        _PARTNER = idx
    return _PARTNER


def observed_elements():
    """Q3-secondary_structure_elements.csv -> {accession: [element, ...]} (OBSERVED, PDB evidence)."""
    global _ELEMENTS
    if _ELEMENTS is None:
        idx = {}
        with open(ELEMENTS_CSV, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                idx.setdefault(row["uniprot_accession"], []).append(
                    {"type": row["element_type"], "start": int(row["start"]),
                     "end": int(row["end"]), "length": int(row["length"]),
                     "evidence": row["evidence_codes"] + "/" + row["evidence_sources"]})
        _ELEMENTS = idx
    return _ELEMENTS


def observed_element_at(accession, canonical_position, element_type="Helix"):
    """The Q3 Part A contract: the OBSERVED (UniProt, ECO:0007829/PDB) element at a position."""
    els = observed_elements().get(accession)
    if not els:
        return {"in_element": False, "coverage_status": "accession_has_no_elements",
                "observed": True, "start": None, "end": None, "length": None,
                "end_distance": None, "evidence": None, "n_elements_at_position": 0}
    hits = [e for e in els
            if e["type"] == element_type and e["start"] <= canonical_position <= e["end"]]
    if not hits:
        return {"in_element": False, "coverage_status": "no_element_at_position",
                "observed": True, "start": None, "end": None, "length": None,
                "end_distance": None, "evidence": None, "n_elements_at_position": 0}
    best = max(hits, key=lambda e: min(canonical_position - e["start"],
                                       e["end"] - canonical_position))
    return {"in_element": True, "coverage_status": "observed", "observed": True,
            "start": best["start"], "end": best["end"], "length": best["length"],
            "end_distance": min(canonical_position - best["start"],
                                best["end"] - canonical_position),
            "evidence": best["evidence"], "n_elements_at_position": len(hits)}


# ------------------------------------------------------------------ LAYER 1
def hbond_environment(model, canonical_position):
    """Backbone hydrogen-bond assignment at one residue of a predicted model.

    Every number here comes from N, CA, C and O coordinates only -- backbone atoms, which is what
    pLDDT scores.  No side-chain rotamer is involved, which is why this layer is the firmest of
    the three.
    """
    if model is None:
        return {"available": False, "reason": "no_model_for_gene (AlphaFold has no model; "
                                              "BRCA2 is over the database's length limit)"}
    if canonical_position is None:
        return {"available": False,
                "reason": "no canonical_position for this row. PELP1 has 50 reference residues "
                          "with no UniProt counterpart and the four non-canonical genes (D-300) "
                          "shift by a real offset, so an unmapped position is left unanswered "
                          "rather than attached to the wrong residue."}
    idx = model["by_resseq"].get(canonical_position)
    if idx is None:
        return {"available": False,
                "reason": "canonical_position_%d_not_in_model (model covers %d residues)"
                          % (canonical_position, model["n_residues"])}
    r = model["residues"][idx]
    el = model["elements"][idx]
    donated, accepted = [], []
    for a in model["donates"].get(idx, ()):
        donated.append({"partner_resseq": model["residues"][a]["resseq"],
                        "partner_resname": model["residues"][a]["resname"],
                        "energy_kcal_per_mol": model["energy_of"].get((idx, a)),
                        "role": "this residue's backbone N-H donates to that residue's C=O"})
    for d in model["accepts"].get(idx, ()):
        accepted.append({"partner_resseq": model["residues"][d]["resseq"],
                         "partner_resname": model["residues"][d]["resname"],
                         "energy_kcal_per_mol": model["energy_of"].get((d, idx)),
                         "role": "this residue's backbone C=O accepts from that residue's N-H"})
    return {
        "available": True,
        "method": ("Kabsch-Sander electrostatic energy, E = Q/d(H,O) - Q/d(H,C) + Q/d(N,C) "
                   "- Q/d(N,O), Q = -27.888 kcal/mol/A, bond when E < %.1f kcal/mol; amide "
                   "hydrogen placed 1.0 A from N along the preceding residue's O->C unit vector "
                   "(DSSP's rule). DSSP binary not installed on this machine; algorithm "
                   "implemented from PDB-REDO/dssp and ksdssp 040728, both read FULL."
                   % HBOND_CUTOFF),
        "residue_in_model": r["resname"],
        "plddt_backbone": r["bfactor"],
        "dssp_code": model["ss"][idx],
        "dssp_code_meaning": {"H": "alpha-helix", "G": "3-10 helix", "I": "pi-helix",
                              "E": "extended strand in a beta sheet", "B": "isolated beta bridge",
                              "T": "hydrogen-bonded turn", "-": "none of the above"
                              }[model["ss"][idx]],
        "element": el,
        "n_backbone_hbonds_donated": len(donated),
        "n_backbone_hbonds_accepted": len(accepted),
        "hbonds_donated": donated,
        "hbonds_accepted": accepted,
        "backbone_hbond_satisfied": bool(donated) and bool(accepted),
        "strongest_hbond_kcal_per_mol": min(
            [b["energy_kcal_per_mol"] for b in donated + accepted] or [None],
            key=lambda x: (x is None, x)),
        "structure_is_predicted": True,
        "assignment_is_computed": True,
        "label": "computed_from_predicted",
    }


# ------------------------------------------------------------------ LAYER 2
def beta_branch_in_hbonded_element(hb, ref_aa, alt_aa, n_guides=None,
                                   observed=None, for_mechanism=False):
    """A beta-branched side chain introduced inside a hydrogen-bonded helical element.

    SHIPPED AS A MEASURED NEGATIVE RESULT.  `verdict` and `measured_increment_mcc` are mandatory
    on every output and must be carried into any explanation a caller emits.
    """
    prop = propensities()
    helix_oneil = prop.get("helix|AAindex ONEK900102", {})
    helix_koehl = prop.get("helix|AAindex KOEP990101", {})
    sheet = prop.get("sheet|AAindex KOEP990102", {}) or prop.get("sheet|AAindex KIMC930101", {})

    def _delta(scale):
        a, b = scale.get(alt_aa), scale.get(ref_aa)
        return None if a is None or b is None else round(a - b, 4)

    out = {
        "feature": "beta_branch_in_hbonded_element",
        "fires": False,
        "value": 0.0,
        "abstain_reason": None,
        "verdict": "NEGATIVE - not robust; the beta-strand control gives a HIGHER fatal-rate "
                   "ratio (2.63) than the helix gate it is built on (1.60), where the mechanism "
                   "cannot operate. See Q3-branch_rule.md.",
        "measured_increment_mcc": 0.0024,
        "measured_increment_comparator": ("buried_bulk + rsa + volume_delta, grouped 5-fold CV "
                                          "by gene, same-budget threshold, 19578 missense rows; "
                                          "0.0336 -> 0.0360"),
        "propensity_penalty_kcal_per_mol": None,
        "propensity_penalty_second_scale_kcal_per_mol": None,
        "sheet_propensity_delta_kcal_per_mol": None,
        "scale_disagreement": False,
        "structure_label": "computed_from_predicted (DSSP code from Kabsch-Sander energies on an "
                           "AlphaFold model); the OBSERVED UniProt element is reported separately",
        "mechanism": None,
    }
    out.update(PROPENSITY_PROVENANCE)

    if alt_aa not in BETA_BRANCHED:
        out["abstain_reason"] = "alt_aa is not beta-branched (not I, V or T)"
        return out
    if ref_aa in BETA_BRANCHED:
        out["abstain_reason"] = ("ref_aa is already beta-branched, so this is not a branch "
                                 "INTRODUCTION (3,203 of the 3,659 isoleucine-introducing rows)")
        return out
    if not hb.get("available"):
        out["abstain_reason"] = "no hydrogen-bond assignment: " + hb.get("reason", "unknown")
        return out

    # propensities, both scales, never averaged
    out["propensity_penalty_kcal_per_mol"] = _delta(helix_oneil)
    out["propensity_penalty_second_scale_kcal_per_mol"] = _delta(helix_koehl)
    out["sheet_propensity_delta_kcal_per_mol"] = _delta(sheet)
    a, b = out["propensity_penalty_kcal_per_mol"], out["propensity_penalty_second_scale_kcal_per_mol"]
    if a is not None and b is not None and a * b < 0:
        out["scale_disagreement"] = True
        out["scale_disagreement_note"] = (
            "the two experimental helix scales disagree in SIGN for this substitution "
            "(O'Neil & DeGrado %+.2f, Koehl & Levitt %+.2f kcal/mol), so NO DIRECTION IS STATED"
            % (a, b))

    el = hb.get("element")
    code = hb.get("dssp_code")
    if code not in HELICAL_CODES or el is None:
        out["abstain_reason"] = ("residue is not in a hydrogen-bonded helical element "
                                 "(DSSP code %r)" % code)
        out["dssp_code"] = code
        return out
    if el["length"] < MIN_ELEMENT_LENGTH:
        out["abstain_reason"] = ("helical element is %d residues, under the geometric minimum of "
                                 "%d (an alpha-helix needs ~1.5 turns before an i->i+4 backbone "
                                 "hydrogen bond exists)" % (el["length"], MIN_ELEMENT_LENGTH))
        return out
    if el["end_distance"] < MIN_END_DISTANCE:
        out["abstain_reason"] = ("residue is %d from the nearer element end, under the geometric "
                                 "minimum of %d (the first and last turn has no partner backbone "
                                 "on one side)" % (el["end_distance"], MIN_END_DISTANCE))
        return out
    if not hb.get("backbone_hbond_satisfied"):
        out["abstain_reason"] = ("residue's own backbone is not hydrogen-bond satisfied "
                                 "(donates %d, accepts %d): inside a helix by code but not by "
                                 "its own bonds" % (hb["n_backbone_hbonds_donated"],
                                                    hb["n_backbone_hbonds_accepted"]))
        return out

    out["fires"] = True
    out["value"] = 1.0
    out["element_length"] = el["length"]
    out["end_distance"] = el["end_distance"]
    out["dssp_code"] = code
    out["backbone_hbonds"] = {"donated": hb["n_backbone_hbonds_donated"],
                              "accepted": hb["n_backbone_hbonds_accepted"],
                              "strongest_kcal_per_mol": hb["strongest_hbond_kcal_per_mol"]}
    if observed is not None:
        out["observed_uniprot_element"] = observed
        out["agrees_with_observed_helix"] = bool(observed.get("in_element"))
    if ref_aa == "M":
        out["mechanism"] = ("beta-branch introduction OR methionine-specific loss "
                            "(indistinguishable in this panel: 456 of the 468 branch-introducing "
                            "rows are methionine to isoleucine, and methionine's long flexible "
                            "sulfur-terminated side chain is often a buried packing filler, so "
                            "'gained a beta branch', 'lost a sulfur' and 'lost a flexible plug' "
                            "cannot be told apart)")
    else:
        out["mechanism"] = ("a beta-branched side chain's two C-beta substituents restrict "
                            "rotation about the C-alpha-C-beta bond, and in a COILED helix one "
                            "allowed rotation collides with the preceding turn's backbone "
                            "carbonyl")
    if out["scale_disagreement"]:
        out["mechanism"] += " [NO DIRECTION STATED: the two experimental scales disagree in sign]"
    if n_guides is not None and str(n_guides) == "1":
        out["single_guide_warning"] = (
            "this row has one guide RNA and the assay is one-sided (D-045): a near-zero log fold "
            "change cannot be told apart from 'never edited' at an editing-failure rate of about "
            "a third, so a non-fatal reading here is NOT evidence of tolerance")
    return out


# ------------------------------------------------------------------ LAYER 3
def buried_charge_partner(model, canonical_position, ref_aa, alt_aa, rsa=None,
                          criterion="nearest_atom", cutoff_A=SALT_BRIDGE_A,
                          precomputed=None, pae_max=None):
    """A charge introduced at a buried position, checked against a NAMED partner at a MEASURED
    distance.  Fires only on `charge_pair_reversed_into_repulsion`, reachable in this library
    only as glutamate to lysine.
    """
    out = {
        "feature": "buried_charge_partner",
        "applicable": False,
        "fires": False,
        "call": None,
        "criterion": "nearest_heavy_atom_pair_%.1fA" % cutoff_A if criterion == "nearest_atom"
                     else "group_centroid_pair_%.1fA" % cutoff_A,
        "criterion_note": ("the 4 A figure traces to Barlow & Thornton 1983 (ABSTRACT only; full "
                           "text paywalled, NOT-OPENED), which says 'between charged groups'; "
                           "Donald et al. 2011 (FULL) reads it as nearest nitrogen-oxygen atom "
                           "pairs, Kumar & Nussinov as group centroids. The disagreement could "
                           "not be resolved from the origin paper and the two readings disagree "
                           "on 48 of 336 glutamate-to-lysine rows, so BOTH distances are "
                           "returned and the criterion used is named."),
        "partners": [],
        "weak_histidine_partners": [],
        "rsa_predicted": rsa,
        "structure_is_predicted": True,
        "abstain_reason": None,
    }
    if alt_aa not in CHARGE_INTRODUCING:
        out["abstain_reason"] = "alt_aa does not introduce a charge (not D, E, K or R)"
        return out
    if rsa is None:
        out["abstain_reason"] = ("predicted relative solvent accessibility unavailable for this "
                                 "position, so the buried/exposed gate cannot be applied; the "
                                 "whole mechanism is that a buried charge is unscreened")
        return out
    if rsa >= RSA_BURIED:
        out["abstain_reason"] = ("not buried: predicted RSA %.4f >= %.2f. On the surface, water "
                                 "(dielectric ~80) cancels the field and the argument evaporates."
                                 % (rsa, RSA_BURIED))
        return out
    out["applicable"] = True
    if model is None:
        out["call"] = "no_model_for_gene"
        out["abstain_reason"] = "AlphaFold has no model for this gene"
        return out
    if canonical_position is None:
        out["call"] = "no_canonical_position"
        out["abstain_reason"] = ("this screen position has no UniProt counterpart, so it cannot "
                                 "be located in the model built on the canonical accession "
                                 "(PELP1 has 50 such residues; D-300)")
        return out
    idx = model["by_resseq"].get(canonical_position)
    if idx is None:
        out["call"] = "no_model_coverage"
        out["abstain_reason"] = ("canonical position %d is outside the model's %d residues"
                                 % (canonical_position, model["n_residues"]))
        return out
    r = model["residues"][idx]
    if r["aa"] != ref_aa:
        out["call"] = "model_residue_mismatch"
        out["abstain_reason"] = ("model residue at canonical %d is %s, not the expected %s -- the "
                                 "numbering frame is wrong and a wrong frame matches about 1 in 20 "
                                 "by chance (D-300)" % (canonical_position, r["aa"], ref_aa))
        return out
    out["residue_in_model"] = r["resname"]
    out["plddt_site"] = r["bfactor"]

    spec = CHARGED_GROUP.get(r["resname"])
    if not spec:
        out["call"] = "not_measurable_no_side_chain"
        out["abstain_reason"] = (
            "the reference residue %s has no charged side-chain group, so the group that would "
            "form the bridge does not exist in the wild-type model. 378 of the 786 rows of this "
            "class (48.1%%) are glycine references: glycine's side chain is one hydrogen, and a "
            "lysine's terminal nitrogen sits about 6.4 A from its own alpha carbon with four "
            "rotatable bonds deciding the direction. There is nothing to measure."
            % r["resname"])
        out["anchor_atom"] = "CA"
        return out
    q_ref, anchor_names = spec
    anchor_pts = [r["atoms"][n] for n in anchor_names if n in r["atoms"]]
    if not anchor_pts:
        out["call"] = "not_measurable_no_side_chain"
        out["abstain_reason"] = "the charged-group atoms %r are missing from the model" % (anchor_names,)
        return out
    out["anchor_atoms"] = [n for n in anchor_names if n in r["atoms"]]
    out["charge_ref_side_chain"] = q_ref
    q_alt = ONE_LETTER_CHARGE[alt_aa]
    out["charge_alt_side_chain"] = q_alt
    anchor_centroid = _centroid(anchor_pts)

    # burial depth as a continuum, independent of RSA (r(RSA, depth10A) = -0.651, so r^2 = 0.42
    # and more than half the variance is independent)
    # Counted INCLUDING the anchor residue's own heavy atoms, which is what Q4-partner_table.csv
    # did: RNH1 E231K gives 140 within 10 A there and 131 here when self is excluded, and the
    # difference is exactly glutamate's 9 heavy atoms.  Matching it keeps the two comparable.
    for radius in (6.0, 8.0, 10.0):
        n = 0
        rad2 = radius * radius
        for other in model["residues"]:
            for p in other["atoms"].values():
                if _d2(p, anchor_centroid) <= rad2:
                    n += 1
        out["n_heavy_atoms_within_%dA" % int(radius)] = n

    # partners
    for c in model["charged"]:
        if c["idx"] == idx:
            continue
        d_atom = min(_dist(a, b) for a in anchor_pts for b in c["atoms"])
        d_cent = _dist(anchor_centroid, c["centroid"])
        d = d_atom if criterion == "nearest_atom" else d_cent
        if d <= cutoff_A:
            out["partners"].append({
                "resname": c["resname"], "number": c["resseq"], "charge": c["charge"],
                "kind": c["kind"], "d_min_atom_A": round(d_atom, 3),
                "d_centroid_A": round(d_cent, 3), "plddt": c["plddt"]})
    for h in model["his"]:
        if h["idx"] == idx:
            continue
        d_atom = min(_dist(a, b) for a in anchor_pts for b in h["atoms"])
        if d_atom <= cutoff_A:
            out["weak_histidine_partners"].append({
                "resname": "HIS", "number": h["resseq"], "d_min_atom_A": round(d_atom, 3),
                "plddt": h["plddt"],
                "note": "histidine side-chain pKa is near 6.0, so at pH 7.2 most of the "
                        "population is neutral; counting it as a full charge would manufacture "
                        "a partner, so it is excluded from the call"})

    opposite = [p for p in out["partners"] if p["charge"] * q_ref < 0]
    out["n_opposite_to_ref_partners"] = len(opposite)
    out["n_same_sign_as_alt_partners"] = sum(1 for p in out["partners"] if p["charge"] * q_alt > 0)

    # confidence: the PAIR minimum, never the site alone (the site alone calls 162 rows confident
    # at a pLDDT floor of 90 where only 126 survive the pair minimum -- 36 rows, 22%, inflated)
    plddts = [r["bfactor"]] + [p["plddt"] for p in opposite if p["plddt"] is not None]
    plddts = [v for v in plddts if v is not None]
    out["min_plddt_site_and_partners"] = min(plddts) if plddts else None
    if pae_max is None and precomputed:
        v = precomputed.get("pae_max_A_worst_partner") or precomputed.get("pae_max_A_nearest_partner")
        if v not in (None, ""):
            try:
                pae_max = float(v)
            except ValueError:
                pae_max = None
    out["pae_max_A"] = pae_max
    out["pae_note"] = ("AlphaFold predicted aligned error for the specific pair the claim is "
                       "about, rounded to whole angstroms by the database, so 1 A is the "
                       "resolution floor. pLDDT alone does not catch a bad pair: PEX10 E116K and "
                       "PEX6 E221K both clear pLDDT >= 70 with PAE of 9 and 12 A.")
    mp = out["min_plddt_site_and_partners"]
    if mp is None or pae_max is None:
        out["pair_confidence_tier"] = "pae_unavailable" if mp is not None else "no_confidence_data"
    elif mp >= 90 and pae_max <= 2:
        out["pair_confidence_tier"] = "A"
    elif mp >= 70 and pae_max <= 4:
        out["pair_confidence_tier"] = "B"
    elif mp >= 70 and pae_max <= 8:
        out["pair_confidence_tier"] = "C"
    else:
        out["pair_confidence_tier"] = "untrusted"

    if not opposite:
        out["call"] = "no_partner_found"
        out["abstain_reason"] = (
            "NO PARTNER IN THIS SINGLE-CHAIN PREDICTED MODEL -- which is NOT the same as no salt "
            "bridge. The models are monomers; 24 of 114 such glutamate-to-lysine rows (21.1%) sit "
            "at an annotated protein-protein interface against 8.1% of the partner-found rows, a "
            "2.6x enrichment, and Jumper et al. 2021 (FULL) names the failure: 'AlphaFold is much "
            "weaker for proteins that have few intra-chain or homotypic contacts compared to the "
            "number of heterotypic contacts'.")
        return out
    if q_alt * q_ref < 0:
        out["call"] = "charge_pair_reversed_into_repulsion"
        out["mechanism"] = (
            "the reference %s's charged group (%+d) is paired with %s at %.2f A by the %s "
            "criterion; replacing it with %s (%+d) turns that attraction into a repulsion "
            "between two like charges, buried, where the effective dielectric constant is near "
            "4-10 instead of water's ~80, so there is no water to screen it"
            % (r["resname"], q_ref,
               ", ".join("%s%d" % (p["resname"], p["number"]) for p in opposite),
               min(p["d_min_atom_A"] for p in opposite), out["criterion"],
               THREE[alt_aa], q_alt))
        if out["pair_confidence_tier"] in ("A", "B"):
            out["fires"] = True
        else:
            out["abstain_reason"] = (
                "the call is made but NOT fired: pair confidence tier %r. Firing requires tier A "
                "(pair pLDDT >= 90 and PAE <= 2 A) or B (pair pLDDT >= 70 and PAE <= 4 A). These "
                "thresholds are conventions, not tuned against any outcome."
                % out["pair_confidence_tier"])
    elif q_alt == 0:
        out["call"] = "charge_pair_destroyed"
        out["abstain_reason"] = ("out of scope for this layer, which handles charge INTRODUCTION; "
                                 "the branch is kept because the same code must later serve the "
                                 "3,737 charge-loss rows (D->N, E->Q; D-015)")
    else:
        out["call"] = "charge_pair_retained_geometry_altered"
        out["abstain_reason"] = (
            "the partner's attraction survives because %s and %s carry the same sign; only the "
            "geometry changes. Arginine's flat guanidinium grips a carboxylate with two hydrogen "
            "bonds in a six-atom ring and lysine's single ammonium nitrogen cannot, which is a "
            "real but much weaker defect, and this rule has no calibration for it."
            % (r["resname"], THREE[alt_aa]))
    out["limits"] = [
        "pLDDT is a backbone (lDDT-C-alpha) confidence and does not score the side-chain rotamer "
        "this call depends on",
        "monomer model: a partner on another chain cannot be seen",
        "no electrostatic energy, desolvation free energy, pKa shift or dielectric model was "
        "computed; 'repulsion' is a sign argument about two formal charges",
    ]
    return out


# ------------------------------------------------------------------ the skill
def sidechain_environment(gene, position, alt_aa, ref_aa=None, canonical_position=None,
                          rsa=None, n_guides=None, uniprot_accession=None,
                          pdb_dir=PDB_DIR_DEFAULT, criterion="nearest_atom",
                          cutoff_A=SALT_BRIDGE_A, for_mechanism=True):
    """Answer one amino-acid change.  See the module docstring for what this is and is not.

    `position` is the SCREEN numbering.  The canonical position is resolved from
    features/residue_features.csv, never assumed equal, because four genes are not UniProt
    canonical (D-300) and the AlphaFold models are built on the canonical accession.
    """
    alt_aa = (alt_aa or "").strip().upper()
    ref_aa = (ref_aa or "").strip().upper() or None
    position = int(position)
    notes = []
    rows = screen_rows().get((gene, str(position)), [])
    if rows:
        row = rows[0]
        if ref_aa and row["ref_aa"] != ref_aa:
            notes.append("CALLER'S ref_aa %s disagrees with the screen's %s at %s %d; the "
                         "screen's value is used" % (ref_aa, row["ref_aa"], gene, position))
        ref_aa = row["ref_aa"]
        if canonical_position is None and row["canonical_position"]:
            canonical_position = int(float(row["canonical_position"]))
        if rsa is None and row["rsa"]:
            rsa = float(row["rsa"])
        if n_guides is None:
            n_guides = row["n_guides"]
        uniprot_accession = uniprot_accession or row["uniprot_accession"]
        numbering_source = "features/residue_features.csv canonical_position"
    else:
        numbering_source = "NOT IN THE SCREEN TABLE"
        notes.append(
            "(%s, %d) is not a measured position in features/residue_features.csv, so the "
            "canonical numbering could not be verified. The AlphaFold models are built on the "
            "UniProt canonical accession and four genes are NOT canonical (BRCA1 P38398-7, "
            "HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396; D-300), so for those four the "
            "screen position and the canonical position differ by a real offset." % (gene, position))
        if canonical_position is None:
            if gene in ("BRCA1", "HNRNPU", "NF1", "PELP1"):
                return {"gene": gene, "position": position, "alt_aa": alt_aa,
                        "applicable": False,
                        "error": "refusing to answer: %s is not UniProt canonical (D-300) and "
                                 "this position is not in the screen table, so no verified "
                                 "canonical_position exists. Pass canonical_position explicitly."
                                 % gene,
                        "notes": notes}
            canonical_position = position
            notes.append("assuming canonical_position == position for %s" % gene)

    model = load_model(gene, pdb_dir)
    if ref_aa is None and model is not None:
        i = model["by_resseq"].get(canonical_position)
        if i is not None:
            ref_aa = model["residues"][i]["aa"]
            notes.append("ref_aa taken from the PREDICTED model's sequence, not from the screen")
    ref_aa = ref_aa or "?"

    hb = hbond_environment(model, canonical_position)
    observed = (observed_element_at(uniprot_accession, canonical_position, "Helix")
                if uniprot_accession and canonical_position is not None else None)
    pre = partner_table().get((gene, str(position), ref_aa, alt_aa))
    l2 = beta_branch_in_hbonded_element(hb, ref_aa, alt_aa, n_guides=n_guides,
                                        observed=observed, for_mechanism=for_mechanism)
    l3 = buried_charge_partner(model, canonical_position, ref_aa, alt_aa, rsa=rsa,
                               criterion=criterion, cutoff_A=cutoff_A, precomputed=pre)

    in_domain = (alt_aa == "I") or (alt_aa in CHARGE_INTRODUCING and rsa is not None
                                    and rsa < RSA_BURIED)
    cannot_evaluate = []
    if not hb.get("available"):
        cannot_evaluate.append("backbone hydrogen bonds: " + hb.get("reason", ""))
    if l2.get("abstain_reason"):
        cannot_evaluate.append("beta-branch layer: " + l2["abstain_reason"])
    if l3.get("abstain_reason"):
        cannot_evaluate.append("buried-charge layer: " + l3["abstain_reason"])
    cannot_evaluate.append(
        "protein-protein interface as a mechanism class: OUT OF SCOPE. An annotated interface is "
        "enriched among fatal missense rows at only 1.15x against 2.29x for a buried polar group, "
        "over 2,181 fatal and 11,878 non-fatal rows (D-306), and a named partner protein bought as "
        "an assay is Track 3's territory.")
    cannot_evaluate.append(
        "side-chain rotamer accuracy: NOT GUARANTEED by a predicted model. pLDDT scores the alpha "
        "carbon only; layer 3 depends on atoms three to four rotatable bonds away. Layer 1 uses "
        "backbone atoms only and does not have this problem.")
    cannot_evaluate.append(
        "whether a non-firing change is TOLERATED: the assay is one-sided (D-045), so a near-zero "
        "log fold change is ambiguous between tolerated and never edited at an editing-failure "
        "rate of about a third.")

    # An ORDERING by how much of the mechanism the geometry actually pins down.  Not a fitted
    # score: no log fold change was read in choosing these three numbers.
    if l3.get("fires"):
        score, confidence, mech = 1.0, "tier_" + l3["pair_confidence_tier"], l3["mechanism"]
    elif l3.get("call") == "charge_pair_reversed_into_repulsion":
        score, confidence, mech = 0.6, "called_but_not_fired_" + l3["pair_confidence_tier"], l3["mechanism"]
    elif l2.get("fires"):
        score, confidence, mech = 0.3, "low (shipped negative result, +0.0024 MCC)", l2["mechanism"]
    else:
        score, confidence, mech = 0.0, "none", None

    return {
        "skill": "sidechain_environment",
        "track": "Track 1 - data-agnostic first principles",
        "gene": gene, "position": position, "canonical_position": canonical_position,
        "ref_aa": ref_aa, "alt_aa": alt_aa,
        "numbering_source": numbering_source,
        "uniprot_accession": uniprot_accession,
        "model_entry": os.path.basename(model["path"]) if model else None,
        "in_applicability_domain": bool(in_domain),
        "fires": bool(l3.get("fires") or l2.get("fires")),
        "mechanism": mech,
        "damage_order_score": score,
        "damage_order_score_meaning": (
            "an ORDERING by how firmly the geometry pins the mechanism down, 0 to 1, NOT a fitted "
            "predictor and NOT a probability. 1.0 = buried charge reversal with a named partner at "
            "tier A/B confidence; 0.6 = the same call at lower pair confidence; 0.3 = the "
            "beta-branch rule, which is a MEASURED NEGATIVE RESULT (+0.0024 MCC) and is never "
            "evidence on its own; 0.0 = nothing this layer can see. No log fold change was read in "
            "choosing these numbers."),
        "confidence": confidence,
        "layer1_hbond_environment": hb,
        "layer2_beta_branch_in_hbonded_element": l2,
        "layer3_buried_charge_partner": l3,
        "observed_uniprot_helix_element": observed,
        "structure_is_predicted": True,
        "cannot_evaluate": cannot_evaluate,
        "notes": notes,
        "score_against_ceiling": (
            "NONE. CORRECTED 2026-12-10 (D-559): ffff-val, the validation box, EXISTS and has since "
            "tick 9, with targets EEF2, NF1 and FBXO42. This field previously said it did not exist "
            "and that building it blocked all skill tuning - true when written, stale for over 450 "
            "ticks. The reason no number is quoted here is simply that THIS skill has not been "
            "scored against it, so no number is quoted against "
            "the +0.441 POOLED ceiling (D-030) or the +0.7578 POOLED replicate ceiling (D-057). "
            "Nothing here was tuned against ffff-proto5 and its private/ was not read."),
    }


# ------------------------------------------------------------------ census / holdout / selftest
def _missense_rows():
    out = []
    with open(FEATURES_CSV, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["is_stop_gain"].strip().lower() in ("true", "1", "yes"):
                continue
            if row["alt_aa"] == "*" or row["ref_aa"] == "*":
                continue
            out.append(row)
    return out


def census(pdb_dir=PDB_DIR_DEFAULT, verbose=True):
    """Applicability and firing counts over the missense rows, with the measure that made them."""
    rows = _missense_rows()
    n = len(rows)
    ile = [r for r in rows if r["alt_aa"] == "I"]
    charge = [r for r in rows if r["alt_aa"] in CHARGE_INTRODUCING
              and r["rsa"] and float(r["rsa"]) < RSA_BURIED]
    domain = {(r["gene"], r["position"], r["ref_aa"], r["alt_aa"], r["editor"], r["cell_line"])
              for r in ile} | {
             (r["gene"], r["position"], r["ref_aa"], r["alt_aa"], r["editor"], r["cell_line"])
              for r in charge}
    types = sorted({r["ref_aa"] + ">" + r["alt_aa"] for r in ile + charge})
    all_types = sorted({r["ref_aa"] + ">" + r["alt_aa"] for r in rows})
    res = {
        "measure": "rows of features/residue_features.csv with is_stop_gain false and neither "
                   "amino acid '*'; one change appears up to 6 times (2 editors x 5 cell lines), "
                   "so rows and distinct changes are both reported",
        "missense_rows": n,
        "isoleucine_introduction_rows": len(ile),
        "buried_charge_introduction_rows": len(charge),
        "applicability_domain_rows": len(domain),
        "applicability_domain_fraction": round(len(domain) / float(n), 4),
        "substitution_types_in_domain": len(types),
        "substitution_types_total": len(all_types),
        "types_in_domain": types,
        "valine_introduction_rows": sum(1 for r in rows if r["alt_aa"] == "V"),
        "proline_introduction_rows": sum(1 for r in rows if r["alt_aa"] == "P"),
        "already_beta_branched_among_ile_rows": sum(1 for r in ile if r["ref_aa"] in BETA_BRANCHED),
    }
    # firing counts: run the two layers over the domain
    fired2, fired3, called3, err = [], [], [], {}
    for r in sorted(ile + charge, key=lambda x: x["gene"]):
        try:
            a = sidechain_environment(r["gene"], int(r["position"]), r["alt_aa"],
                                      ref_aa=r["ref_aa"], pdb_dir=pdb_dir)
        except Exception as e:                       # noqa: BLE001
            err[r["gene"]] = "%s: %s" % (type(e).__name__, e)
            continue
        k = (r["gene"], r["position"], r["ref_aa"], r["alt_aa"])
        if a["layer2_beta_branch_in_hbonded_element"]["fires"]:
            fired2.append(k)
        if a["layer3_buried_charge_partner"].get("fires"):
            fired3.append(k)
        if a["layer3_buried_charge_partner"].get("call") == "charge_pair_reversed_into_repulsion":
            called3.append(k)
    res["layer2_fired_rows"] = len(fired2)
    res["layer2_fired_distinct_changes"] = len(set(fired2))
    res["layer2_fired_genes"] = sorted({k[0] for k in fired2})
    res["layer3_reversed_call_rows"] = len(called3)
    res["layer3_reversed_call_distinct_changes"] = len(set(called3))
    res["layer3_fired_rows_tier_A_or_B"] = len(fired3)
    res["layer3_fired_distinct_changes"] = len(set(fired3))
    res["layer3_fired_genes"] = sorted({k[0] for k in fired3})
    res["errors"] = err
    res["what_this_does_not_cover"] = (
        "these are counts of rows the layers CAN speak about and rows they fire on. They are NOT "
        "hit rates: no log fold change was read to produce any of them. BRCA2 has no AlphaFold "
        "model and contributes nothing, which is a coverage gap and not a negative result; NF1's "
        "model covers only its first 593 canonical positions.")
    if verbose:
        print(json.dumps(res, indent=1))
    return res


def holdout(pdb_dir=PDB_DIR_DEFAULT, verbose=True):
    """Fatal rate inside and outside each layer's firing set, on the 8 NON-test-box genes only.

    THIS IS NOT A VALIDATION SCORE.  ffff-val does not exist.  These eight genes are the panel
    genes that are not among ffff-proto5's 39, so the measurement is leak-free with respect to the
    test box, but it is small and a zero in it is a property of the sample size.
    """
    rows = [r for r in _missense_rows() if r["gene"] in NON_TESTBOX_GENES]
    dom = [r for r in rows
           if r["alt_aa"] == "I" or (r["alt_aa"] in CHARGE_INTRODUCING and r["rsa"]
                                     and float(r["rsa"]) < RSA_BURIED)]
    # the fatal cut used by this project's baseline: strongly negative log fold change
    def fatal(r):
        try:
            return float(r["lfc_mean"]) <= -1.0
        except (TypeError, ValueError):
            return False
    fired, notfired = [], []
    calls, l2_abstain = {}, {}
    for r in dom:
        a = sidechain_environment(r["gene"], int(r["position"]), r["alt_aa"],
                                  ref_aa=r["ref_aa"], pdb_dir=pdb_dir)
        (fired if a["fires"] else notfired).append(r)
        c = a["layer3_buried_charge_partner"].get("call") or "layer3_not_applicable"
        calls[c] = calls.get(c, 0) + 1
        if a["layer2_beta_branch_in_hbonded_element"]["abstain_reason"]:
            k = a["layer2_beta_branch_in_hbonded_element"]["abstain_reason"].split("(")[0].strip()
            l2_abstain[k] = l2_abstain.get(k, 0) + 1
    def rate(group):
        if not group:
            return None
        return round(sum(1 for r in group if fatal(r)) / float(len(group)), 4)
    res = {
        "THIS_IS_NOT_A_VALIDATION_SCORE": (
            "ffff-val does not exist (BACKLOG). These are the 8 panel genes NOT among "
            "ffff-proto5's 39, so the subset is leak-free with respect to the test box. No "
            "constant in the skill was chosen by looking at any of these numbers."),
        "genes": list(NON_TESTBOX_GENES),
        "fatal_definition": "lfc_mean <= -1.0, the project's own strong-negative cut; the assay is "
                            "ONE-SIDED so the complement is 'not strongly negative', NOT 'tolerated'",
        "missense_rows_in_these_genes": len(rows),
        "rows_in_applicability_domain": len(dom),
        "fired_rows": len(fired), "fired_fatal_rate": rate(fired),
        "not_fired_rows": len(notfired), "not_fired_fatal_rate": rate(notfired),
        "base_fatal_rate_these_genes": rate(rows),
        # Why the fired count is what it is, measured a second way: the breakdown of calls and
        # abstentions inside this subset.  A zero fired count with these counts beside it says
        # "the rule has no reach in these eight genes", not "the rule found nothing wrong".
        "layer3_call_breakdown_in_subset": calls,
        "layer2_abstain_breakdown_in_subset": l2_abstain,
        "why_the_fired_count_is_what_it_is": (
            "measured a second way: the 16 genes layer 3 fires in and the 7 layer 2 fires in "
            "(see --census) contain NONE of these eight. So a zero here is a property of which "
            "genes the two rules can reach, not a measurement of whether they are right. Reporting "
            "the zero alone would be the exact error this project corrected on 2026-12-01: one "
            "measure's zero is not an absence."),
        "what_this_does_not_cover": (
            "with this few rows a difference or a zero is a property of the sample size. It is "
            "also a pooled comparison across genes and substitution types, and this project "
            "retracted nine conclusions that were exactly that kind of composition artefact "
            "(D-036 to D-040). It is reported as a sanity check, not as a result."),
    }
    if verbose:
        print(json.dumps(res, indent=1))
    return res


def selftest(pdb_dir=PDB_DIR_DEFAULT):
    """Tests that must pass.  Prints PASS/FAIL per test and exits non-zero on any failure."""
    ks = _ks()
    fails = []

    def check(name, ok, detail=""):
        print(("PASS  " if ok else "FAIL  ") + name + (("  -- " + detail) if detail else ""))
        if not ok:
            fails.append(name)

    # 1. the grid-hashed hydrogen-bond search is identical to the reference scan
    res = read_pdb_all_atoms(os.path.join(pdb_dir, "BAX.pdb"))
    ks.assign_hydrogens(res, force_all=False)
    ref = ks.all_hbond_energies(res, allow_proline=False)
    fast = hbond_energies_gridded(res, allow_proline=False)
    as_set = lambda e: {(d, a, v) for d, lst in e.items() for a, v in lst}      # noqa: E731
    best = lambda e: {d: lst[0] for d, lst in e.items()}                        # noqa: E731
    check("1 grid hash == reference pair scan (BAX, %d residues)" % len(res),
          as_set(ref) == as_set(fast) and best(ref) == best(fast),
          "donors ref=%d fast=%d, bonds ref=%d fast=%d; compared as sets of "
          "(donor, acceptor, energy) because the two enumeration orders break an exact energy "
          "tie differently far above the -0.5 cutoff. Does NOT check that either implementation "
          "matches the real DSSP program, which is not installed here."
          % (len(ref), len(fast), len(as_set(ref)), len(as_set(fast))))

    # 2. the assignment finds a helical protein helical.  BAX is an all-alpha BCL-2 fold.
    m = load_model("BAX", pdb_dir)
    frac_h = sum(1 for c in m["ss"] if c in HELICAL_CODES) / float(len(m["ss"]))
    check("2 BAX (all-alpha BCL-2 fold) is majority helical by Kabsch-Sander",
          frac_h > 0.5, "helical fraction %.3f" % frac_h)

    # 3. the computed helix assignment agrees with the OBSERVED UniProt elements more often than
    #    chance.  This is the independent-witness check: UniProt elements are curator-transferred
    #    from PDB structures (ECO:0007829), the DSSP codes here are computed from predicted
    #    coordinates.  It does NOT validate either one.
    agree = tot = obs_h = comp_h = 0
    for row in _missense_rows():
        acc, cp = row["uniprot_accession"], row["canonical_position"]
        if not acc or not cp:
            continue
        mm = load_model(row["gene"], pdb_dir)
        if mm is None:
            continue
        i = mm["by_resseq"].get(int(float(cp)))
        if i is None:
            continue
        o = observed_element_at(acc, int(float(cp)), "Helix")
        if o["coverage_status"] != "observed" and not o["in_element"]:
            if o["coverage_status"] == "accession_has_no_elements":
                continue
        c = mm["ss"][i] in HELICAL_CODES
        tot += 1
        obs_h += 1 if o["in_element"] else 0
        comp_h += 1 if c else 0
        agree += 1 if (o["in_element"] == c) else 0
    acc_rate = agree / float(tot) if tot else 0.0
    check("3 computed DSSP helix vs OBSERVED UniProt helix, %d rows" % tot,
          acc_rate > 0.6,
          "agreement %.4f; observed-helix %.4f, computed-helix %.4f. Does NOT validate either "
          "assignment: UniProt's elements are curator-transferred from experimental structures "
          "and cover only part of each protein, the computed codes come from a PREDICTED model, "
          "and disagreement can be either one being wrong or real helix fraying at the ends."
          % (acc_rate, obs_h / float(tot or 1), comp_h / float(tot or 1)))

    # 4. layer 3 numbering: the model residue must equal ref_aa on every row of the precomputed
    #    786-row class.  A wrong frame matches about 1 in 20 by chance, so this has no middle.
    bad = []
    with open(PARTNER_CSV, newline="", encoding="utf-8") as fh:
        pt = list(csv.DictReader(fh))
    for row in pt:
        mm = load_model(row["gene"], pdb_dir)
        if mm is None:
            bad.append((row["gene"], "no_model"))
            continue
        i = mm["by_resseq"].get(int(float(row["canonical_position"])))
        if i is None:
            bad.append((row["gene"], row["canonical_position"], "not_in_model"))
        elif mm["residues"][i]["aa"] != row["ref_aa"]:
            bad.append((row["gene"], row["canonical_position"],
                        mm["residues"][i]["aa"], row["ref_aa"]))
    check("4 model residue == ref_aa on all %d rows of the buried-charge class" % len(pt),
          not bad, "mismatches: %r" % (bad[:5],))

    # 5. glycine references must abstain, never fire
    gly = [r for r in pt if r["ref_aa"] == "G"]
    bad5 = []
    for row in gly[:40]:
        a = sidechain_environment(row["gene"], int(row["position"]), row["alt_aa"],
                                  ref_aa="G", pdb_dir=pdb_dir)
        l3 = a["layer3_buried_charge_partner"]
        if l3.get("fires") or l3.get("call") != "not_measurable_no_side_chain":
            bad5.append((row["gene"], row["position"], l3.get("call")))
    check("5 glycine reference abstains with not_measurable_no_side_chain (%d of %d sampled)"
          % (min(40, len(gly)), len(gly)), not bad5, "%r" % (bad5[:5],))

    # 6. the firing call is reachable only from glutamate to lysine in this library
    calls = {}
    for row in pt:
        a = sidechain_environment(row["gene"], int(row["position"]), row["alt_aa"],
                                  ref_aa=row["ref_aa"], pdb_dir=pdb_dir)
        if a["layer3_buried_charge_partner"].get("call") == "charge_pair_reversed_into_repulsion":
            calls[row["ref_aa"] + ">" + row["alt_aa"]] = calls.get(
                row["ref_aa"] + ">" + row["alt_aa"], 0) + 1
    check("6 charge_pair_reversed_into_repulsion reachable only as E>K",
          set(calls) == {"E>K"}, "%r" % (calls,))

    # 7. valine is never introduced, so layer 2's rule can never be checked in reverse
    nv = sum(1 for r in _missense_rows() if r["alt_aa"] == "V")
    npro = sum(1 for r in _missense_rows() if r["alt_aa"] == "P")
    check("7 valine introduced 0 times and proline 0 times (measure: alt_aa over missense rows)",
          nv == 0 and npro == 0, "valine %d, proline %d" % (nv, npro))

    # 8. no label leakage: the skill must never read an outcome column except in holdout(),
    #    which is explicitly labelled and never feeds a constant
    lines = open(os.path.abspath(__file__), encoding="utf-8").read().split("\n")
    starts = [i for i, l in enumerate(lines) if l.startswith("def ")]
    inside, leaks = False, []
    for i, line in enumerate(lines):
        if i in starts:
            inside = line.startswith("def holdout(")
        if inside or line.lstrip().startswith("#"):
            continue
        # assembled from pieces so the token list is not itself a hit
        for tok in [p + q for p, q in (("l", "fc_mean"), ("l", "fc_min"), ("l", "fc_max"),
                                       ("l", "fc_sd"), ("is_", "fatal"), ("ground_", "truth"))]:
            if tok in line and "no outcome column" not in line:
                leaks.append((i + 1, tok))
    check("8 no outcome column read outside holdout() (%d defs scanned)" % len(starts),
          not leaks,
          "%r. Does NOT prove the skill is label-free: it checks column names, not that a "
          "constant was chosen without looking at an outcome. That claim rests on every constant "
          "being traceable to a primary record or to geometry, which GROUNDING in the docstring "
          "states one by one." % (leaks,))

    # 9. a worked case end to end: BAX M20I, a methionine-to-isoleucine in a helical protein
    a = sidechain_environment("BAX", 20, "I", pdb_dir=pdb_dir)
    l2 = a["layer2_beta_branch_in_hbonded_element"]
    check("9 BAX M20I returns a complete layer-2 record",
          l2["verdict"].startswith("NEGATIVE") and l2["measured_increment_mcc"] == 0.0024
          and l2["helix_scale_host_system"].startswith("designed"),
          "fires=%s penalty=%s disagreement=%s" % (l2["fires"],
                                                   l2["propensity_penalty_kcal_per_mol"],
                                                   l2["scale_disagreement"]))

    # 10. a worked case for layer 3 against the precomputed table's own answer
    a = sidechain_environment("RNH1", 231, "K", pdb_dir=pdb_dir)
    l3 = a["layer3_buried_charge_partner"]
    check("10 RNH1 E231K is charge_pair_reversed_into_repulsion with a named partner",
          l3["call"] == "charge_pair_reversed_into_repulsion" and l3["partners"],
          "partners=%r tier=%s" % ([(p["resname"], p["number"], p["d_min_atom_A"])
                                    for p in l3["partners"]], l3["pair_confidence_tier"]))

    # 11. M->I and A->I must flag the sign disagreement between the two experimental scales
    d1 = beta_branch_in_hbonded_element({"available": True, "dssp_code": "-", "element": None},
                                        "M", "I")
    d2 = beta_branch_in_hbonded_element({"available": True, "dssp_code": "-", "element": None},
                                        "A", "I")
    check("11 M>I and A>I flag scale_disagreement and state no direction",
          d1["scale_disagreement"] and d2["scale_disagreement"],
          "M>I %s/%s, A>I %s/%s" % (d1["propensity_penalty_kcal_per_mol"],
                                    d1["propensity_penalty_second_scale_kcal_per_mol"],
                                    d2["propensity_penalty_kcal_per_mol"],
                                    d2["propensity_penalty_second_scale_kcal_per_mol"]))

    # 12. every answer carries the predicted label and the interface/rotamer exclusions
    a = sidechain_environment("BAX", 20, "I", pdb_dir=pdb_dir)
    txt = json.dumps(a)
    check("12 every answer labels the structure predicted and names both silences",
          a["structure_is_predicted"] is True
          and any("interface" in c for c in a["cannot_evaluate"])
          and any("rotamer" in c for c in a["cannot_evaluate"])
          and "1.15x" in txt and "2.29x" in txt,
          "")

    print("\n%d of %d tests passed." % (12 - len(fails), 12))
    if fails:
        print("FAILED: " + ", ".join(fails))
        return 1
    return 0


# ------------------------------------------------------------------ CLI
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--gene")
    p.add_argument("--position", type=int)
    p.add_argument("--alt", help="the substituted (replacement) amino acid, one letter")
    p.add_argument("--ref", help="the reference amino acid; resolved from the screen table if omitted")
    p.add_argument("--canonical-position", type=int, default=None)
    p.add_argument("--criterion", choices=("nearest_atom", "centroid"), default="nearest_atom")
    p.add_argument("--cutoff", type=float, default=SALT_BRIDGE_A)
    p.add_argument("--pdb-dir", default=PDB_DIR_DEFAULT)
    p.add_argument("--selftest", action="store_true")
    p.add_argument("--census", action="store_true")
    p.add_argument("--holdout", action="store_true")
    a = p.parse_args(argv)
    if a.selftest:
        return selftest(a.pdb_dir)
    if a.census:
        census(a.pdb_dir)
        return 0
    if a.holdout:
        holdout(a.pdb_dir)
        return 0
    if not (a.gene and a.position and a.alt):
        p.error("need --gene, --position and --alt (or --selftest / --census / --holdout)")
    print(json.dumps(sidechain_environment(
        a.gene, a.position, a.alt, ref_aa=a.ref, canonical_position=a.canonical_position,
        pdb_dir=a.pdb_dir, criterion=a.criterion, cutoff_A=a.cutoff), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
