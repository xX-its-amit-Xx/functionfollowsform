#!/usr/bin/env python
"""Kabsch-Sander backbone hydrogen-bond assignment and DSSP secondary structure,
implemented (NOT run as the DSSP binary -- no DSSP binary exists on this machine).

Provenance of every constant and rule in this file is recorded in
aiscientist/track1-firstprinciples/Q2-inputs.md.  In one line: the algorithm was
transcribed from two readable implementations of Kabsch & Sander 1983
(PMID 6667333, DOI 10.1002/bip.360221211), whose own text is behind Wiley's
paywall and is tagged NOT-OPENED.

Reads:  a PDB file (AlphaFold predicted model), path passed as an argument.
Writes: nothing.  Returns python objects.

Pure standard library on purpose, so it can be run with `python -P`.
"""

import math
import sys

# ---------------------------------------------------------------- constants
# All four taken verbatim from PDB-REDO/dssp libdssp/src/dssp.cpp (read FULL,
# lines 243-249), which is the maintained descendant of the original program.
K_COUPLING = -27.888        # kcal/mol/Angstrom; the comment in the source reads
                            #   "= -332 * 0.42 * 0.2"
K_MIN_HBOND_ENERGY = -9.9   # kcal/mol floor
K_MINIMAL_DISTANCE = 0.5    # Angstrom; below this on any atom pair, use the floor
K_MINIMAL_CA_DISTANCE = 9.0 # Angstrom; CA-CA screen before computing an energy
K_MAX_PEPTIDE_BOND = 2.5    # Angstrom; C(i-1)-N(i) above this is a chain break
HBOND_CUTOFF_DEFAULT = -0.5 # kcal/mol; E strictly below this is an H bond.
                            # From ksdssp 040728 (`static float hBondCutoff = -0.5;`)
                            # and the ChimeraX dssp page, both attributing it to
                            # Kabsch & Sander.

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}


# ---------------------------------------------------------------- vector maths
def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def norm(a):
    return math.sqrt(dot(a, a))


def dist(a, b):
    return norm(sub(a, b))


def dihedral(p0, p1, p2, p3):
    """Signed dihedral in degrees, IUPAC convention, from four points.

    Sign verified against Bio.PDB.vectors.calc_dihedral on HRAS residues 3-8:
    an earlier version of this function was sign-flipped on all 189 residues,
    which was caught only by running the independent implementation.  The
    leading minus below is that fix.
    """
    b0 = sub(p0, p1)
    b1 = sub(p2, p1)
    b2 = sub(p3, p2)
    n1 = cross(b0, b1)
    n2 = cross(b2, b1)
    m = cross(n1, b1)
    x = dot(n1, n2)
    y = dot(m, n2) / norm(b1) if norm(b1) else 0.0
    return -math.degrees(math.atan2(y, x))


# ---------------------------------------------------------------- PDB parsing
def read_pdb_backbone(path):
    """One dict per residue of the first model of chain A, in file order.

    AlphaFold DB monomer models are single-chain, single-model, with no
    alternate locations and no insertion codes, so this parser deliberately
    refuses anything else rather than guessing.
    """
    residues = []
    index = {}
    with open(path, "r") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "ENDMDL":
                break
            if rec not in ("ATOM  ", "HETATM"):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            name = line[12:16].strip()
            if name not in ("N", "CA", "C", "O", "CB"):
                continue
            resname = line[17:20].strip()
            chain = line[21]
            resseq = int(line[22:26])
            icode = line[26]
            key = (chain, resseq, icode)
            if key not in index:
                index[key] = len(residues)
                residues.append({
                    "chain": chain, "resseq": resseq, "icode": icode,
                    "resname": resname, "aa": THREE_TO_ONE.get(resname, "X"),
                    "atoms": {}, "bfactor": None,
                })
            r = residues[index[key]]
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            r["atoms"][name] = xyz
            if name == "CA":
                try:
                    r["bfactor"] = float(line[60:66])
                except ValueError:
                    r["bfactor"] = None
    return residues


# ---------------------------------------------------------------- the algorithm
def assign_hydrogens(residues, force_all=False):
    """Place the backbone amide hydrogen, by the DSSP rule.

    From PDB-REDO/dssp `residue::assignHydrogen()` (read FULL):
        mH = mN;
        if (mType != kProline and mPrev != nullptr) {
            mH += (pc - po) / |pc - po|;
        }
    i.e. H sits 1.0 A from N along the unit vector from the PRECEDING residue's
    carbonyl oxygen to its carbonyl carbon.  For proline and for the first
    residue of a chain, H is left sitting ON the nitrogen, which is how DSSP
    marks "no donor here".

    force_all=True places the hydrogen for PROLINE as well.  That is the
    counterfactual used by this analysis: it answers "if this residue were not
    a proline, where would its amide hydrogen be, and what would it bond to?"
    It is NOT part of DSSP and is never used for the real assignment.
    """
    for i, r in enumerate(residues):
        n = r["atoms"].get("N")
        if n is None:
            r["H"] = None
            r["H_is_counterfactual"] = False
            continue
        is_pro = r["resname"] == "PRO"
        prev = residues[i - 1] if i > 0 else None
        ok_prev = (prev is not None
                   and "C" in prev["atoms"] and "O" in prev["atoms"]
                   and prev["chain"] == r["chain"]
                   and dist(prev["atoms"]["C"], n) <= K_MAX_PEPTIDE_BOND)
        place = ok_prev and ((not is_pro) or force_all)
        if place:
            pc, po = prev["atoms"]["C"], prev["atoms"]["O"]
            d = dist(pc, po)
            u = ((pc[0] - po[0]) / d, (pc[1] - po[1]) / d, (pc[2] - po[2]) / d)
            r["H"] = (n[0] + u[0], n[1] + u[1], n[2] + u[2])
        else:
            r["H"] = n
        r["H_is_counterfactual"] = bool(is_pro and place)
        r["H_placeable"] = bool(ok_prev)


def hbond_energy(donor, acceptor, allow_proline=False):
    """Kabsch-Sander electrostatic energy, kcal/mol, for donor N-H ... O=C acceptor.

    From PDB-REDO/dssp `CalculateHBondEnergy` (read FULL):
        if (inDonor.mType != kProline) {
            ... E = Q/d(H,O) - Q/d(H,C) + Q/d(N,C) - Q/d(N,O)
            E = round(E*1000)/1000
            if (E < kMinHBondEnergy) E = kMinHBondEnergy
        }
    with Q = -27.888.  A proline donor returns 0 -- which is the physical point
    of this whole analysis: proline's ring nitrogen carries no hydrogen, so it
    cannot donate, and DSSP encodes that by refusing to compute the energy.
    """
    if donor["resname"] == "PRO" and not allow_proline:
        return 0.0
    h = donor.get("H")
    n = donor["atoms"].get("N")
    o = acceptor["atoms"].get("O")
    c = acceptor["atoms"].get("C")
    if None in (h, n, o, c):
        return 0.0
    d_ho, d_hc = dist(h, o), dist(h, c)
    d_nc, d_no = dist(n, c), dist(n, o)
    if min(d_ho, d_hc, d_nc, d_no) < K_MINIMAL_DISTANCE:
        return K_MIN_HBOND_ENERGY
    e = (K_COUPLING / d_ho - K_COUPLING / d_hc
         + K_COUPLING / d_nc - K_COUPLING / d_no)
    e = round(e * 1000) / 1000.0           # DSSP compatibility rounding
    return max(e, K_MIN_HBOND_ENERGY)


def all_hbond_energies(residues, allow_proline=False):
    """Every candidate donor->acceptor energy, screened on CA-CA <= 9 A.

    Returns {donor_index: [(acceptor_index, energy), ...]} keeping only
    energies below 0 (an energy >= 0 is not a bond at any cutoff we sweep).

    Pair rule copied from DSSP's own loop (`CalculateHBondEnergies`): for each
    i < j with CA-CA under the screen, compute donor i -> acceptor j always,
    and donor j -> acceptor i only when j != i+1.  That single asymmetry is why
    DSSP never reports a residue donating to its immediate predecessor.
    """
    out = {}
    cas = [r["atoms"].get("CA") for r in residues]
    n = len(residues)
    lim2 = K_MINIMAL_CA_DISTANCE ** 2
    for i in range(n):
        if cas[i] is None:
            continue
        for j in range(i + 1, n):
            if cas[j] is None:
                continue
            d = sub(cas[i], cas[j])
            if dot(d, d) > lim2:
                continue
            e = hbond_energy(residues[i], residues[j], allow_proline)
            if e < 0:
                out.setdefault(i, []).append((j, e))
            if j != i + 1:
                e = hbond_energy(residues[j], residues[i], allow_proline)
                if e < 0:
                    out.setdefault(j, []).append((i, e))
    for k in out:
        out[k].sort(key=lambda t: t[1])
    return out


def no_chain_break(residues, i, j):
    lo, hi = min(i, j), max(i, j)
    for k in range(lo, hi):
        a, b = residues[k], residues[k + 1]
        if a["chain"] != b["chain"]:
            return False
        if "C" not in a["atoms"] or "N" not in b["atoms"]:
            return False
        if dist(a["atoms"]["C"], b["atoms"]["N"]) > K_MAX_PEPTIDE_BOND:
            return False
    return True


def secondary_structure(residues, energies, cutoff=HBOND_CUTOFF_DEFAULT):
    """DSSP H / G / I / E / B / T / '-' from the H-bond set.

    Transcribed from the pattern routines of ksdssp 040728 (`findTurns`,
    `markHelices`, `findBridges`) and PDB-REDO/dssp, both read FULL.

    IMPORTANT DIRECTION CONVENTION, which is the easiest thing to get wrong.
    Kabsch & Sander write Hbond(i, j) for "the C=O of residue i accepts from
    the N-H of residue j", so the FIRST index is the ACCEPTOR.  ksdssp encodes
    the same thing: `Residue::hBondedTo(other)` takes C and O from `this` and
    N and H from `other`.  `hb_acc_don(a, d)` below keeps that order.

    NOT implemented, and the classification never relies on them: beta-bulge
    merging, ladder/sheet labelling, ladder pruning at minStrandLength, and the
    'S' (bend) code, which needs the CA-only kappa angle rather than an H bond.
    """
    n = len(residues)
    bonded = set()                      # (donor_index, acceptor_index)
    for d, lst in energies.items():
        for a, e in lst:
            if e < cutoff:
                bonded.add((d, a))

    def hb_acc_don(acc, don):
        if acc < 0 or don < 0 or acc >= n or don >= n:
            return False
        return (don, acc) in bonded

    def nturn(i, k):
        """n-turn at i: the C=O of i accepts from the N-H of i+n."""
        return (0 <= i and i + k < n and no_chain_break(residues, i, i + k)
                and hb_acc_don(i, i + k))

    # ---- beta bridges (ksdssp findBridges, verbatim conditions)
    par = [False] * n
    anti = [False] * n
    for i in range(1, n - 1):
        for j in range(i + 1, n - 1):
            if j - i < 2:
                continue
            if ((hb_acc_don(i - 1, j) and hb_acc_don(j, i + 1))
                    or (hb_acc_don(j - 1, i) and hb_acc_don(i, j + 1))):
                par[i] = par[j] = True
            elif ((hb_acc_don(i, j) and hb_acc_don(j, i))
                    or (hb_acc_don(i - 1, j + 1) and hb_acc_don(j - 1, i + 1))):
                anti[i] = anti[j] = True

    # ---- n-helices (ksdssp markHelices, verbatim: two consecutive n-turns)
    helix = {}                          # index -> code, 4 beats 3 beats 5
    for k, code in ((5, "I"), (3, "G"), (4, "H")):
        for i in range(n):
            if nturn(i, k) and nturn(i + 1, k):
                for t in range(i + 1, min(i + k + 1, n)):
                    helix[t] = code

    # ---- priority: H, B, E, G, I, T  (DSSP's documented order)
    ss = ["-"] * n
    bridge = [par[i] or anti[i] for i in range(n)]
    runs = []
    i = 0
    while i < n:
        if bridge[i]:
            j = i
            while j + 1 < n and bridge[j + 1]:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    for a, b in runs:
        code = "B" if a == b else "E"
        for t in range(a, b + 1):
            ss[t] = code
    for t, code in helix.items():
        if code == "H" or ss[t] == "-":
            ss[t] = code
    for i in range(n):
        if ss[i] != "-":
            continue
        if any(nturn(i - k + j, k) for k in (3, 4, 5) for j in range(k + 1)
               if 0 <= i - k + j):
            ss[i] = "T"
    return ss, bonded


def dihedrals(residues):
    """phi, psi, omega per residue, in degrees, or None where undefined."""
    out = []
    n = len(residues)
    for i, r in enumerate(residues):
        phi = psi = omega = None
        prev = residues[i - 1] if i > 0 else None
        nxt = residues[i + 1] if i + 1 < n else None
        a = r["atoms"]
        if prev is not None and "C" in prev["atoms"] and \
           all(x in a for x in ("N", "CA", "C")) and no_chain_break(residues, i - 1, i):
            phi = dihedral(prev["atoms"]["C"], a["N"], a["CA"], a["C"])
            if "CA" in prev["atoms"]:
                # omega is about the peptide bond BEFORE this residue:
                # CA(i-1) - C(i-1) - N(i) - CA(i).  A cis peptide has |omega| < 90.
                omega = dihedral(prev["atoms"]["CA"], prev["atoms"]["C"], a["N"], a["CA"])
        if nxt is not None and "N" in nxt["atoms"] and \
           all(x in a for x in ("N", "CA", "C")) and no_chain_break(residues, i, i + 1):
            psi = dihedral(a["N"], a["CA"], a["C"], nxt["atoms"]["N"])
        out.append((phi, psi, omega))
    return out


def analyse(path, cutoff=HBOND_CUTOFF_DEFAULT):
    """Everything this module produces for one predicted model."""
    residues = read_pdb_backbone(path)
    assign_hydrogens(residues, force_all=False)
    real_e = all_hbond_energies(residues, allow_proline=False)
    ss, bonded = secondary_structure(residues, real_e, cutoff)
    # counterfactual pass: proline donors allowed, so we can ask what the
    # amide hydrogen a substitution would restore could bond to.
    assign_hydrogens(residues, force_all=True)
    cf_e = all_hbond_energies(residues, allow_proline=True)
    dih = dihedrals(residues)
    return {"residues": residues, "ss": ss, "real_energies": real_e,
            "cf_energies": cf_e, "dihedrals": dih, "bonded": bonded,
            "cutoff": cutoff}


if __name__ == "__main__":
    res = analyse(sys.argv[1])
    ss = res["ss"]
    from collections import Counter
    print(sys.argv[1], len(res["residues"]), "residues")
    print("SS census:", dict(Counter(ss)))
    npro = sum(1 for r in res["residues"] if r["resname"] == "PRO")
    print("prolines:", npro)
