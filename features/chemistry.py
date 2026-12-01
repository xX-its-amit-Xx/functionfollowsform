#!/usr/bin/env python
"""Substitution chemistry: what physically changes when one amino acid replaces another.

This is the D-014 axis. Amit's point was that damage depends on the SUBSTITUTION,
not the position alone, so the answer unit is (position, substituted amino acid).
Three quantities capture most of his three examples, and each is a real physical
property, not a score someone invented:

1. **Charge change.** At the pH inside a cell (about 7.2) aspartate and glutamate
   carry a negative charge on their carboxylate group (-COO-), while lysine and
   arginine carry a positive charge on their ammonium or guanidinium group
   (-NH3+, -C(NH2)2+). Histidine sits near its tipping point (its side chain gives
   up its proton around pH 6), so it is partly charged and is given a fraction
   rather than a whole unit. A SALT BRIDGE is simply the electrostatic attraction
   between one negative and one positive side chain, holding two parts of a protein
   (or two proteins) together. Flip one partner's sign, say D to K, and Coulomb's
   law does not change sign politely: the attraction becomes a repulsion of similar
   magnitude, so the pair that held the structure together now pushes it apart.
   That is why a charge FLIP is worse than merely losing a charge.

2. **Side-chain volume change, in cubic angstrom.** A protein core is packed almost
   as tightly as a crystal, with essentially no empty space. Replacing glycine
   (side chain: one hydrogen, 60.1 cubic angstrom of residue volume) with tryptophan
   (a large flat indole ring, 227.8) means forcing an extra ~168 cubic angstrom of
   matter into a space that has none to give, so the backbone must move and the fold
   fails. The same substitution on the surface usually costs nothing, because the
   surface has water to push aside instead of protein. Hence volume change only
   means something ALONGSIDE burial.

3. **Hydrophobicity change.** Water molecules hydrogen-bond to each other. A greasy
   (hydrophobic) side chain cannot join in, so the water around it must give up
   bonding arrangements, which is thermodynamically expensive. Proteins resolve this
   by burying greasy residues in the core and leaving polar ones on the surface -
   that burial IS the main force that folds a protein. Put a hydrophobic patch on a
   polar surface and you have created a sticky spot that will seek any greasy
   surface it can find: another copy of the same protein (aggregation) or the wrong
   partner.

The key interaction, and the whole reason burial is fetched before chemistry is
scored: **the same substitution has opposite consequences buried versus exposed.**
Extra bulk is destructive in the core and harmless outside it; a new hydrophobic
patch is harmless in the core (which is already greasy) and destructive outside it.
Any baseline that uses chemistry without burial is averaging two opposite effects
and will look weaker than the physics actually is.

Usage:  python features/chemistry.py --selftest
Imported by: features/build_features.py, features/baseline.py

SCALE PROVENANCE - READ THIS BEFORE PUBLISHING ANY NUMBER FROM HERE.
Both numeric scales below are entered from the published tables as known to the
author of this script and have NOT been checked against the original papers in this
session. They are recorded as UNVERIFIED in features/SOURCES.md. They are used only
for RELATIVE comparisons (is this change bigger than that one), which is robust to
small transcription errors, but any absolute figure that reaches a report or a
specification must be checked against the paper first.
"""
import sys

# Residue volumes in cubic angstrom.
# Zamyatnin, A.A. (1972) "Protein volume in solution", Progress in Biophysics and
# Molecular Biology 24:107-123. UNVERIFIED in this session - see note above.
# These are whole-residue volumes, which is what D-014's own example used
# (glycine ~60, tryptophan ~228).
RESIDUE_VOLUME_ZAMYATNIN1972 = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7,
    "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2,
    "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9,
    "Y": 193.6, "W": 227.8,
}

# Hydropathy index. Kyte, J. & Doolittle, R.F. (1982) "A simple method for
# displaying the hydropathic character of a protein", Journal of Molecular Biology
# 157:105-132. Positive = hydrophobic (water-repelling), negative = hydrophilic.
# UNVERIFIED in this session - see note above.
HYDROPATHY_KYTE_DOOLITTLE1982 = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

# Formal side-chain charge at about pH 7.2 (intracellular). Histidine's side chain
# has a pKa near 6.0, so at pH 7.2 only a small fraction is protonated; it is given
# +0.1 rather than 0 or +1 so that it is neither ignored nor overstated.
SIDE_CHAIN_CHARGE_PH7 = {
    "D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1,
    **{a: 0.0 for a in "ACFGILMNPQSTVWY"},
}

POLAR = set("STNQYCH")       # polar but uncharged (plus the ambiguous ones)
CHARGED = set("DEKR")
HYDROPHOBIC = set("AVLIMFWC")
AROMATIC = set("FWYH")
# Burial threshold. Relative solvent accessibility below 0.25 is the conventional
# dividing line between buried and exposed. It is a CONVENTION, not a measurement,
# and the baseline reports its sensitivity to it rather than treating it as truth.
RSA_BURIED_THRESHOLD = 0.25


def substitution_chemistry(ref_aa, alt_aa):
    """Physical change going from ref_aa to alt_aa. Returns a dict, or None if
    either letter is not one of the 20 standard amino acids (e.g. a stop, '*')."""
    if ref_aa not in RESIDUE_VOLUME_ZAMYATNIN1972 or alt_aa not in RESIDUE_VOLUME_ZAMYATNIN1972:
        return None
    qr, qa = SIDE_CHAIN_CHARGE_PH7[ref_aa], SIDE_CHAIN_CHARGE_PH7[alt_aa]
    vr, va = RESIDUE_VOLUME_ZAMYATNIN1972[ref_aa], RESIDUE_VOLUME_ZAMYATNIN1972[alt_aa]
    hr, ha = HYDROPATHY_KYTE_DOOLITTLE1982[ref_aa], HYDROPATHY_KYTE_DOOLITTLE1982[alt_aa]
    # A charge FLIP is a sign reversal between two genuinely charged side chains:
    # attraction becomes repulsion. Losing a charge merely removes the attraction.
    flip = (ref_aa in CHARGED and alt_aa in CHARGED and qr * qa < 0)
    return {
        "charge_ref": qr, "charge_alt": qa, "charge_delta": round(qa - qr, 2),
        "charge_flip": flip,
        "charge_lost": bool(ref_aa in CHARGED and alt_aa not in CHARGED),
        "charge_gained": bool(ref_aa not in CHARGED and alt_aa in CHARGED),
        "volume_ref_A3": vr, "volume_alt_A3": va, "volume_delta_A3": round(va - vr, 1),
        "volume_increase_A3": round(max(0.0, va - vr), 1),
        "hydropathy_ref": hr, "hydropathy_alt": ha,
        "hydropathy_delta": round(ha - hr, 2),
        "to_hydrophobic_from_polar_or_charged": bool(
            alt_aa in HYDROPHOBIC and ref_aa in (POLAR | CHARGED)),
        "proline_introduced": alt_aa == "P",     # a backbone-kinking residue
        "glycine_lost": ref_aa == "G",           # removes backbone flexibility
        "aromatic_lost": bool(ref_aa in AROMATIC and alt_aa not in AROMATIC),
        "is_stop_gain": False,
    }


def stop_gain_chemistry():
    """A stop codon truncates the protein. It is not a chemistry change at all, so
    its chemistry columns are null and it is flagged, never scored as a tiny
    substitution."""
    return {k: None for k in (
        "charge_ref", "charge_alt", "charge_delta", "charge_flip", "charge_lost",
        "charge_gained", "volume_ref_A3", "volume_alt_A3", "volume_delta_A3",
        "volume_increase_A3", "hydropathy_ref", "hydropathy_alt", "hydropathy_delta",
        "to_hydrophobic_from_polar_or_charged", "proline_introduced", "glycine_lost",
        "aromatic_lost")} | {"is_stop_gain": True}


def _selftest():
    """Check the three examples D-014 states, so the scales are exercised, not trusted."""
    ok = True

    def chk(name, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'PASS' if cond else 'FAIL'}  {name}: {detail}")

    # 1. Charge flip breaking a salt bridge: D -> K
    c = substitution_chemistry("D", "K")
    chk("D->K is a charge flip", c["charge_flip"],
        f"charge {c['charge_ref']:+.1f} -> {c['charge_alt']:+.1f}, delta {c['charge_delta']:+.1f}")
    # E -> K is the only charge flip our cytosine editors can make (D-015)
    c2 = substitution_chemistry("E", "K")
    chk("E->K is a charge flip", c2["charge_flip"], "the only one present in our data (D-015)")
    # Losing a charge is NOT a flip
    c3 = substitution_chemistry("D", "N")
    chk("D->N is charge LOST, not flipped", c3["charge_lost"] and not c3["charge_flip"],
        f"delta {c3['charge_delta']:+.1f}")

    # 2. Size change causing misfolding: G -> W, the figures quoted in D-014
    c4 = substitution_chemistry("G", "W")
    chk("G->W volume increase matches D-014 (~60 -> ~228)",
        abs(c4["volume_ref_A3"] - 60.1) < 0.1 and abs(c4["volume_alt_A3"] - 227.8) < 0.1,
        f"{c4['volume_ref_A3']} -> {c4['volume_alt_A3']} A^3, "
        f"increase {c4['volume_increase_A3']} A^3")

    # 3. Hydrophobic patch at a polar/charged surface
    c5 = substitution_chemistry("E", "V")
    chk("E->V introduces a hydrophobic residue where a charged one was",
        c5["to_hydrophobic_from_polar_or_charged"],
        f"hydropathy {c5['hydropathy_ref']:+.1f} -> {c5['hydropathy_alt']:+.1f} "
        f"(delta {c5['hydropathy_delta']:+.1f})")

    # Guards
    chk("stop is not scored as chemistry", substitution_chemistry("Q", "*") is None,
        "returns None for a non-standard letter")
    chk("stop_gain_chemistry flags itself", stop_gain_chemistry()["is_stop_gain"] is True,
        "all chemistry columns null")
    chk("all 20 residues present in all three scales",
        len(RESIDUE_VOLUME_ZAMYATNIN1972) == 20 and len(HYDROPATHY_KYTE_DOOLITTLE1982) == 20
        and len(SIDE_CHAIN_CHARGE_PH7) == 20,
        f"{len(RESIDUE_VOLUME_ZAMYATNIN1972)}, {len(HYDROPATHY_KYTE_DOOLITTLE1982)}, "
        f"{len(SIDE_CHAIN_CHARGE_PH7)}")
    # identity substitution must be all-zero change
    c6 = substitution_chemistry("L", "L")
    chk("L->L is no change", c6["volume_delta_A3"] == 0 and c6["hydropathy_delta"] == 0
        and c6["charge_delta"] == 0, "sanity")
    print("\nSELFTEST", "PASSED" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(_selftest() if "--selftest" in sys.argv else _selftest())
