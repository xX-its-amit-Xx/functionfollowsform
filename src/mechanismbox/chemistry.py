"""Substitution chemistry as reference data. Nothing here is fitted to the screen.

The engine's gap, measured on block-held-out folds, was that the *substituted* residue
contributed almost nothing: leucine-to-proline and leucine-to-isoleucine received
near-identical predictions. This module supplies the missing axis, as tables copied from
reference sources rather than coefficients learned from the data being predicted.

    BLOSUM62            Henikoff & Henikoff 1992, PNAS 89:10915, the NCBI matrix
    hydropathy          Kyte & Doolittle 1982, J Mol Biol 157:105
    formal charge       pH 7 convention: D/E -1, K/R +1, H +0.1, rest 0
    residue volume      Zamyatnin 1972, Prog Biophys Mol Biol 24:107, cubic angstroms

Two substitution classes are called out because they are not substitution-matrix
effects at all, they are backbone effects, and the brief names both:

    proline introduced  proline has no backbone amide hydrogen and a fixed phi, so it
                        terminates a helix and breaks a beta strand wherever it lands
    glycine lost        glycine is the only residue with no side chain, so it is the
                        only one that can occupy the left-handed and tightly packed
                        backbone conformations; replacing it removes conformations no
                        other residue can supply

`features()` returns the reference numbers, each as its own named feature. It does not
compose them into a severity score, because any composition weight would be a number
chosen by us rather than cited, and a composite would hide which part earned anything.
The weights live in `engine.CHANNEL_WEIGHTS`, where each one is recorded with the
measurement that set it, so every number in *this* file stays a citation.

On the BRCA1/BRCA2 base-editor slice only two of the six features earn a non-zero
weight, and both carry the opposite sign to the structural reading above. That is a
property of the slice, not of these tables; `engine.py` documents what was ruled out.
`proline_introduced` is never true there at all, because a cytosine base editor cannot
build a proline, so that special case waits for a slice that can reach it.

Self-check at import: the matrix is symmetric, square over the 20 residues, and carries
the published diagonal. A transcription slip in 210 hand-entered integers would
otherwise be invisible, and would quietly become a biological claim.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

RESIDUES = "ARNDCQEGHILKMFPSTWYV"

# Henikoff & Henikoff 1992, in RESIDUES order. One row per residue, same order.
_BLOSUM62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""

# The published diagonal, held separately so the rows are checked against something
# other than themselves.
_BLOSUM62_DIAGONAL = (4, 5, 6, 6, 9, 5, 5, 6, 8, 4, 4, 5, 5, 6, 7, 4, 5, 11, 7, 4)

# Kyte & Doolittle 1982 hydropathy index.
HYDROPATHY: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Formal side-chain charge at pH 7. Histidine's pKa is near 6, so it is mostly neutral
# and carries a fractional value rather than a whole one.
CHARGE: dict[str, float] = {residue: 0.0 for residue in RESIDUES} | {
    "D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1,
}

# Zamyatnin 1972 residue volumes, cubic angstroms.
VOLUME: dict[str, float] = {
    "A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5,
    "Q": 143.8, "E": 138.4, "G": 60.1, "H": 153.2, "I": 166.7,
    "L": 166.7, "K": 168.6, "M": 162.9, "F": 189.9, "P": 112.7,
    "S": 89.0, "T": 116.1, "W": 227.8, "Y": 193.6, "V": 140.0,
}

# The spans the features are divided by, so each one lands on a comparable scale before
# it reaches a regression. These are properties of the reference tables above, computed
# from them, not choices.
BLOSUM_SPAN = 15.0  # 11 for tryptophan against itself, -4 at the floor
HYDROPATHY_SPAN = 9.0  # +4.5 isoleucine to -4.5 arginine
VOLUME_SPAN = 167.7  # 227.8 tryptophan less 60.1 glycine

FEATURE_NAMES = (
    "blosum",
    "hydropathy",
    "charge",
    "volume",
    "proline_in",
    "glycine_out",
)


def _parse_matrix() -> dict[tuple[str, str], int]:
    rows = [line.split() for line in _BLOSUM62_ROWS.strip().splitlines()]
    if len(rows) != len(RESIDUES):
        raise AssertionError(f"BLOSUM62 has {len(rows)} rows, expected {len(RESIDUES)}")
    matrix: dict[tuple[str, str], int] = {}
    for left, row in zip(RESIDUES, rows):
        if len(row) != len(RESIDUES):
            raise AssertionError(f"BLOSUM62 row {left} has {len(row)} columns")
        for right, cell in zip(RESIDUES, row):
            matrix[(left, right)] = int(cell)
    for index, (residue, expected) in enumerate(zip(RESIDUES, _BLOSUM62_DIAGONAL)):
        found = matrix[(residue, residue)]
        if found != expected:
            raise AssertionError(
                f"BLOSUM62[{residue}][{residue}] is {found}, published value is {expected}"
                f" (row {index})"
            )
    for left in RESIDUES:
        for right in RESIDUES:
            if matrix[(left, right)] != matrix[(right, left)]:
                raise AssertionError(f"BLOSUM62 is not symmetric at {left}/{right}")
    low, high = min(matrix.values()), max(matrix.values())
    if (low, high) != (-4, 11):
        raise AssertionError(f"BLOSUM62 range is {low}..{high}, expected -4..11")
    return matrix


BLOSUM62: Mapping[tuple[str, str], int] = _parse_matrix()


@dataclass(frozen=True)
class Substitution:
    """One wild-type to mutant pair, described only by reference quantities."""

    ref: str
    alt: str
    blosum62: int
    hydropathy_delta: float
    charge_delta: float
    volume_delta: float
    proline_introduced: bool
    glycine_lost: bool

    @property
    def conservative(self) -> bool:
        """BLOSUM62 at or above zero: the matrix scores the swap as no worse than chance."""
        return self.blosum62 >= 0

    def features(self) -> dict[str, float]:
        """The reference numbers, each on a comparable scale, none composed with another.

        `blosum` is negated so that every feature points the same way: larger means a
        bigger departure from the wild type. That orientation is a convention, not a
        claim about effect size, and the sign of each feature's weight is still decided
        by the episode's own anchors.
        """
        return {
            "blosum": -self.blosum62 / BLOSUM_SPAN,
            "hydropathy": abs(self.hydropathy_delta) / HYDROPATHY_SPAN,
            "charge": abs(self.charge_delta),
            "volume": abs(self.volume_delta) / VOLUME_SPAN,
            "proline_in": 1.0 if self.proline_introduced else 0.0,
            "glycine_out": 1.0 if self.glycine_lost else 0.0,
        }


def substitution(ref: str, alt: str) -> Substitution:
    """Look up one substitution. Raises on a residue outside the standard twenty."""
    ref, alt = ref.strip().upper(), alt.strip().upper()
    for residue in (ref, alt):
        if residue not in HYDROPATHY:
            raise KeyError(f"{residue!r} is not one of the twenty standard residues")
    return Substitution(
        ref=ref,
        alt=alt,
        blosum62=BLOSUM62[(ref, alt)],
        hydropathy_delta=HYDROPATHY[alt] - HYDROPATHY[ref],
        charge_delta=CHARGE[alt] - CHARGE[ref],
        volume_delta=VOLUME[alt] - VOLUME[ref],
        proline_introduced=alt == "P" and ref != "P",
        glycine_lost=ref == "G" and alt != "G",
    )


def zero_features() -> dict[str, float]:
    """A substitution-free feature row, for the ablation that switches chemistry off."""
    return {name: 0.0 for name in FEATURE_NAMES}
