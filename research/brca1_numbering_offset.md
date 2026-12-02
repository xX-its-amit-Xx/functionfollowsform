# BRCA1: the screen's numbering is canonical minus 21 ONLY ABOVE RESIDUE 1448

Established 2026-12-02 (DECISIONS.md D-085). Written down because it was derived three times in this
project from scratch and never recorded as a usable number.

> **CORRECTED 2026-12-02, the same day it was written.** The rule below was stated globally and is
> wrong for most of the protein. It was derived from 20 positions, EVERY ONE of them in the BRCT window
> 1646-1863, and the offset only applies above a junction. Tested against the whole Ensembl canonical
> sequence at all 140 residues our screen measures, the mapping is PIECEWISE:
>
>     canonical = our position              for positions BELOW 1448   (92 of 92 agree)
>     canonical = our position - 21         for positions 1448 and up  (47 of 48 agree)
>
> Overall 139 of 140. The single exception is our position 1885, which maps past canonical's 1863
> because our isoform runs longer; it has no canonical counterpart and should be dropped, not forced.
> Applying the global -21 below the junction would have shifted every early BRCA1 residue by 21 and
> attached the wrong residue's annotation - the exact silent-wrong-answer failure this file exists to
> prevent. The two sibling genes, for comparison: **HNRNPU** is canonical below 208 and +19 at or above
> it (87 of 87), and **MED12** is canonical throughout (300 of 300). All three are in
> `research/proto5_canonical_offsets.json`.

Our screen numbers BRCA1 on **isoform P38398-7, 1,884 residues**. The sequence a database shows first
is **canonical P38398-1, 1,863 residues**. The box's `instructions.md` says this much. What it does not
give is the operational mapping, which is piecewise:

    canonical position = our screen position        below 1448
    canonical position = our screen position - 21   at 1448 and above

**Verified, not assumed.** Taking the 140 BRCA1 residues our screen measures and the 214 canonical
positions in the BRCT ABX/CtIP table, and sweeping every offset from -40 to +40 for the one that makes
the two sources' REFERENCE AMINO ACIDS agree:

| offset | positions tested | reference residue agrees |
|---|---|---|
| **-21** | 20 | **20 of 20, i.e. 1.000** |
| -40 | 20 | 4 |
| -10 | 21 | 4 |
| +31 | 11 | 2 |

One offset gives perfect agreement ON THOSE 20 POSITIONS and the next best gives 20 per cent, so the
-21 is not a fitted coincidence - and it is exactly the length difference between the two isoforms, so
the mechanism is known rather than inferred. What those 20 positions could NOT show, because they all
sat in one window, is that the shift begins at a junction: the 21 extra residues of P38398-7 sit
around residue 1448, so everything before them is unshifted. A sweep over one window cannot find a
junction outside it, and the fix was to test every residue the screen measures instead.

**Why it matters.** Any external BRCA1 annotation - ClinVar, gnomAD, a MaveDB set, a paper's variant
table - is almost certainly on canonical numbering. Joining it to our positions without the shift
silently attaches the wrong residue's data, and the join will LOOK fine: an earlier attempt found 15
apparent overlaps with the BRCT table and the reference residue agreed on NONE of them, which is the
only reason the mistake surfaced. Check the reference amino acid on every join, and expect -21 here.
