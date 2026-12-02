# BRCA1: the screen's numbering is canonical minus 21, verified

Established 2026-12-02 (DECISIONS.md D-085). Written down because it was derived three times in this
project from scratch and never recorded as a usable number.

Our screen numbers BRCA1 on **isoform P38398-7, 1,884 residues**. The sequence a database shows first
is **canonical P38398-1, 1,863 residues**. The box's `instructions.md` says this much. What it does not
give is the operational mapping:

    canonical position = our screen position - 21

**Verified, not assumed.** Taking the 140 BRCA1 residues our screen measures and the 214 canonical
positions in the BRCT ABX/CtIP table, and sweeping every offset from -40 to +40 for the one that makes
the two sources' REFERENCE AMINO ACIDS agree:

| offset | positions tested | reference residue agrees |
|---|---|---|
| **-21** | 20 | **20 of 20, i.e. 1.000** |
| -40 | 20 | 4 |
| -10 | 21 | 4 |
| +31 | 11 | 2 |

One offset gives perfect agreement and the next best gives 20 per cent, so this is not a fitted
coincidence - and -21 is exactly the length difference between the two isoforms, so the mechanism is
known rather than inferred.

**Why it matters.** Any external BRCA1 annotation - ClinVar, gnomAD, a MaveDB set, a paper's variant
table - is almost certainly on canonical numbering. Joining it to our positions without the shift
silently attaches the wrong residue's data, and the join will LOOK fine: an earlier attempt found 15
apparent overlaps with the BRCT table and the reference residue agreed on NONE of them, which is the
only reason the mistake surfaced. Check the reference amino acid on every join, and expect -21 here.
