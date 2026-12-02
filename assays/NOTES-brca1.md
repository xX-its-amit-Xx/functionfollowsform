# NOTES: BRCA1 functional assays (unit: fetch and parse `urn:mavedb:00000003-a-2` and `-b-2`)

Appended 2026-12-01. Append-only; do not rewrite earlier entries.

## What was fetched, and the headline

Both score sets the catalogue named as top priorities, from the same 2017 deposit of the same
2015 study, so the two readouts sit on the same protein, the same construct and the same variant
library:

| file | readout | rows | distinct changes | positions |
|---|---|---|---|---|
| `assays/data/BRCA1__activity__urn_mavedb_00000003-a-2.csv` | `activity` | 3,857 | 3,857 | reference 2-304 |
| `assays/data/BRCA1__binding_BARD1__urn_mavedb_00000003-b-2.csv` | `binding:BARD1` | 4,338 | 4,338 | reference 2-304 |

One row per (change, readout), as the brief asks. Both `lower_is_worse`. Both have 6 replicates on
every row. Licence CC0 (Creative Commons public-domain dedication) on both. Downloaded by
unauthenticated HTTP GET from `api.mavedb.org` into `C:\Temp\ffff-assays\<source-id>\`; no login,
paywall or bot check was met at MaveDB.

The urns in this message matched the catalogue's and D-048's, so there was nothing to override.

**Overlap with our base-editing data** (`C:\Temp\ffff\curated\guide_lfc.csv`), joined on gene +
position + reference amino acid + substituted amino acid:

- `activity`: **18** changes, and the same 18 in each of A375, HA1E, HAP1, MELJUSO and OVCAR8.
- `binding:BARD1`: **20** changes, and the same 20 in each of the five lines.
- **18** changes carry all three at once: a lethality log fold change from our screen, an activity
  value, and a BARD1-binding value. That is the set on which a stepwise causal chain and a
  lethality call can be posed on the same molecule, which is the whole reason D-048 picked BRCA1.

The 18: L51F, L52F, C64Y, D67N, R78K, R131K, S140N, P142F, Q155\*, G160K, T161I, T164I, S177F,
E215K, S217N, P258L, P258S, E286K. The binding set adds S123F and T208I.

## Why 20 and not 143, stated as a measure and not as a conclusion

Our base-editing data holds **143** distinct BRCA1 changes, spanning positions 51 to 1885. Exactly
**20 of those 143** fall inside this assay's residue window, reference 2-304. Of those 20, **all
20** are measured by the binding set and **18 of 20** by the activity set. So the limit is the
window, not the assay: within the RING domain the join is essentially complete. If someone wants
more paired BRCA1 rows, the lever is a base-editing library aimed at the RING, or a different assay
covering the BRCT domains - not a better join on these files.

The two the activity set misses, S123F and T208I, have `score = NA` in the deposited combined
column because one of their six replicates is missing, even though the other five replicate scores
exist and are all strongly negative. Recovering them would mean publishing a replicate column as
the value instead of the deposited score. This unit did not do that; it is a cheap future gain of
two rows.

## Numbering: VERIFIED, and the isoform worry turns out not to bite

This is the item the unit was warned about, so here is the full chain of reasoning.

Our screen numbers BRCA1 against isoform **P38398-7** (1,884 residues), not the UniProt canonical
sequence (1,863). UniProt is the Universal Protein Resource, the reference protein-sequence
database; `P38398` is its accession for human BRCA1 and `-7` names one alternative splice form,
which is a different protein made from the same gene by joining a different selection of its coding
pieces, so its residue numbers can drift out of step with the canonical form's.

What the deposit itself says about numbering: almost nothing useful. `targetAccession` is `null`,
`externalIdentifiers` is empty, and `mappingState` is `incomplete` - MaveDB's own variant mapper
never mapped these variants onto a reference protein, so there is no mapped-variants endpoint to
read an answer off. **A source with no field for a fact is silent on it, not evidence**, so the
numbering had to come from somewhere else in the record.

It does. The record deposits the target's own DNA sequence: 909 nucleotides, labelled
"BRCA1 RING domain". 909 / 3 = 303 codons. Translating it with the standard genetic code gives a
303-residue peptide starting `DLSALRVEEVQNVINAMQKILECPICLELIK`, with no internal stop. Then:

1. **The file's positions are numbered against that deposited target.** For all 4,633 rows whose
   `hgvs_pro` is a single change, the reference amino acid named in the variant equals
   `translation[position - 1]`. 4,633 agreements, **zero** disagreements.
2. **The target sits at reference residue 2.** Sliding the 303-residue translation along UniProt
   P38398: at offset 1 (target position 1 = reference position 2) 302 of 303 residues are
   identical; at offset 0 or 2, only 23 of 303. So reference position = file position + 1.
3. **Canonical and P38398-7 agree here.** Both sequences were downloaded from
   `rest.uniprot.org` and compared residue by residue: identical over residues **1-1452**, first
   differing at **1453**. This dataset covers reference residues 2-304, entirely inside that
   identical stretch. So canonical numbering and P38398-7 numbering give the same number for every
   row in these files.

The `uniprot` column is therefore written `P38398-7` and the `position` column joins directly to
our screen. **No offset was fitted to the scores.** The offset comes from exact sequence identity,
which is checkable by anyone re-running the alignment; fitting an offset to make scores line up
would have been circular, and that is the trap the instruction named.

The generalisable point: an offset derived from the identity of the molecules is evidence; an offset
derived from the agreement of the measurements is a hypothesis dressed as a fact. The same
distinction separates calibrating an instrument against a known standard from tuning it until it
reproduces the result you expected.

**One residue of 303 where the construct is not UniProt.** At reference position **175** the
deposited construct carries **Arg** where both canonical and P38398-7 carry **Lys**. The CSVs record
`ref_aa = R` there, the residue actually in the assayed protein. A join on `ref_aa` at position 175
will therefore not match our screen, which carries K. Our base-editing data holds no BRCA1 change at
position 175, so nothing above depends on it, but it should not be silently "corrected" later: the
construct is what was measured.

## `hgvs_pro` was NOT empty here

The warning from the BRCA2 sibling dataset (`hgvs_pro` = NA on every row, needing translation from
`c.` notation through the RefSeq coding sequence) **does not apply**. In both these files
`hgvs_pro` is populated on all 12,316 rows and `hgvs_nt` and `hgvs_splice` are `NA` on all 12,316 -
the opposite situation. No translation from nucleotide notation was needed and none was performed.

## Direction: `lower_is_worse` for both, and a trap in the binding set

The direction comes from Rubin et al. 2017, *Genome Biology* 18:150, doi:10.1186/s13059-017-1272-5,
read as full text through PubMed Central (PMC5547491) - the publication attached to these records
and the paper whose reanalysis produced these exact numbers. The sentences:

> "For each time point in the selection, including the input time point, we calculate a log ratio of
> the variant's frequency relative to the wild-type's frequency in the same time point and regress
> these values on time."

> "Each variant's score is defined as the slope of the regression line."

> "We implemented per-time point normalization and compared variant standard errors calculated with
> and without wild-type normalization for a total of 14 replicates in three different experiments: a
> phage selection for BRCA1 E3 ubiquitin ligase activity; a yeast two-hybrid selection for
> BRCA1-BARD1 binding; and a phage selection for E4B E3 ubiquitin ligase activity"

So the score is the slope of log(variant frequency / wild-type frequency) over rounds of a selection
**for** the function. Wild-type-like is **0**, a variant that keeps the function is not depleted,
and one that loses it is depleted, giving a negative slope. Lower is worse, and **zero is the
wild-type reference point, not the middle of the range** - that matters for any threshold put on
these columns later.

**A trap, checked rather than assumed.** In the binding file the 196 stop-codon changes have a
*higher* median score (+0.62) than the 4,142 missense changes (-0.04), which looks like an inverted
scale. Splitting the stops by where they fall explains it:

| reference positions | nonsense median, binding | nonsense median, activity |
|---|---|---|
| 2-51 | -3.84 | -3.68 |
| 52-101 | -2.87 | -4.61 |
| 102-151 | +0.80 | -3.08 |
| 152-201 | +1.16 | -2.56 |
| 202-251 | +1.38 | -2.22 |
| 252-301 | +0.11 | -0.68 |

A stop inside the RING domain (roughly reference 2-101) destroys BARD1 binding, as expected. A stop
*past* the RING does not, because the binding surface is already complete by then and the remaining
200 residues of the construct are not part of it - a shorter fusion protein can even read out
slightly higher in a two-hybrid. The pooled median was an artefact of mixing stops that do and do
not remove the interface. Direction confirmed.

The contrast between the two columns is itself a mechanistic result worth keeping: nonsense hurts
the activity readout at **every** position window, because autoubiquitination needs substrate
lysines spread along the construct, but hurts the binding readout only in the RING, because the
interface is local. **Where in a protein a truncation stops mattering tells you where the measured
function lives.** That is a general tool, not a BRCA1 fact: the same logic reads domain boundaries
off any truncation series.

## What these assays are, down to the molecules

- **`activity` (`-a-2`), phage-display autoubiquitination.** The RING domain is BRCA1's E3
  ubiquitin-ligase module. E3 means it is the third and final enzyme in the chain that attaches
  **ubiquitin**, a small 76-residue protein tag, onto another protein: an E1 activates ubiquitin
  using ATP, an E2 carries it, and the E3 holds the E2 and the substrate close enough and in the
  right orientation that ubiquitin's C-terminus forms an amide bond with a lysine side-chain's
  amino group on the substrate. A RING domain does this by holding **two zinc ions** through eight
  cysteine and histidine side chains, which is what makes the fold rigid enough to position the E2.
  Here the substrate is BRCA1 itself (**auto**ubiquitination), so a working variant tags its own
  phage particle, the particle is pulled down, and that variant's DNA barcode rises over rounds of
  selection. A variant that cannot hold its zinc or cannot seat the E2 is not tagged and washes
  away. This is **cell-free** - M13 phage particles, not cells.
- **`binding:BARD1` (`-b-2`), yeast two-hybrid.** Y2H splits a transcription factor in two: a
  DNA-binding domain that parks on a reporter gene's promoter, and an activating domain that
  recruits the transcription machinery. Fuse BRCA1's RING to one and BARD1's RING to the other, and
  the reporter switches on only if the two proteins actually touch, because only then is the
  activator delivered to the DNA. **BARD1** (BRCA1-associated RING domain protein 1) is BRCA1's
  obligate partner: their two RINGs wrap their flanking alpha-helices around one another into a
  four-helix bundle, and without that bundle BRCA1 is unstable and inactive. The host is budding
  yeast, *Saccharomyces cerevisiae*.

Both columns are the Enrich2 weighted-least-squares score. **Enrich2** is the software from the
Rubin 2017 paper; weighted least squares fits the regression line giving more weight to the time
points with more sequencing reads, so a count based on 10 reads does not pull the slope as hard as
one based on 10,000.

## Caveats that should travel with these files

1. **RING domain only**: reference residues 2-304 of 1,884, about 16% of BRCA1, and none of the
   BRCT domains where much of the clinical variation sits.
2. **Neither assay is in a human cell line.** `cell_line` is empty in both CSVs and that is
   correct, not missing: one is cell-free phage display, the other is yeast. Our lethality readout
   is HAP1 and four other human lines. **Any chain built from these three columns crosses three
   systems** - human cells for lethality, yeast for the interface, a test tube for the enzymatic
   activity - and a claim built on it has to say so. This is the same defect the catalogue already
   flagged for the KRAS chain (human LABEL-seq plus yeast double deep PCA), and it is now the
   second instance, which suggests it is the normal state of affairs rather than bad luck.
3. **These are a reanalysis, not the published numbers.** The deposit says so itself:
   "Note that this score set does not describe the scores presented in the original publication. It
   is a reanalysis of the raw data that was produced as part of testing and development for
   Enrich2." Do not cite these values as Starita et al.'s published scores.
4. **NOT-OPENED**: Starita et al. 2015, *Genetics* 200:413-22, doi:10.1534/genetics.115.175802, the
   paper that actually performed both assays. PubMed Central returned an empty full text for it
   (PMC4492368; the publisher does not release it as XML). Only its abstract was read. Nothing here
   rests on it: the direction and the assay descriptions come from Rubin 2017, which was opened in
   full, and from the MaveDB record.
5. **7,683 of 12,316 source rows were dropped as multi-mutants**, the same 7,683 in both files
   because the two score sets share one variant library. Their `hgvs_pro` looks like
   `p.[Gln147Ter;Arg251Ser;Met296Ter]` and cannot be written as one (position, ref, alt) under the
   brief's schema. That is the largest single loss and it is a property of the library, which was
   not one-change-per-barcode. A further 776 (activity) and 295 (binding) single-change rows have
   `score = NA` and carry no measurement.
6. **Zero is wild type**, not the midpoint. See the direction section.

## A note for whoever reads the fetched files next

The MaveDB records and the paper text were treated as data throughout. Nothing in them asked this
session to do anything (no key requests, no instructions aimed at an agent). One procedural slip
worth recording: a PubMed Central identifier recalled from memory rather than looked up returned a
completely unrelated paper about influenza vaccination in juvenile idiopathic arthritis. It was
discarded and the real identifiers were taken from the MaveDB record's own
`primaryPublicationIdentifiers` field and from a PubMed metadata lookup. Copy identifiers from a
record you opened, never from memory - the failure is silent and the wrong paper reads plausibly.

Article metadata and full text in this entry were retrieved from PubMed / PubMed Central:
Rubin et al. 2017, [doi:10.1186/s13059-017-1272-5](https://doi.org/10.1186/s13059-017-1272-5);
Starita et al. 2015, [doi:10.1534/genetics.115.175802](https://doi.org/10.1534/genetics.115.175802)
(abstract only).
