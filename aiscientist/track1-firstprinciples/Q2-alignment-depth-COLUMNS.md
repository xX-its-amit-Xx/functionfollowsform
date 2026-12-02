# Q2 (Track 2): where every column of `alignment_depth.csv` came from, and what it cannot support

Companion to `aiscientist/track2-evolutionary/alignment_depth.csv` (62,544 rows),
`alignment_sources.md`, `authentication_record.json` and `authenticate_msa.py`.
Written 2026-12-02. Every number here was produced by a script in this folder and
can be reproduced by rerunning it; no number was typed in by hand.

## 0. The words, spelled out once, because this document is read alone

- **MSA, multiple sequence alignment.** A table of related protein sequences, one
  per row, arranged so that each column holds residues believed to descend from
  the same ancestral residue. Reading down a column tells you what evolution has
  tolerated at that spot.
- **Residue / amino acid.** One link in the protein chain; there are 20 standard
  kinds, each a small molecule with its own electric charge, size and liking or
  disliking for water.
- **Orthologue.** The same gene in another species, descended from a single gene
  in a common ancestor. **Paralogue**: a *different* gene in the same genome that
  arose by duplication. Confusing the two is the single most common way a
  conservation analysis goes wrong, and it went wrong here (section 2).
- **Compara.** The Ensembl project's comparative-genomics resource. It builds a
  gene tree per gene family and reads orthology off the tree, so each orthologue
  comes with a species name and an orthology class.
- **Pfam.** A library of protein *family* models. Each family is defined by a
  **profile hidden Markov model (profile HMM)**, a statistical description of a
  family's alignment that records, column by column, which amino acids are likely
  and how readily insertions and deletions occur there. **Match states** are the
  model's columns (one per ancestral position). Pfam is served through
  **InterPro** at the European Bioinformatics Institute (EBI).
- **Seed alignment.** The small, hand-curated alignment a Pfam family is built
  from. **Full alignment**: every UniProt sequence the model matches, often
  hundreds of thousands of them.
- **Gap, `-`.** A column where a sequence has no residue, because that sequence
  is shorter there (a deletion) or because another sequence has extra residues.
- **Neff, effective number of sequences.** The count of sequences in a column
  *after* near-duplicates have been down-weighted. Defined in section 4.
- **Canonical sequence / isoform.** One gene can be read out as several protein
  sequences (isoforms). UniProt picks one as *canonical*. For four of our genes
  the screen measured a different isoform (decision D-300), so canonical
  numbering is the wrong ruler for them.
- **LFC, log fold change.** The screen's readout: how much a cell population
  carrying a given edit shrank or grew, on a log scale. Not used in this file,
  named because `residue_features.csv` carries it.

## 1. What this deliverable is, in three sentences

For each of 47 genes we built **two independently sourced alignments** keyed to
the exact protein sequence the screen's positions count along, and then stated,
for every one of the panel's 31,272 residue positions, **how much evidence that
alignment column actually contains**. The depth statement is not a nicety: a
column with few effective sequences cannot distinguish "this residue is
invariant because it matters" from "this residue looks invariant because we have
three sequences". The deliverable therefore reports, per position, the smallest
departure from invariance that could have been detected at all.

## 2. Two errors this work caught before anything was computed from the alignments

**2a. The gene symbol is not the gene.** The obvious REST call,
`/homology/symbol/human/<GENE>`, returned a **different gene** for 3 of the 47:

| our gene | UniProt accession | Ensembl gene the symbol returned | what that gene is | length returned | screen length |
|---|---|---|---|---|---|
| FAS | P25445 | ENSG00000169710 | FASN, fatty acid synthase | 2,511 aa | 335 aa |
| SF3B1 | O75533 | ENSG00000087365 | SF3B2, the paralogous splicing factor | 895 aa | 1,304 aa |
| SNRPD1 | P62314 | ENSG00000125743 | SNRPD2, the paralogous Sm protein | 118 aa | 119 aa |

Measure, stated: the Ensembl gene identifier appearing in the Compara response,
compared against the Ensembl gene identifiers that UniProt cross-references for
that accession (UniProt REST, `fields=xref_ensembl`, fetched 2026-12-02).
3 of 47 disagreed; 44 agreed. Before the fix, 107 of SF3B1's 120 measured
positions and 21 of FAS's 23 had no column in "their" alignment; after refetching
by Ensembl gene identifier, 0 and 0. SNRPD1's wrong alignment still covered its
positions - the paralogue is 118 vs 119 residues - so the error would have been
*invisible* by coverage and visible only by gene identity. That is why the check
is on identity, not on coverage. It is now assertion **C7** in
`authenticate_msa.py`, and a negative control confirms it exits 2: pointing the
script back at the symbol-route files reproduces exactly 3 failures.

The generalisable principle: **a name is a label, an accession is an identifier.**
Labels are assigned by people for human convenience and are reused, abbreviated
and revised; identifiers are issued once and cross-referenced. The same mistake
is a wrong `Homo sapiens` row in a phylogeny keyed by common name, a wrong patient
record keyed by name instead of medical record number, and a wrong package keyed
by `requests` instead of a hash. Resolve to the identifier first, every time.

**2b. The four non-canonical isoforms are real, and a naive fetch would have hit
all four.** D-300 established that BRCA1, HNRNPU, NF1 and PELP1 are measured on
non-canonical sequences. We confirmed mechanically that the sequence a default
fetch delivers is the *canonical* one in all four cases:

| gene | screen sequence (authoritative) | screen length | Ensembl Compara representative | UniProt canonical fetched | screen positions with no column in alignment A |
|---|---|---|---|---|---|
| BRCA1 | `P38398-7` | 1,884 | ENSP00000350283, 1,863 aa | 1,863 aa | 22 |
| HNRNPU | `Q00839-2` | 806 | ENSP00000491215, 825 aa | 825 aa | 0 (offset absorbed) |
| NF1 | `P21359-2` | 2,818 | ENSP00000351015, 2,839 aa | 2,839 aa | 0 (offset absorbed) |
| PELP1 | `ENSP00000301396` | 1,180 | ENSP00000460300, 1,130 aa | 1,130 aa | 50 |

6,688 of 31,272 positions (21.39%; denominator = the sum of the 47 reference
sequence lengths in `features/reference_sequences.json`) lie in these four genes.
PELP1 loses exactly **14** measured positions for want of any counterpart
sequence - the same 14 D-300 predicted from its upstream start codon, reproduced
here by a different method (an exact-block diff rather than an offset search).
Two methods, one number: that is corroboration of the *mapping*, not of the
sequence, since both read the same two sequences.

**Three further genes differ from their Compara representative** although D-300
lists them as canonical, because Ensembl's representative protein is not always
UniProt's canonical: FOXA2 (457 vs 463), STEAP3 (488 vs 498) - both fully mapped -
and **KRAS (189 vs 188, 18 positions with no column)**, where Compara's
representative is the KRAS4B splice form and the screen counts along the 189-residue
form. So the count of genes needing isoform care in Track 2 is **7, not 4**:
D-300's four plus FOXA2, STEAP3 and KRAS. This is new relative to D-300, which
compared against UniProt only.

**A correction to the question as posed.** The task states 31,202 positions. The
sum of the 47 reference sequence lengths is **31,272**, and `residue_annotation.csv`
has exactly 31,272 data rows. The 21.4% figure is right either way (6,688/31,272 =
21.39%), so the conclusion stands; the denominator is 31,272.

## 3. Provenance, column by column

`alignment_depth.csv` columns, in order, with the source and the read method.
**Read method for every row: FULL, by script** - each record was downloaded whole
as JSON, FASTA or Stockholm and parsed. Nothing was read in a browser, nothing was
summarised by a third party, no login or bot check was met, so nothing here is
tagged SCAN, ABSTRACT, SUMMARY, SECONDHAND or NOT-OPENED.

| column | source | how it was derived |
|---|---|---|
| `gene` | `features/reference_sequences.json` (built by the features stream, D-300) | 47 gene symbols, used only as a key into that file, never as a database query |
| `screen_position` | same | 1-based position along the sequence the screen's positions count along. **This is the keying column.** |
| `canonical_position` | UniProt REST `/uniprotkb/<acc>.fasta`, release 2026_04 region, fetched 2026-12-02 | the UniProt-canonical position of the same residue, by exact-block diff of the canonical sequence against the screen reference. **Empty where no canonical counterpart exists** (50 PELP1 residues). Present because the deliverable asked for it; it is NOT the key, and treating it as the key is the error this whole file exists to prevent. |
| `source` | - | `A` = Ensembl Compara orthologues; `B` = Pfam seed alignments |
| `n_seqs` | computed from the built alignment | number of rows with a residue, not a gap, in this column |
| `n_eff` | computed | section 4 |
| `gap_frac` | computed | 1 - `n_seqs` / (rows in that alignment). **For source B the denominator is the rows of the Pfam FAMILY that covers the column, not all of the gene's B rows.** A gene's B alignment packs several families side by side, so a row from family 2 is a gap everywhere family 1 lives; using all rows reported a fully occupied domain column as mostly gaps. Caught and fixed before publication: it moved B's `depth_ok` on covered positions from 0.178 to **0.566** (0.077 to 0.246 counted over all 31,272). Each column is credited to the family with the most residues there. |
| `n_clades` | Ensembl REST `/taxonomy/classification/<taxid>`, 199 distinct taxa fetched 2026-12-02 | distinct clade labels among the occupied rows. The clade label is a **COMPUTED label**, not an observation: the first match of an ordered list of 33 clade names (`Q2-msa_lib.CLADE_ORDER`) against the NCBI lineage. Source B has no species identity, so `n_clades` is 0 for every B row - an absence of information, not an absence of clades. |
| `depth_ok` | computed | `n_eff >= 28.43` and `gap_frac <= 0.5`; section 5 |
| `detection_floor` | computed | section 5 |

Supporting files, all generated:
`alignment_sources.md` (per gene: accession used, Compara release, Pfam accession,
fetch date, read method, authentication result), `authentication_record.json`,
`alignment_depth_by_gene.csv`, `alignment_depth_pooled.json`,
`alignment_depth_summary.json`, `alignment_build_log.json`,
`Q2-depth_sensitivity.json`, `Q2-depth_sensitivity_percid.json`.
Bulk alignments, off repository: `C:\Temp\ffff-track2\msa\<gene>.A.fasta` and
`<gene>.B.fasta`, 47 of each, 177 MB in total.

### Alignment A, orthologue-based

Ensembl REST (`rest.ensembl.org`), **release 116**, **Compara vertebrates release
116**, fetched **2026-12-02T06:45:40Z**. Endpoint
`/homology/symbol/human/<GENE>` for 44 genes and `/homology/id/human/<ENSG>` for
FAS, SF3B1 and SNRPD1, with `type=orthologues`, `sequence=protein`, `aligned=1`,
`compara=vertebrates`. Rows kept: `ortholog_one2one` only, 6,861 rows across the
47 genes (median 152 per gene, range 18 for CD33 to 189). `ortholog_one2many` rows were dropped, which is a
choice with a cost: for a gene whose orthologue in some lineage was duplicated,
dropping one-to-many loses that lineage entirely.

Compara returns one **pairwise** alignment per orthologue, each with its own
gapping of the human row, so the 150 pairwise alignments were combined into one
matrix by projecting every orthologue onto the human sequence's own positions:
walk the pairwise columns, keep the orthologue's character where the human row has
a residue, discard columns where the human row has a gap. The discarded columns
are insertions relative to human and their count is logged per gene. What this
costs, stated: **a star alignment onto a reference is not a simultaneous multiple
alignment.** Two orthologues' residues in one column are each homologous to the
same human residue, but their relationship to each other is only implied. For a
per-human-position depth statement that is the right object; for building a tree
it is not.

### Alignment B, family-based

InterPro API (`www.ebi.ac.uk/interpro/api`), fetched **2026-12-02T06:47Z**.
Per gene: `/entry/pfam/protein/uniprot/<acc>/` for the matched Pfam accessions and
their residue ranges; per Pfam entry: `/entry/pfam/<PF>/` for the counters,
`?annotation=hmm` for the HMM header (`LENG` = match-state count, `NSEQ` = seed
sequences, `EFFN` = hmmbuild's own effective-sequence count) and
`?annotation=alignment:seed` for the seed alignment in Stockholm format.
105 distinct Pfam families; all 47 genes matched at least one (0 genes unmatched).

**We used the SEED alignment, not the full alignment, and that is a real
limitation.** Pfam full alignments run to 10^4-10^6 sequences per family
(PF00010: 191,834; PF00071: tens of thousands), which this shared machine could
not hold for 105 families, and which are overwhelmingly redundant. The seed is
small (median 47 sequences per family, range 4 to 404) and deliberately diverse.
The 105 families' full alignments hold 5,990,585 sequences between them, median
19,908 per family, largest 551,609. Both counts are recorded
per family in `alignment_sources.md`; the one used is the seed. A full-alignment
run would raise `n_seqs` enormously and `n_eff` far less, because the added
sequences are mostly near-duplicates of each other - that is the whole reason
`n_eff` exists.

InterPro gives domain ranges in **UniProt-canonical** coordinates, so every range
was translated onto screen positions before use, and the translation is asserted
character-for-character (check C6). The human domain sequence was then placed on
the seed alignment's columns: directly, when a seed row is this UniProt accession;
otherwise by a global pairwise alignment (Biopython `PairwiseAligner`, BLOSUM62,
gap open -11, extend -1) to the best-scoring seed row, with the resulting coverage
recorded per domain and any domain below 50% coverage **excluded**. That anchoring
step is the weakest link in B and is labelled as computed everywhere.

## 4. `n_eff`: what it is, why it is not `n_seqs`, and the number it gives

Weight each row by how crowded its neighbourhood is:

```
w_i = 1 / |{ j : identity(i, j) >= 0.80 }|          (Henikoff-style position-independent weights)
n_eff(column) = sum of w_i over the rows that have a residue in that column
```

`identity(i, j)` is counted over the columns where **both** rows have a residue;
pairs sharing fewer than 20 residues are treated as not similar, since they carry
no evidence either way.

Why this is not optional: a family of 200 near-identical mammal orthologues
reports near-zero entropy at every column, and the statistic then measures **which
species have been sequenced**, not which residues the protein cannot afford to
lose. The same correction, under other names, is why a meta-analysis weights by
study rather than by patient when patients are shared, and why a poll weights by
household rather than by respondent.

**The result, measured.** Pooled over the 31,182 positions of alignment A that
have any sequence at all:

| | alignment A (Compara orthologues) | alignment B (Pfam seed) |
|---|---|---|
| positions with any sequence, of 31,272 | 31,182 (99.71%) | 13,603 (43.50%) |
| median `n_seqs` | 156 | 48 |
| median `n_eff` | **6.70** | **46.17** |
| 10th-90th percentile `n_eff` | 1.92 - 56.31 | 10.00 - 167.70 |
| median `detection_floor` | **0.360** | **0.063** |
| fraction with `n_eff >= 28.43` | 26.37% | 64.17% |
| fraction with `depth_ok` (adds `gap_frac <= 0.5`) | 26.25% | 56.58% |
| measured screen positions covered, of 3,545 | 3,531 | 1,565 (44.1%) |
| median `n_eff` at measured positions | 6.71 | 47.00 |
| median `detection_floor` at measured positions | 0.360 | 0.062 |
| fraction of measured positions with `n_eff >= 28.43` | **21.13%** | 63.32% |

**156 sequences, 6.7 of them effective.** That gap is the finding.

**The inversion that matters most, and it is counter-intuitive.** `n_eff` on a
vertebrate orthologue set is roughly an *inverse* measure of conservation. The
most conserved proteins have the fewest effective sequences, because every
vertebrate copy is more than 80% identical to every other, so all the weights
collapse onto one:

| gene | median `n_seqs` | median `n_eff` | median detection floor | fraction of its measured positions passing `depth_ok` |
|---|---|---|---|---|
| KRAS | 162 | **1.00** | 0.950 | 0% |
| NRAS | 115 | 1.01 | 0.949 | 0% |
| MED12 | 166 | 1.90 | 0.794 | 0% |
| PIK3CA | 175 | 1.99 | 0.778 | 0% |
| CD33 | 18 | 2.21 | 0.742 | 0% |
| ... | | | | |
| BRCA1 | - | 52.60 | 0.055 | 72.1% |
| BRCA2 | - | 61.18 | 0.048 | 100% |
| FAS | - | 99.45 | 0.030 | 100% |

So the statistic is least able to speak exactly where its answer would matter
most. KRAS's 162 vertebrate orthologues carry about **one sequence's worth** of
information about what KRAS tolerates. This is not a bug in the weighting; it is
the correct statement that 162 near-identical sequences are nearly one
observation. The remedy is not a better weight, it is sequences from further
away - which is precisely what alignment B supplies, and why two witnesses were
worth building.

**CD33 is a separate trap**: 18 one-to-one orthologues and a median of **1 clade**.
Its Compara one-to-one set is effectively primates only, so "conserved in CD33"
would mean "conserved among primates", a claim about roughly 60 million years
rather than 450 million. `n_clades` exists to make that visible per position.

## 5. `detection_floor`: the smallest departure from invariance a column could see

If a column shows one residue in all of its `n_eff` effective sequences, the
one-sided 95% upper bound on the true frequency `p` of any other residue is the
`p` solving `(1 - p)^n_eff = 0.05`:

```
detection_floor = 1 - 0.05 ** (1 / n_eff)
```

This is the continuous form of the clinical "rule of three" (floor is about
3/n_eff once n_eff passes 20). Read it as: *a column whose floor is 0.36 is
consistent with that position tolerating substitution in up to 36% of
vertebrates.* "Not conserved" and "conserved" are both unsupported below the
floor.

`depth_ok` is `n_eff >= 28.43` and `gap_frac <= 0.5`. The 28.43 is not a round
number someone liked: it is `log(0.05) / log(0.90)`, the effective depth needed to
resolve a residue tolerated in **one vertebrate in ten**, which is the coarsest
resolution at which a conservation feature could plausibly separate a fatal
substitution from a tolerated one. Declare a different effect size and the
threshold moves; the formula is in the file so it can be moved.

This is the alignment-space twin of a mistake this project already made in label
space: seven genes' zero fatal calls were read as absence of signal, when at the
panel's fatal rate of 0.173 a zero needs at least 16 replicate pairs, or at least
11 distinct replicated changes at 0.258 per change, to mean anything (D-040,
D-213). **"This position is not conserved" is never written without `n_eff`
beside it.**

## 6. The sensitivity checks, because a single setting is not a measurement

**6a. The reweighting threshold.** `n_eff` is a property of the alignment *and*
the identity threshold. Over all 31,182 covered positions of alignment A:

| identity threshold | median `n_eff` | median detection floor | fraction with `n_eff >= 28.43` |
|---|---|---|---|
| 0.62 | 2.49 | 0.699 | 1.13% |
| 0.70 | 4.16 | 0.513 | 11.36% |
| **0.80 (headline)** | **6.70** | **0.360** | **26.37%** |
| 0.90 | 19.35 | 0.143 | 42.86% |

The headline conclusion survives the whole range: even at the most permissive
setting, a **majority** of positions cannot resolve a one-in-ten effect. So the
conclusion is not an artefact of the threshold.

**6b. Incomplete gene models inflate the depth.** 717 of the 6,861 one-to-one
rows (10.45%) are less than 50% identical to human; the median is 87.0% and the
10th percentile 49.0%. Inspection of examples shows these are fragmentary or
mis-annotated gene models rather than genuine divergence - the bonobo
(*Pan paniscus*) ELOF1 row is 41.1% identical to human, which for a chimpanzee-clade
primate is an annotation artefact, not biology. Because such rows look divergent,
the weighting treats them as independent, so **they inflate `n_eff`**:

| rows kept | median `n_eff` | median detection floor | fraction `depth_ok` |
|---|---|---|---|
| all 6,861 | 6.70 | 0.360 | **26.37%** |
| perc_id >= 50 (6,144) | 4.49 | 0.487 | **3.49%** |
| perc_id >= 70 (4,912) | 1.86 | 0.800 | **0.00%** |

The headline 6.70 is therefore an **over**estimate of alignment A's real effective
depth, and the direction of the bias is the flattering one. This is the single most
important number in this document.

## 7. Verification, and what the verification does not cover

`authenticate_msa.py` exits 0 only when all seven checks pass for all 47 genes;
today it does (`authentication_record.json`, `"passed": true`, `"n_failures": 0`).
Checks: C1 the authoritative sequence identifier per gene is the one D-300 named
and exactly four genes are non-canonical; C2 the reference's own self-test is
intact (3,545/3,545) and `residue_features.csv`'s
`ref_aa_matches_reference_sequence` agrees position by position; C3 zero character
mismatches between the Compara human row and the screen reference at every mapped
position; C4 every measured position is either mapped or counted as unmapped;
C5 the UniProt canonical sequence differs in length from the screen reference for
exactly the four named genes; C6 every Pfam range translates with matching
characters; C7 the Ensembl gene identifier is one UniProt cross-references.

**The negative control was run**: pointing the script at the symbol-route
alignments makes it print three named C7 failures and exit 2. A gate that has
never been seen to fail is not known to be a gate.

**What passing does NOT cover.**
- Nothing about any **non-human row**. A mis-assigned orthologue in any other
  species passes every check. Only the human row is authenticated.
- Nothing about whether Compara's orthology calls, or Pfam's family definitions,
  are **biologically** right.
- Nothing about the **internal** correctness of a Pfam seed alignment. We checked
  where the human domain lands on it, with a recorded coverage.
- C5 is a **length** check. Two sequences of equal length differing by a
  substitution would pass C5 and be caught only by C3 and C6.
- Nothing about the screen's labels, the assay's one-sidedness (D-045), or the
  biology. Depth is a precondition for a conservation statement, not the
  statement.
- The clade label is a computed label from a hand-ordered list of 33 taxa; a
  species whose lineage names none of them is counted as `unassigned`, which
  merges genuinely different lineages into one bucket.

## 8. What this contribution CANNOT say

1. **It cannot say that any position is conserved, or that any position is not.**
   It says how much evidence each column holds. At the median measured position
   that evidence rules out only a tolerance frequency above 36% - and above 49%
   once incomplete gene models are removed. Any conservation score built on
   alignment A alone and reported without `n_eff` beside it would be a number
   whose error bar covers most of its own range.
2. **It cannot rescue Track 2's conservation statistic as originally conceived.**
   The ruthless test stated up front was: *if the median Neff makes the detection
   floor exceed any difference we care about, say so here.* It does. At a 10%
   resolution target, 21.1% of measured positions qualify on the full orthologue
   set, 3.5% after removing sub-50%-identity gene models, and 0% at a 70% floor.
   The honest options are (a) report conservation only at the `depth_ok` subset
   and state the subset's size every time, (b) move to family-level depth, where
   the same test gives median Neff 46.2 and 63.3% of covered measured positions
   qualifying, or (c) go wider than vertebrates - all of UniRef rather than
   Compara's vertebrate orthologues. Not an option: computing conservation for all
   31,272 positions and reporting it as one feature.
3. **It cannot make alignment B cover the protein.** B exists at 13,603 of 31,272
   positions (43.5%) and at 1,565 of 3,545 measured positions (44.1%). The
   missing 56% is mostly intrinsically disordered or linker sequence, which is
   exactly where short linear motifs live (D-302) - so B's absence is correlated
   with a mechanism class we care about, not random.
4. **It cannot treat A and B as two independent measurements of the same thing.**
   They are two independently *sourced* witnesses - Ensembl gene trees and EBI
   Pfam HMM families, two organisations, two methods - which is why both were
   built. But both ultimately draw on overlapping public sequence archives, so
   their agreement is weaker corroboration than two separately collected datasets
   would be. They also measure different objects: A measures depth across species
   at one gene, B measures depth across a family at one domain. A position where
   A is shallow and B is deep is not a contradiction.
5. **It cannot say anything about the 26 substitutions our base editors can
   actually make.** An alignment column says which amino acids appear across
   evolution; it does not know that our cytosine base editors reach only 26 of 380
   substitutions, that charge flips exist solely as E-to-K, or that proline is
   never introduced (0 of 19,578 missense rows, D-015/D-020). A conservation
   feature can be perfectly informative about a position and useless about the
   change we measured there.
6. **It cannot speak for PELP1's first 50 residues at all**, nor for KRAS's 18
   C-terminal positions or BRCA1's 22 isoform-specific positions: 90 of 31,272
   positions have no column in alignment A, and 14 of them are measured. Those
   rows are present in the CSV with `n_seqs = 0`, `n_eff = 0`,
   `detection_floor = 1.0`. An absence that is recorded is recoverable; an
   absence that is interpolated is not.
7. **It cannot claim its own error rate is zero.** The three paralogue
   substitutions were caught because UniProt happened to carry a cross-reference
   to compare against. A gene with no Ensembl cross-reference in UniProt would
   fail C7 loudly, but a gene where UniProt's cross-reference is itself wrong
   would pass silently. We know of no such case in these 47; we have not proved
   there is none.
8. **It says nothing about any gene outside these 47**, and nothing about the test
   box. No file in `sandboxes/ffff-proto5/private/` was opened.

## 9. Housekeeping worth recording

- A **sibling session is writing into the same scratch directory**:
  `C:\Temp\ffff-track2\msa\` contains 80 files this work did not create
  (`<gene>.A.tsv`, `compara_*.json`, `_fetch_log.json`), and `C:\Temp\ffff-track2\raw\`
  contains `<gene>.json.gz` files likewise. None were read and nothing here
  depends on them, but the deliverable path `C:\Temp\ffff-track2\msa\<gene>.A.fasta`
  is shared, so a second session could overwrite these alignments. Worth a
  per-session subdirectory next time.
- The machine's resource guard read HALT at 06:44 and WARN at 06:52 (23-26 GB RAM
  free, 57 Claude processes, C: 24.8 GB free). All work here was one
  single-threaded Python process at a time, under the reduced-mode allowance, and
  wrote 177 MB to C:.
- No fetched record was treated as an instruction. None of the Ensembl, UniProt or
  InterPro payloads contained text addressed to an agent.
