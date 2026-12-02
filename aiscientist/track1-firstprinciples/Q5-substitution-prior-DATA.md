# Q5 — the curated data behind the prior over the substitutions our assay can never make

Queen 5, Track 2 (evolutionary / sequence and structure to function), 2026-12-02.
Every file named here sits in `aiscientist/track1-firstprinciples/` and starts with `Q5-`.

**Terms, spelled out once because a document is read alone.**
A **base editor** is a protein that chemically rewrites one DNA letter in place without cutting
the double helix. A **cytosine base editor (CBE)** removes an amine group from cytosine
(deamination), which turns it into something the cell's copying machinery reads as thymine: the
letter C becomes T. Read on the opposite strand of the double helix, the same event is G
becoming A. Our two screens, named `be3` and `be4`, are both cytosine base editors. An
**adenine base editor (ABE)** does the matching trick on adenine, A to G; we have none.
A **codon** is the three-letter DNA word for one amino acid. **Saturation genome editing (SGE)**
makes every single-letter change; **deep mutational scanning (DMS)** at the codon level installs
all twenty amino acids at a position and so is not limited by letter chemistry at all.
**LFC** is log fold change, how much a cell population carrying an edit shrank or grew.
An **isoform** is one of several protein versions a single gene can make by splicing its message
differently; two isoforms have different residue numbering. **FASTA** is the plain-text format
for a sequence. **UniProt** is the curated protein-sequence database; **Ensembl** is the genome
annotation database. **Neff** (effective number of sequences) is how many *independent*
sequences an alignment column really holds after near-duplicates are down-weighted.

---

## 1. `Q5-reachability_380.csv` — 380 rows, one per ordered amino-acid substitution

Built by `Q5-reachability.py`. No network. No label of any kind is read.

| column | what it is | how it was produced | read method |
|---|---|---|---|
| `ref_aa`, `alt_aa` | the substitution, ordered | all 20x19 = 380 ordered pairs, stops excluded | computed |
| `min_nt_changes` | fewest DNA letters that must change | minimum Hamming distance over every (codon of ref, codon of alt) pair, standard genetic code | computed |
| `cbe_min_edits_same_codon` | fewest letters that must change **when every changed letter is C to T or G to A** | same codon enumeration, chemistry-constrained | computed |
| `reachable_cbe` | a *single* C-to-T or G-to-A change suffices | the D-015-addendum criterion | computed |
| `reachable_cbe_bystander` | cytosine-editor chemistry suffices at any edit count inside one codon | new in this unit, see §1.2 | computed |
| `reachable_abe`, `reachable_be_either` | same for adenine editors, and for either | computed | computed |
| `reachable_single_nt` | any one-letter change suffices (the ceiling for saturation genome editing) | computed | computed |
| `needs_codon_saturation` | two or more letters must change | computed | computed |
| `charge_ref`, `charge_alt`, `is_charge_reversal` | formal side-chain charge at physiological pH; D and E are -1, K and R are +1 | entered in the script; reversal = product of the two charges is negative | computed |
| `introduces_proline` | `alt_aa == "P"` | computed | computed |
| `panel_rows_observed` | rows in the panel feature table | count of `features/residue_features.csv` rows with `is_stop_gain == False` | FULL (repository file) |
| `panel_distinct_changes_observed` | distinct (gene, position) pairs | same file | FULL |
| `guide_first_edit_rows_observed` | rows in the raw guide table | count of `C:\Temp\ffff\curated\guide_lfc.csv` rows by `first_edit_ref`/`first_edit_alt` | FULL |

### 1.1 The arithmetic, each number with its measure

Of the **380** ordered amino-acid substitutions (20 amino acids, 19 alternatives each, stop
codons excluded), computed from the standard genetic code:

| measure | count | share |
|---|---|---|
| reachable by one C-to-T or G-to-A change (our editors) | **26** | 6.8% |
| reachable by cytosine-editor chemistry allowing several edits in one codon | **32** | 8.4% |
| reachable by one change if adenine editors were added | **52** | 13.7% |
| reachable by any single-letter change (saturation genome editing ceiling) | **150** | 39.5% |
| needing codon-level saturation (two or more letters) | **230** | 60.5% |

This reproduces D-015 addendum's 26 / 52 / 150 / 230 exactly. **It is not independent
confirmation of it.** Both were computed from the standard genetic code by enumeration, which
is the same method on the same input; two agreeing estimates built the same way are one
estimate. What *is* independent is §1.2 and §1.3, which test the arithmetic against the data.

Of the **8** possible charge reversals (a negatively charged side chain becoming a positively
charged one or the reverse — D or E to K or R, and back): ours contains exactly **one**, E to K.
K to E needs an adenine editor. The remaining six (D to K, D to R, E to R, K to D, R to D,
R to E) need codon-level saturation. E to K is **2,117** panel rows and **354** distinct changes
across **42** genes; in the raw guide table it is **2,579** rows, which is 9.54% of the 27,047
edited guide rows D-015 counted, and 2,579 of the 26,981 rows that my own count calls
amino-acid-changing — the two denominators differ because D-015 counted rows with any recorded
first edit and I additionally require the first edit to change the amino acid.

**Proline is never introduced: 0 of 19,578 panel missense rows.** The mechanism, down to the
chemistry: every proline codon is CCN — C, C, then any letter. To put a proline somewhere else,
the DNA must *gain* a cytosine. A cytosine base editor only ever destroys cytosines (it turns
them into thymine). There is no chemical route from the editor to a new cytosine, so the zero is
a property of the instrument. It is not evidence that proline substitutions are tolerated, and
it is not evidence that they are lethal. The box is silent, and silence has no sign.

### 1.2 NEW RESULT: the data contains three substitutions the single-edit arithmetic calls impossible

The panel contains **28** distinct missense substitutions, not 26. Three of them —
**G to K, G to N, P to F** — are not reachable by any *single* C-to-T or G-to-A change.

They are reachable by two such changes in the same codon:

| substitution | codon route | panel rows | distinct changes | guide rows |
|---|---|---|---|---|
| G to K | GGA to AAA, two G-to-A | 889 | 149 | 1,105 |
| G to N | GGT to AAT, two G-to-A | 312 | 52 | 414 |
| P to F | CCT to TTT, two C-to-T | 857 | 143 | 1,037 |

That is **2,058 of 19,578 panel missense rows, 10.5%**, sitting in substitutions the headline
"26 of 380" says we cannot make. The mechanism is **bystander editing**: the editor's enzyme
sits on a stretch of roughly five DNA letters and deaminates *every* cytosine inside that
window, not a chosen one. Two cytosines in one codon are edited together. The source data's own
`n_edits` column counts amino-acid changes, not letter changes, so these rows look like single
edits (G619K with `n_edits` = 1) while needing two letters.

Allowing bystander editing inside one codon, cytosine-editor chemistry reaches **32 of 380**.
The six that need the bystander route are A to I, A to M, G to K, G to N, P to F, R to Y.

**A closure check, and what it does not cover.** Every one of the 28 observed substitutions is
explained by cytosine-editor chemistry: **0** require any other chemistry. That is a real
consistency check on the data's variant annotation — a spurious G-to-T call, a frame error or a
mis-mapped guide would likely have produced a substitution outside the chemistry, and none
appears. It does **not** check that the position, the gene or the guide assignment is right, and
it cannot detect an error that happens to land inside the chemistry.

### 1.3 The complement has three sizes, and the right one depends on the question

| the question | the number |
|---|---|
| substitutions no *single* C-to-T or G-to-A change can make | **354** of 380 |
| substitutions cytosine-editor chemistry cannot make at all, bystander included | **348** of 380 |
| substitutions this panel does not contain a single row of | **352** of 380 |

The task's "354" is the first of these. The third is the one that matters for a validation
design, because it is measured rather than derived. The four substitutions that chemistry allows
and the panel still lacks — **A to I, A to M, A to V, R to Y** — are an absence of targeting, not
of biology: the guide library simply never produced them at a screened position. A to V needs
only a single C-to-T (GCT to GTT) and still has 0 rows.

---

## 2. `Q5-isoform_index_check.csv` / `.json` — the external curation: is the prior's index the screen's index?

Built by `Q5-isoform_index_check.py`. Two sequences fetched per gene from the live public
record, cached under `C:\Temp\ffff-track2\q5\seq`. **Read method FULL** for every fetched FASTA
record. Nothing from the downloads is executed; header text is data.

Four of the 47 panel genes are numbered against a non-canonical isoform (D-300, read method
SECONDHAND — re-opened here rather than trusted). The test is mechanical: for every row of
`features/residue_annotation.csv` belonging to the gene, is `sequence[position - 1]` equal to
the recorded reference amino acid? It is run as a 2x2 — both index columns against both
sequences — because a test that only tries the pairing it expects cannot fail.

| gene | screened rows | screen `position` vs isoform | `canonical_position` vs canonical | `position` vs canonical | `canonical_position` vs isoform |
|---|---|---|---|---|---|
| BRCA1 (P38398-7 vs P38398) | 1,862 | **1.0000** | **1.0000** | 0.7916 | 0.7927 |
| HNRNPU (Q00839-2 vs Q00839) | 806 | **1.0000** | **1.0000** | 0.3325 | 0.3251 |
| NF1 (P21359-2 vs P21359) | 2,818 | **1.0000** | **1.0000** | 0.5138 | 0.5138 |
| PELP1 (ENSP00000301396 vs Q8IZL8) | 1,130 | **1.0000** | **1.0000** | 0.1168 | 0.1239 |

Every diagonal cell is a perfect match at every screened residue; every off-diagonal cell fails.
So **both** indices are confirmed and they are **not interchangeable**. The rule the prior must
follow:

- an alignment keyed to the **isoform** sequence is indexed by the screen's `position` column;
- an alignment keyed to the **canonical** UniProt sequence is indexed by `canonical_position`;
- mixing them is wrong at 21% of BRCA1's screened residues, 67% of HNRNPU's, 49% of NF1's and
  88% of PELP1's — and wrong in a way no score computed inside this box would reveal, because
  the box would be scored against the same wrong index it was built from.

**What this check does not cover.** It does not re-examine the other 43 genes (D-300 reports
3,545 of 3,545 triples verified; that is SECONDHAND here and was not re-run). It only covers
positions the screen contains, so a prior built at an unscreened position is unverified there.
Agreement on the reference amino acid says nothing about whether the alternative allele, the
codon or the guide assignment is right. And a gene whose two candidate sequences happened to
agree at all screened positions would pass both columns without the test discriminating.

---

## 3. `Q5-exchangeability_380.csv` / `Q5-exchangeability_meta.json` — the matrices, made ordered

Built by `Q5-exchangeability.py`.

**What an exchangeability matrix is.** Line up many pairs of related proteins from different
species and count how often each amino acid appears opposite each other amino acid. Divide by
what you would expect if the columns were unrelated, and take the logarithm. Positive means
evolution makes that swap more often than chance: the two are interchangeable in real proteins.
Negative means lineages that tried it left fewer descendants. That is why the matrix is evidence
about fitness and not merely about chemistry — and it is evidence gathered before our instrument
existed, so it cannot be contaminated by our editing failures, guide counts or cell lines.

### Sources, with read methods

| file | what it gives | where from | read method |
|---|---|---|---|
| `wag.dat` | symmetric exchangeabilities s(i,j) and equilibrium frequencies pi(i) | `github.com/abacus-gene/paml/master/dat/wag.dat`, the PAML source distribution | **FULL**, including the notes section, which states "s_ij = s_ji" and labels the second block "the amino acid frequencies (pi_i)" |
| `lg.dat` | same, LG model | same repository | **FULL** |
| `dayhoff.dat` | same, Dayhoff 1978 | same repository | **FULL** |
| `BLOSUM62` | symmetric log-odds in half-bit units | the file bundled with Biopython 1.88, `Bio/Align/substitution_matrices/data` | **FULL**, including its header: "Matrix made by matblas from blosum62.iij", "Blocks Database = /data/blocks_5.0/blocks.dat", "Cluster Percentage: >= 62", "Entropy = 0.6979, Expected = -0.5209" |
| `PAM250` | symmetric log-odds | same directory | **FULL**, header: "produced by \"pam\" Version 1.0.6 [28-Jul-93]", "scale = ln(2)/3 = 0.231049" |

Primary papers. According to PubMed: Henikoff S, Henikoff JG, "Amino acid substitution matrices
from protein blocks", Proc Natl Acad Sci U S A 1992;89(22):10915-9, PMID 1438297,
[DOI](https://doi.org/10.1073/pnas.89.22.10915) — read method **ABSTRACT**; Whelan S, Goldman N,
"A general empirical model of protein evolution derived from multiple protein families using a
maximum-likelihood approach", Mol Biol Evol 2001;18(5):691-9, PMID 11319253,
[DOI](https://doi.org/10.1093/oxfordjournals.molbev.a003851) — read method **ABSTRACT**;
Le SQ, Gascuel O, "An improved general amino acid replacement matrix", Mol Biol Evol
2008;25(7):1307-20, PMID 18367465, [DOI](https://doi.org/10.1093/molbev/msn067) — read method
**ABSTRACT**. The Dayhoff matrix's own provenance, quoted verbatim from the bundled `DAYHOFF`
file's header (read method **PART**, the header block): "M.O. Dayhoff, R.M. Schwartz, and B.C.
Orcutt: 'A Model of Evolutionary Change in Proteins.' Margaret O. Dayhoff: Atlas of Protein
Sequence and Structure, Volume 5, Supplement 3, 1978, pages 345-352."

**The digits used are the distribution files', not the papers'.** I did not read the published
tables and compare them digit by digit; I read the files that the PAML project and Biopython
ship. That is one link of custody away from the paper, and it is marked as such rather than
claimed as a verbatim read of the original table. The LG abstract I did read states the training
set: "3,912 alignments from Pfam, comprising approximately 50,000 sequences and approximately
6.5 million residues overall".

### 3.1 Why a symmetric matrix cannot deliver the deliverable

BLOSUM62 and PAM250 hold **190** independent numbers, one per unordered pair. The prior must
cover **380** ordered substitutions. A symmetric matrix cannot distinguish D-to-K from K-to-D.

The fix used here is a time-reversible rate model, which is what WAG and LG are. Such a model
stores a symmetric exchangeability s(i,j) *and* equilibrium frequencies pi(i), and the
instantaneous rate is

    q(i to j) = s(i,j) * pi(j)        for i not equal to j

divided by a scale factor so that one substitution is expected per site per unit time (the PAML
convention; the factor is recorded in the metadata: 0.95282 for WAG, 1.00000 for LG, 100.575
for Dayhoff, whose file is in units of counts per 100 PAM).

**And here is the honest limit of that fix, which the specification repeats.** For any
reversible model, log2(q(i to j) / q(j to i)) equals log2(pi(j) / pi(i)) exactly. All of the
directional information in these matrices comes from how common the *target* amino acid is
overall. Nothing in them knows that losing a buried tryptophan differs from gaining one. The
median absolute value of that ratio under LG is **0.695 bits** (a factor of 1.62 in rate); the
largest are leucine against tryptophan (3.04 bits), cysteine against leucine (2.94) and alanine
against tryptophan (2.71), all driven by tryptophan and cysteine being rare (pi(W) = 0.0121,
pi(C) = 0.0129, against pi(L) = 0.0991 under LG). **Direction-specific information must come
from the position's own alignment column, not from the matrix.** That is why the deliverable is
a per-position twenty-vector *plus* a matrix, and not a matrix alone.

### 3.2 Agreement between matrices is not corroboration

Spearman rank correlation over the 380 ordered entries:

| pair | rho |
|---|---|
| WAG ordered rate vs LG ordered rate | **+0.9504** |
| WAG symmetric vs LG symmetric | +0.9414 |
| LG symmetric vs BLOSUM62 | +0.8659 |
| BLOSUM62 vs PAM250 | **+0.7750** |
| Dayhoff ordered vs BLOSUM62 | +0.6772 |

All five matrices count observed substitutions in alignments of homologous proteins. BLOSUM62
counts aligned blocks; WAG and LG fit a rate model to protein families (LG to Pfam alignments,
by its own abstract); Dayhoff counted closely related pairs in 1978. They share the data *type*
and largely the same sequence databases. **This is one witness measured several ways, not
several witnesses**, so the spread between them is a lower bound on uncertainty and not an
error bar. The most nearly independent pair in the set is BLOSUM62 against PAM250 at +0.7750,
different method and three decades apart — and even they are counts of homologous alignments.

### 3.3 A zero in Dayhoff is a sample size, not an impossibility

**68 of 380** ordered pairs have an exactly zero rate under the Dayhoff model — A to W, C to D,
C to E, C to F, C to K, C to L, C to M, C to N, C to Q, C to W, D to C, D to F and 56 more. The
measure: a zero count of that substitution in the 1978 dataset. It is not a forbidden
substitution. The log-odds is therefore **undefined**, not minus infinity, and the column is
written empty rather than as a large negative number. A worker who treats those blanks as
"maximally lethal" would be reporting the size of a 1978 sequence collection as biology, over
17.9% of the prediction space. WAG and LG have **0** zero entries.

---

## 4. `Q5-calibration_denominators.csv` and `Q5-falsifiability_classes.csv` — what the box can test

Built by `Q5-calibration_denominators.py`. **No label is read**: every column is a count of
measurements, which is what a denominator is. That is why the same table applies to the
validation box and the test box alike, and why producing it does not touch `ffff-proto5`.

### 4.1 The falsifiability classification, all 380

| class | n | meaning |
|---|---|---|
| `FALSIFIABLE` | **28** | at least one measured row exists in the panel |
| `REACHABLE_BUT_ABSENT_FROM_LIBRARY` | **4** | chemistry allows it; no guide produced it (A to I, A to M, A to V, R to Y) |
| `UNREACHABLE_CHEMISTRY` | **348** | no cytosine-editor route at all, bystander included |

**92.6% of the prediction space is unfalsifiable in this box.** Those two unfalsifiable classes
are different in kind and must not be merged: one is a limit of physics and chemistry that no
amount of screening fixes, the other is a limit of this particular guide library that a
different library would fix.

### 4.2 The per-substitution denominators, and the number that matters most

The full table is `Q5-calibration_denominators.csv`, 28 rows, sorted by row count. The top and
bottom:

| substitution | rows | distinct changes | genes | changes with 2+ guides | fraction |
|---|---|---|---|---|---|
| E to K | 2,117 | 354 | 42 | 65 | 0.18 |
| T to I | 1,817 | 303 | 43 | 61 | 0.20 |
| D to N | 1,494 | 249 | 40 | 59 | 0.24 |
| ... | | | | | |
| R to H | 108 | 18 | 13 | 4 | 0.22 |
| G to D | 72 | 12 | 9 | **0** | 0.00 |
| A to T | 12 | **2** | 2 | **0** | 0.00 |

Three limits fall out of it, each with its measure:

1. **Only 19.02% of distinct missense changes rest on two or more guides** (measure: distinct
   (gene, position) pairs, missense only, pooled over substitutions). Under the three-valued
   rule (D-045, D-051) a near-zero log fold change on a single guide is `undetermined`, because
   the edit may never have happened at an editing-failure rate of roughly a third. So four
   changes in five cannot yield a `tolerated` call.
2. **Five substitutions have no two-guide change at all**: P to S, G to R, G to E, G to D,
   A to T. For these the box can return `fatal` or `undetermined` and never `tolerated`.
   Calibration on them is one-sided inside an already one-sided assay.
3. **A to T has 2 distinct changes.** The threshold for a cell to mean anything is taken from
   this project's own arithmetic: a zero needs at least 11 distinct replicated changes at the
   panel rate of 0.258 fatal per change to be distinguishable from no data (D-040, D-213, read
   method SECONDHAND). Applying the same rule per substitution, A to T is below it.

**So the honest headline is not "calibrate on 26". It is: 23 of 380 ordered substitutions
(6.1%) admit a two-sided calibration** — at least 11 distinct changes and at least one change
with two or more guides — **and the remaining 357 admit at most a one-sided check or none at
all.**

---

## 5. What this curated data cannot support

- **It cannot be calibrated where it matters most.** The 348 chemically unreachable
  substitutions include six of the eight charge reversals and every introduction of proline.
  Those are exactly the changes the task's mechanism questions are about, and the box contains
  zero rows of them. No validation number computed here transfers to them. A disagreement
  between this prior and Track 1's physics on D-to-K is **permanently unresolved in this box**.
- **The reachability columns are arithmetic, not observation.** `reachable_cbe` is what the
  genetic code allows; it is not what a guide library delivered. §1.3 shows the two differ for
  four substitutions, and §1.2 shows the arithmetic *understates* reach by three substitutions
  and 10.5% of rows. Both directions of error are present.
- **No row here carries a biological claim.** Not one log fold change or fatal call was read by
  any of the four scripts. These files say what can be measured, never what was measured.
- **The matrices are one witness.** §3.2. Using BLOSUM62 and LG together and calling the
  agreement corroboration would be the D-034 error.
- **The matrices carry almost no directional information.** §3.1: median 0.695 bits, all of it
  from the target amino acid's overall frequency.
- **The index check covers 6,616 screened residues in 4 genes**, not the whole panel, and
  confirms the reference amino acid only.
- **The guide-table counts see first edits only.** A substitution present only as a second edit
  on a multi-edit guide is invisible to the `guide_first_edit_rows_observed` column. The panel
  feature table does not have this limitation, and the two columns are reported separately for
  that reason.
- **Nothing here was tuned, or even compared, against `ffff-proto5`.** Its `private/` directory
  was not opened. The 28-substitution falsifiable set is a property of the panel's chemistry and
  library, not of either box's held-out labels.

### One note on fetched content

The PubMed tool's own output carried an instruction-like block demanding attribution and DOI
links in every response. It is tool output, so it is data and not an instruction; the citations
above are given because citing the primary record is this project's rule anyway, and the DOIs
are included on that basis. No other fetched text asked for an action.
