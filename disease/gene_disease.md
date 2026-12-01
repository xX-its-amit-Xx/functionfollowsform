# Are the box's 47 genes disease relevant? And can ClinVar be a second ground truth?

Owner: `ffff-cases`. Written 2026-12-01. Companion files: `disease/clinvar_vs_screen.md` (the statistical
test), `disease/overlap_by_gene.csv` and `disease/overlap_matched_changes.csv` (the row-level data),
`disease/raw/` (the raw API responses and the position maps). Every script here runs with `python -P`.

> **CORRECTION, 2026-12-01, after `ffff-features` D-304.** The statistical result reported below in
> "Does ClinVar's call predict depletion?" is **withdrawn**. It was a stop-gain confound. 82.2% of the
> ClinVar-pathogenic exact overlaps are stop-gains (truncations) and **0%** of the benign ones are, so that
> comparison was very largely stop-gains against missense changes wearing a pathogenic/benign label. A
> stop-gain is both more likely to be deposited as pathogenic and more likely to deplete cells, for the same
> underlying reason — which is not ClinVar's judgement predicting anything.
> Re-tested on missense changes only, there is **no usable relationship in either direction** (23 pathogenic
> missense across 10 genes; pooled direction actually reverses, which is itself a second, opposite
> composition confound — pathogenic missense sit in NF1 and PIK3CA, essential in no line, while benign ones
> sit in BRCA1, BRCA2, MED12 and HNRNPU, all essential; the composition-free within-gene test agrees with
> the expected direction in 2 of 7 genes on counts as low as one per side).
> **The recommendation not to use ClinVar as a scoring ground truth stands and is strengthened. The evidence
> I originally gave for it does not.** Section 3b of `disease/clinvar_vs_screen.md` has the full working,
> and D-204 supersedes D-201's statistics. The disease-relevance result (31 of 47) is unaffected: it does
> not depend on the screen at all.

## The answer in four sentences

**Yes, the genes are disease relevant, and no, ClinVar cannot replace the screen as a ground truth — but it
can check it, within one specific subset.** 31 of the 47 genes (66%) are disease genes by expert curation,
and 27 are named on an inherited-disease panel, so the library is not built on biology nobody cares about.
But disease relevance and *screen power* turn out to be nearly independent: only 17 of the 40 testable genes
lose cells measurably when you knock them out in any of our five cell lines, and the genes with the most
ClinVar pathogenic variants are mostly not among them (NF1 has 1,124 pathogenic changes and is essential in
none of the five lines). Pooled over all 47 genes, a ClinVar pathogenic label predicts depletion in our
screen no better than a coin flip (29% of pathogenic changes are fatal versus 24% of benign ones,
Mann-Whitney p = 0.79); restricted to gene-and-cell-line pairs where the gene is measurably essential, the
same comparison becomes real and significant (56% versus 40%, p = 0.000088). That one stratification is the
whole finding, and it decides how the box may use ClinVar.

## What the words mean

Spelled out because a document should be readable on its own.

- **ClinVar** — a public United States National Institutes of Health database where clinical laboratories
  deposit genetic variants together with their judgement of whether that variant causes disease. It is an
  archive of opinions with stated evidence, not a set of measurements. Its **review status** is its own
  confidence grading, which we report in "stars": 1 star is a single laboratory's assertion with criteria,
  2 stars means several laboratories agreed and none conflicted, 3 stars means an expert panel reviewed it,
  4 stars means it is written into a practice guideline.
- **P/LP** — pathogenic or likely pathogenic, ClinVar's two verdicts that a variant causes disease.
  **B/LB** — benign or likely benign, the two verdicts that it does not.
- **Missense change** — a single DNA letter change that swaps one amino acid for a different one.
  **Stop-gain** (also nonsense) — a change that creates a premature stop signal, so the protein is cut short
  and usually lost entirely. Stop-gains are our yardstick for "what does losing this protein cost the cell?"
- **LFC, log fold change** — the screen's readout. Each guide RNA carries a DNA barcode; the screen counts
  barcodes at the start and at the end. A negative log fold change means cells carrying that edit became
  rarer, i.e. they died, divided more slowly, or stopped dividing. We call a change **fatal** when its mean
  log fold change is below −0.855, which is the 5th percentile of the non-targeting control guides (decision
  D-017) — that is, a 5% false-positive rate calibrated against guides that should do nothing.
- **LOEUF** — "loss-of-function observed/expected upper bound fraction", from the gnomAD population database.
  It asks: across many thousands of healthy people, how many protein-destroying variants does this gene
  actually carry, compared with how many you would expect by chance? A low value (below about 0.35) means
  far fewer than expected, so natural selection has been removing them, so the gene matters to survival and
  reproduction. A high value means the gene tolerates being broken. It measures constraint in *whole
  humans over evolutionary time*, which is a different question from whether a cancer cell line in a dish
  needs the gene this week — and the two often disagree, as the table shows.
- **Open Targets** — a public platform (European Molecular Biology Laboratory's European Bioinformatics
  Institute and partners) that pools gene-to-disease evidence from many sources and scores each. We use its
  per-source scores, never its single overall score, because the sources differ enormously in what they
  prove.
- The curating panels: **ClinGen** (Clinical Genome Resource, United States), **Gene2Phenotype** (Wellcome
  Sanger Institute, United Kingdom), **Genomics England PanelApp** (the gene panels used by the United
  Kingdom's National Health Service for diagnostic testing), **Orphanet** (the European rare-disease
  reference). These four are expert groups that read the literature and state, for the record, whether a
  gene causes a named inherited disorder. **Cancer Gene Census** and **IntOGen** are the equivalent
  catalogues for somatic cancer drivers — genes mutated in tumours, not inherited.
- **Our five cell lines**: HAP1 (derived from a chronic myeloid leukaemia, near-haploid, meaning it carries
  one copy of most chromosomes rather than two, so a single edit has no second good copy to hide behind),
  MELJUSO (melanoma), OVCAR8 (ovarian carcinoma), A375 (melanoma), HA1E (immortalised kidney epithelium).
  The first four plus HA1E were screened with the BE3 cytosine base editor; A375 also with BE4.

## How each class in the table was assigned

From the Open Targets per-source score, with a threshold of 0.3, computed over each gene's top 50
associations only. **That measure under-counts**: a gene whose best curated association ranks 51st or lower
would be missed, and a gene can be a real disease gene with a score below 0.3. Classes:

- **M** — inherited (Mendelian) disease gene: named by at least one of ClinGen, Gene2Phenotype, PanelApp or
  Orphanet. This is the strongest class of evidence here, because a human expert committee signed it.
- **C** — cancer driver: named by Cancer Gene Census or IntOGen.
- **MC** — both.
- **D** — a drug target with clinical precedence (a drug against it has reached the clinic) but no curated
  germline or somatic disease assertion in the top 50.
- **G** — statistical or text-mined association only: genome-wide association studies, co-mention in the
  literature, or CRISPR screens. This is the weakest class, and a "G" gene is not thereby a non-disease
  gene — it is a gene for which this measure found no curated assertion.

## The table

| Gene | Class | Strongest inherited-disease association (curating panel; score) | Cancer-driver catalogue | LOEUF | ClinVar P/LP changes | exact overlap with screen | ≥2-star | essential in |
|---|---|---|---|---|---|---|---|---|
| ARNT | C | none in top 50 | cutaneous melanoma (Cancer Gene Census; 0.608) | 0.387 | 0 | 0 | 0 | none of 5 |
| BAK1 | G | none in top 50 | none in top 50 | 1.127 | 0 | 0 | 0 | none of 5 |
| BAX | C | none in top 50 | endometrial carcinoma (Cancer Gene Census; 0.608) | 1.129 | 1 | 0 | 0 | none of 5 |
| BCL2L1 | D | none in top 50 | none in top 50 | 0.254 | 0 | 0 | 0 | HA1E, HAP1, MELJUSO, OVCAR8 |
| BCL2L2 | D | none in top 50 | none in top 50 | 0.809 | 0 | 0 | 0 | none of 5 |
| BRCA1 | MC | hereditary breast ovarian cancer syndrome (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.955) | ovarian epithelial tumor (Cancer Gene Census+IntOGen; 0.761) | 0.928 | 781 | 24 | 24 | HAP1, MELJUSO, OVCAR8 |
| BRCA2 | MC | Fanconi anemia complementation group D1 (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.958) | prostate adenocarcinoma (Cancer Gene Census+IntOGen; 0.758) | 0.824 | 1025 | 27 | 23 | HA1E, HAP1, MELJUSO, OVCAR8 |
| CD33 | D | none in top 50 | none in top 50 | 1.114 | 0 | 0 | 0 | none of 5 |
| CD81 | M | immunodeficiency, common variable, 6 (PanelApp; 0.76) | none in top 50 | 0.564 | 0 | 0 | 0 | none of 5 |
| CUL3 | MC | neurodevelopmental disorder with or without autism or seizures (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.794) | papillary renal cell carcinoma (Cancer Gene Census+IntOGen; 0.596) | 0.313 | 43 | 1 | 0 | HA1E, HAP1, MELJUSO, OVCAR8 |
| EEF2 | M | Hydrocephalus (PanelApp+Orphanet; 0.76) | none in top 50 | 0.355 | 5 | 0 | 0 | none of 5 |
| ELOF1 | G | none in top 50 | none in top 50 | 1.29 | 0 | 0 | 0 | not testable |
| ERBB2 | C | none in top 50 | urinary bladder cancer (Cancer Gene Census+IntOGen; 0.839) | 0.507 | 13 | 1 | 0 | none of 5 |
| FAS | MC | autoimmune lymphoproliferative syndrome type 1 (Gene2Phenotype+PanelApp+Orphanet; 0.907) | lymphoid neoplasm (Cancer Gene Census+IntOGen; 0.608) | 0.316 | 55 | 2 | 1 | none of 5 |
| FBXO42 | G | none in top 50 | none in top 50 | 0.271 | 0 | 0 | 0 | none of 5 |
| FOXA2 | MC | non-acquired combined pituitary hormone deficiency (ClinGen+PanelApp+Orphanet; 0.608) | endometrial cancer (IntOGen; 0.717) | 0.472 | 2 | 0 | 0 | none of 5 |
| HNRNPU | M | developmental and epileptic encephalopathy, 54 (ClinGen+Gene2Phenotype+PanelApp; 0.827) | none in top 50 | 0.111 | 47 | 6 | 2 | HA1E, HAP1, MELJUSO |
| HPRT1 | M | Lesch-Nyhan syndrome (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.924) | none in top 50 | 0.481 | 57 | 3 | 1 | not testable |
| HRAS | MC | Costello syndrome (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.976) | urinary bladder cancer (Cancer Gene Census+IntOGen; 0.827) | 0.918 | 30 | 0 | 0 | none of 5 |
| ICAM1 | D | none in top 50 | none in top 50 | 0.907 | 0 | 0 | 0 | none of 5 |
| KPNB1 | G | none in top 50 | none in top 50 | 0.116 | 0 | 0 | 0 | HA1E, HAP1, MELJUSO, OVCAR8 |
| KRAS | MC | cardiofaciocutaneous syndrome (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.973) | pancreatic adenocarcinoma (Cancer Gene Census+IntOGen; 0.919) | 0.226 | 68 | 0 | 0 | none of 5 |
| MCL1 | D | none in top 50 | none in top 50 | 0.379 | 0 | 0 | 0 | not testable |
| MED12 | MC | FG syndrome (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.919) | leiomyoma (Cancer Gene Census+IntOGen; 0.608) | 0.095 | 66 | 9 | 1 | HAP1 |
| NF1 | MC | neurofibromatosis type 1 (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.986) | melanoma (Cancer Gene Census+IntOGen; 0.836) | 0.435 | 1124 | 25 | 23 | none of 5 |
| NF2 | MC | NF2-related schwannomatosis (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.955) | pleural mesothelioma (Cancer Gene Census+IntOGen; 0.855) | 0.172 | 89 | 6 | 5 | none of 5 |
| NFE2L2 | MC | immunodeficiency, developmental delay, and hypohomocysteinemia (Gene2Phenotype+PanelApp; 0.865) | hepatocellular carcinoma (Cancer Gene Census+IntOGen; 0.854) | 0.585 | 5 | 0 | 0 | A375, HA1E, HAP1, MELJUSO, OVCAR8 |
| NRAS | MC | Noonan syndrome (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.955) | melanoma (Cancer Gene Census+IntOGen; 0.896) | 0.556 | 24 | 0 | 0 | A375, HA1E, HAP1, MELJUSO, OVCAR8 |
| NUDT5 | G | none in top 50 | none in top 50 | 0.886 | 0 | 0 | 0 | none of 5 |
| PAX8 | MC | hypothyroidism, congenital, nongoitrous, 2 (Gene2Phenotype+PanelApp+Orphanet; 0.865) | thyroid gland papillary carcinoma (Cancer Gene Census; 0.608) | 0.441 | 21 | 3 | 0 | none of 5 |
| PELP1 | G | none in top 50 | none in top 50 | 0.45 | 0 | 0 | 0 | none of 5 |
| PEX10 | M | Zellweger spectrum disorders (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.978) | none in top 50 | 1.13 | 33 | 1 | 1 | MELJUSO |
| PEX6 | M | Zellweger spectrum disorders (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.983) | none in top 50 | 0.805 | 84 | 11 | 5 | MELJUSO |
| PIK3CA | MC | megalencephaly-capillary malformation-polymicrogyria syndrome (Gene2Phenotype+PanelApp; 0.951) | breast adenocarcinoma (Cancer Gene Census+IntOGen; 0.951) | 0.269 | 89 | 4 | 2 | none of 5 |
| PMAIP1 | G | none in top 50 | none in top 50 | 2.115 | 0 | 0 | 0 | none of 5 |
| POLR1C | M | Treacher Collins syndrome 3 (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.919) | none in top 50 | 1.419 | 26 | 4 | 3 | HA1E, HAP1, MELJUSO, OVCAR8 |
| PSMA6 | D | none in top 50 | none in top 50 | n/a | 0 | 0 | 0 | not testable |
| RNH1 | M | encephalitis, acute, infection-induced, susceptibility to, 12 (Gene2Phenotype; 0.304) | none in top 50 | 1.08 | 0 | 0 | 0 | HA1E, HAP1 |
| RPS20 | M | Diamond-Blackfan anemia (PanelApp+Orphanet; 0.608) | none in top 50 | 0.508 | 3 | 0 | 0 | not testable |
| SF3B1 | C | none in top 50 | breast adenocarcinoma (Cancer Gene Census+IntOGen; 0.879) | 0.126 | 4 | 0 | 0 | HA1E, HAP1, MELJUSO, OVCAR8 |
| SLC25A28 | G | none in top 50 | none in top 50 | 0.532 | 0 | 0 | 0 | HAP1 |
| SNRPD1 | G | none in top 50 | none in top 50 | 0.329 | 0 | 0 | 0 | not testable |
| SOX10 | M | Waardenburg syndrome type 4C (ClinGen+Gene2Phenotype+PanelApp+Orphanet; 0.955) | none in top 50 | 0.222 | 102 | 2 | 1 | not testable |
| STEAP3 | M | severe congenital hypochromic anemia with ringed sideroblasts (PanelApp+Orphanet; 0.608) | none in top 50 | 1.328 | 0 | 0 | 0 | none of 5 |
| TFRC | MC | TFRC-related combined immunodeficiency (ClinGen+PanelApp+Orphanet; 0.608) | prostate adenocarcinoma (Cancer Gene Census; 0.304) | 0.541 | 0 | 0 | 0 | HAP1, MELJUSO |
| TNFSF10 | G | none in top 50 | none in top 50 | 0.7 | 0 | 0 | 0 | none of 5 |
| YAP1 | MC | uveal coloboma-cleft lip and palate-intellectual disability (Gene2Phenotype+PanelApp+Orphanet; 0.898) | plasma cell myeloma (Cancer Gene Census; 0.608) | 0.185 | 6 | 0 | 0 | HA1E |

"not testable" in the last column means the gene has fewer than three stop-gain guides in any single cell
line, so its essentiality cannot be measured from this screen at all (7 genes: ELOF1, HPRT1, MCL1, PSMA6,
RPS20, SNRPD1, SOX10).

## Job 1: how many of the 47 are disease genes?

**31 of 47 (66%) are disease genes by expert curation** — that is, named by at least one of the four
inherited-disease panels or by one of the two somatic cancer-driver catalogues, at an Open Targets
per-source score of 0.3 or above, within each gene's top 50 associations.

Broken down: **27 of 47** are named on an inherited-disease panel (classes M and MC), **20 of 47** on a
cancer-driver catalogue (C and MC), and 16 on both. Of the remaining 16 genes, **6** are drug targets with
clinical precedence but no curated disease assertion (BCL2L1, BCL2L2, CD33, ICAM1, MCL1, PSMA6 — note these
are mostly apoptosis regulators and a proteasome subunit, i.e. drug targets rather than disease causes), and
**10** have only statistical or text-mined associations (BAK1, ELOF1, FBXO42, KPNB1, NUDT5, PELP1, PMAIP1,
SLC25A28, SNRPD1, TNFSF10).

**What this measure would miss, stated because the house rule requires it.** (a) It reads only each gene's
top 50 associations, so a curated assertion ranked lower is invisible — this is the likeliest reason a real
disease gene lands in class G. (b) It uses a 0.3 score threshold, which is a judgement, not a fact; several
genes have curated assertions just below it (RNH1 sits at 0.304, barely inside). (c) Open Targets is a
secondary aggregator: for any gene where the answer matters, the primary record (the panel's own entry, the
paper) must be opened, and this file has not done that gene by gene. (d) Class G is **not** evidence that a
gene is irrelevant to disease: KPNB1 has a LOEUF of 0.116, among the most constrained genes in the human
genome, which means variants destroying it are almost absent from healthy populations. A gene can be so
essential that disease-causing variants are never seen, because carriers do not survive to be sequenced.
That is the cleanest illustration in this table of why "no disease association" and "not important" are
different statements.

**Is disease relevance built into the library's design?** Yes, and now from the source rather than assumed.
According to PubMed, the screen's own paper states that the authors built a guide library "predicted to
generate 52,034 ClinVar variants in 3,584 genes" (Hanna et al., *Cell* 2021,
[DOI](https://doi.org/10.1016/j.cell.2021.01.012), abstract read; PubMed identifier 33606977; the full text
at cell.com returns HTTP 403 and is tagged NOT-OPENED). So the library was deliberately targeted at
variants that clinical laboratories had already deposited as disease-relevant. The 47 genes are a subset of
that design. This answers the brief's instruction to establish the point from a source instead of inferring
it — though note what the abstract supports is the *intent of the library design*, not any claim about which
of our 47 genes are disease genes, which is what the table above measures independently.

## Job 2: can ClinVar be a second, independent ground truth?

### Getting the join right first

This was the part that nearly went wrong, and it is worth recording. ClinVar numbers amino-acid positions
along a RefSeq protein sequence; our screen numbers them along whatever sequence the screen's authors used.
**These are not always the same sequence.** `ffff-features` established which sequence the screen counts
along for each gene (their `features/position_check.md`, decision D-300): canonical UniProt for 43 of the 47,
but a different protein isoform for BRCA1 (UniProt P38398-7, 1,884 amino acids, against the 1,863-amino-acid
canonical form), HNRNPU, NF1 and PELP1. A naive join on position would therefore have matched the wrong
residue for thousands of BRCA1 and NF1 records — silently, since a wrong match still looks like a match.

My first pass caught this by testing rather than trusting: for every ClinVar record, check that the record's
own reference amino acid actually sits at that position in the screen's sequence. Eight genes failed
(BRCA1 71%, NF1 53%, HNRNPU 43%, PELP1 18%, FOXA2 12%, STEAP3 5%, plus KRAS and RPS20 marginally). Note
that four of the eight are genes where the screen *is* canonical — so the mismatch was on ClinVar's side,
and relying on the features session's list alone would have missed those four.

Rather than discard the eight genes, I reconciled them. For each, I fetched the actual RefSeq protein
translation that ClinVar names in its own record titles (`disease/fetch_refseq_proteins.py`, from the
National Center for Biotechnology Information's E-utilities), then aligned it against the screen's reference
sequence to build an exact position map (`disease/build_position_map.py`). The point of aligning the two
sequences, rather than fitting an offset to the variant records, is that fitting an offset to the very data
you then map with it is circular. Every map passed its self-test at 100%, and every one turned out to be a
clean isoform insertion or deletion:

| Gene | ClinVar protein | length vs screen | structure of the difference |
|---|---|---|---|
| BRCA1 | NP_009225.1 | 1,863 vs 1,884 | two blocks, offsets 0 then +21 |
| NF1 | NP_001035957.1 | 2,839 vs 2,818 | two blocks, offsets 0 then −21 (the exon 23a insertion) |
| HNRNPU | NP_114032.2 | 825 vs 806 | two blocks, offsets 0 then −19 |
| STEAP3 | NP_878919.2 | 498 vs 488 | one block, offset −10 |
| FOXA2 | NP_068556.2 | 463 vs 457 | one block, offset −6 |
| PELP1 | NP_055204.4 | 1,130 vs 1,180 | one block, offset +50 |
| KRAS | NP_004976.2 (isoform 4A) | 188 vs 189 | shares residues 1–150, then diverges entirely; 27 positions have no counterpart |
| RPS20 | NP_001014.1 | 119 vs 119 | identical; the 8 failures were records on a second transcript, NP_001139699.1 |

A position inside a stretch that exists in ClinVar's protein but not in the screen's isoform is recorded as
**unmappable**, not matched to a neighbouring residue. KRAS shows why a minimum alignment block length
matters: isoforms 4A and 4B share their first 150 residues and then differ completely, and without a minimum
block length the alignment finds scattered one- and two-residue "matches" in the divergent tail that would
have mapped variants onto unrelated residues.

Result: of 36,575 ClinVar records fetched for the 47 genes, 1,358 were not parseable as a single-amino-acid
change, and of the remaining 35,217, **35,142 (99.8%) were accepted**, 64 were unmappable, and 11 were
rejected on a reference-amino-acid mismatch. The reconciliation recovered **129 exact overlaps where the
unreconciled version found 74** — 55 real overlaps, more than 40% of the total, that a plausible-looking
analysis would have thrown away.

### The overlap

Across the 47 genes, ClinVar holds **3,803 pathogenic or likely pathogenic single-amino-acid changes**. Our
screen touches:

- **309** of them at the **position** level (the screen has some change at that residue),
- **129** of them at the **exact change** level (same position *and* same substitution),
- **92** of those 129 at ClinVar review status of 2 stars or better,
- **103** of the 129 on a guide making only a single edit, so the measurement is not confounded by a
  second amino-acid change in the same guide's window.
- For comparison, **50** exact overlaps with changes ClinVar calls benign or likely benign.

The gap between 309 positions and 129 exact changes is itself one of the project's findings restated: more
than half the time our screen hits a residue ClinVar knows about but makes a *different substitution* there.
Per decision D-014, and per the measured BRCA2 result below, those are not interchangeable.

### Does ClinVar's call predict depletion? Only where the screen can see anything

Full output in `disease/clinvar_vs_screen.md`. The headline comparison, pooled over all genes and cell
lines:

| | n | fatal (LFC < −0.855) | rate | median LFC |
|---|---|---|---|---|
| ClinVar pathogenic / likely pathogenic | 129 | 37 | 29% | −0.353 |
| ClinVar benign / likely benign | 50 | 12 | 24% | −0.217 |

Mann-Whitney two-sided p = 0.79; effect size 0.51, where 0.50 is no discrimination whatsoever. Restricting
to 2-star-and-better records barely moves it (32% versus 27%, p = 0.59).

**On that measure alone the conclusion would be "ClinVar and the screen disagree".** That conclusion would
have been wrong, and the house rule about one-sided measures is what caught it. A missense change can only
deplete cells if losing that protein costs the cell something *in that cell line*. Many of the 47 are
disease genes whose loss a cancer cell in a dish does not care about — FAS is a death receptor, and
destroying a death receptor should if anything help a cell survive. Including those genes does not test
ClinVar; it pads the comparison with cases that could not have come out any other way.

So I stratified by whether the gene is *measurably essential* in that cell line, defined from the gene's own
stop-gain guides: at least 2 control standard deviations below the non-targeting control mean. Counting per
change **per cell line** (which is why the counts are larger than the 129 above):

| Stratum | | n | fatal | rate | median LFC | Mann-Whitney p | effect size |
|---|---|---|---|---|---|---|---|
| Gene **is** measurably essential | pathogenic | 239 | 134 | **56%** | −0.978 | **0.000088** | **0.63** |
| | benign | 118 | 47 | 40% | −0.643 | | |
| Gene is **not** measurably essential | pathogenic | 381 | 64 | 17% | −0.053 | 0.52 | 0.48 |
| | benign | 127 | 20 | 16% | −0.101 | | |

In the stratum where the screen has power, ClinVar's label genuinely predicts depletion: a 16-percentage-point
gap in the fatal rate, a third of a log fold change in the medians, p = 0.000088. In the stratum where it
does not, there is nothing at all. The pooled result was the average of a real signal and pure noise.

**But note the ceiling, which is low.** An effect size of 0.63 means that given one random pathogenic change
and one random benign change from an essential gene, the pathogenic one is more depleted about 63% of the
time — better than the 50% of a coin flip, far short of a usable oracle. And 40% of ClinVar-benign changes
in essential genes still cross our fatal threshold. The two assays are measuring genuinely different things:
ClinVar asks "does this variant cause an inherited disease in a person?", and the screen asks "does a cell
in this dish carrying this edit still divide?". Agreement should be partial, and partial is what we measure.

### Which genes can actually be graded against ClinVar

Only **17 of the 40 testable genes** are measurably essential in at least one of the five cell lines:
BCL2L1, BRCA1, BRCA2, CUL3, HNRNPU, KPNB1, MED12, NFE2L2, NRAS, PEX10, PEX6, POLR1C, RNH1, SF3B1,
SLC25A28, TFRC, YAP1. Only **NFE2L2 and NRAS** are essential in all five. Per line: HAP1 14 genes, MELJUSO
13, HA1E 11, OVCAR8 9, and **A375 only 2** — A375 stands out sharply and is worth a look by whoever owns the
screen data, since screen conditions for these runs are still unresolved (unit u15).

Crossing the two axes shows how nearly independent they are: 31 genes are curated disease genes, 17 are
essential somewhere, and only **14** are both. Three genes are essential but have no curated disease
assertion (BCL2L1, KPNB1, SLC25A28), and **17 disease genes are essential in none of the five lines** —
including NF1, which carries 1,124 pathogenic changes and 25 exact overlaps with our screen, every one of
them ungradeable against this screen.

The set where ClinVar can actually serve as a check is therefore small and specific — **8 genes**, holding
83 exact pathogenic overlaps (59 at 2 stars or better) and 39 benign ones:

| Gene | pathogenic exact | ≥2-star | benign exact | essential in |
|---|---|---|---|---|
| BRCA2 | 27 | 23 | 10 | HA1E, HAP1, MELJUSO, OVCAR8 |
| BRCA1 | 24 | 24 | 11 | HAP1, MELJUSO, OVCAR8 |
| PEX6 | 11 | 5 | 4 | MELJUSO |
| MED12 | 9 | 1 | 7 | HAP1 |
| HNRNPU | 6 | 2 | 4 | HA1E, HAP1, MELJUSO |
| POLR1C | 4 | 3 | 1 | HA1E, HAP1, MELJUSO, OVCAR8 |
| CUL3 | 1 | 0 | 2 | HA1E, HAP1, MELJUSO, OVCAR8 |
| PEX10 | 1 | 1 | 0 | MELJUSO |

## A third axis, and it is anti-correlated with the first two

Added after `ffff-features` reported structural coverage for the gradeable set
(`features/baseline_results.md`, decision D-303). Two axes were already known to be nearly independent:
disease relevance and screen power. A third now joins them, and this one is actively *inverted*.

**BRCA2 has no AlphaFold model at all.** At 3,418 amino acids it exceeds the AlphaFold Database's
single-chain length limit, so all 187 of its measured positions have functional annotation and zero
structural features. The gene with the most ClinVar evidence in the panel, and the one gene where I found a
calibrated orthogonal assay, is the one gene with no computed structure.

That is not a coincidence, and it is testable. The proposed cause is that genes with rich clinical
annotation tend to be large multi-domain scaffolds, which is exactly where structure prediction is least
confident. Checking it against my own data:

- Across all 47 genes, protein length correlates with the number of ClinVar pathogenic changes
  (Spearman rho = +0.372, t = 2.69, n = 47) and more strongly with the number of exact overlaps with our
  screen (rho = +0.498, t = 3.85).
- Within the 8 gradeable genes, the number of ClinVar pathogenic changes against the fraction of measured
  positions having *confident* structure (pLDDT 70 or above) gives **Spearman rho = −0.881** (t = −4.56,
  n = 8). The ordering is almost a perfect inversion:

| Gene | length (aa) | ClinVar P/LP | exact overlap | positions with confident structure |
|---|---|---|---|---|
| BRCA2 | 3,418 | 1,025 | 27 | **0 of 187** (no model exists) |
| BRCA1 | 1,884 | 781 | 24 | 26 of 142 (0.18) |
| PEX6 | 980 | 84 | 11 | 101 of 180 (0.56) |
| MED12 | 2,177 | 66 | 9 | 131 of 310 (0.42) |
| HNRNPU | 806 | 47 | 6 | 31 of 93 (0.33) |
| CUL3 | 768 | 43 | 1 | 44 of 50 (0.88) |
| PEX10 | 326 | 33 | 1 | 41 of 51 (0.80) |
| POLR1C | 346 | 26 | 4 | 48 of 48 (1.00) |

So the box faces a genuine squeeze: the genes where clinical evidence is richest are the genes where
computed structural evidence is weakest, and the genes with clean structure (POLR1C, CUL3, PEX10) carry the
least clinical evidence. There is no gene in this panel that is simultaneously rich in ClinVar data,
essential in our cell lines, and structurally well modelled.

**This changes one recommendation below and must qualify decision D-014.** D-014's third point proposed
computed structural context as a partial route to a stage-3 mechanism truth where literature is scarce.
That route is unavailable for BRCA1 and BRCA2 — the two genes with by far the most clinical evidence — and
thin for HNRNPU and MED12. It remains viable for POLR1C, CUL3 and PEX10, which is where it should be tried
first, and where the honest expectation must be set before anyone builds on it.

**A caution about burial as a feature, which generalises further than the genes above.** `ffff-features`
notes that an AlphaFold model is a single chain with no partner bound, so it cannot represent an assembled
complex. Following that through: a burial-based feature computed on a monomer is **structurally incapable**
of finding two whole mechanism classes, because in a single chain both look the same as a tolerant surface
residue.

- *Lost protein-protein interface.* An interface residue is by definition exposed in the monomer and buried
  only once the partner arrives. A monomer-burial rule sees "exposed", and exposed normally means tolerant,
  so it will score interface changes as benign. The FAS death domain is the worked example: every residue
  this project knows to be interface-critical (250, 257, 260, 261, 270, 272) sits on the monomer surface,
  and the mechanism is invisible without knowing that five subunits assemble there.
- *Lost short linear motif.* Already established at TFRC 20-23: a short linear motif must sit in a flexible,
  disordered stretch for an adaptor to reach it, so prediction confidence there is at floor (pLDDT 30-36)
  and the computed accessibility is arithmetic on a guess.

Both classes present as "exposed, unconstrained, probably fine". So a physics-only baseline is not merely
weaker on these mechanisms, it is blind to them by construction — and that is a reason to keep them in the
held-out set, since they are exactly where annotation-aware reasoning can beat physics rather than tie it.
Note also that `ffff-features`'s own baseline scores do **not** track structural quality across the
gradeable genes (PEX6 at 0.56 confident structure scores MCC +0.502, while PEX10 at 0.80 and CUL3 at 0.88
score +0.335 and +0.343): with 5 points this reads as noise, but it means the baseline's success is not yet
explained by feature quality, and whatever does explain it is worth knowing before the baseline is treated
as the bar to beat.

## What follows for the box

1. **Do not use ClinVar as a second ground truth for scoring.** *Revised basis (see the correction at the
   top):* not "weak signal" but **no demonstrable signal at all** on missense changes, which are the only
   changes where ClinVar's judgement adds anything our own screen annotation does not already record. It
   cannot carry a held-out answer, and the case against it is now stronger than when I thought the effect
   size was 0.63.
2. **If ClinVar is shown at all, show it per gene, per cell line, and missense-separately-from-stop-gain.**
   Three confounds have to be held off simultaneously or the number misleads: variant type (stop-gain vs
   missense), gene essentiality, and gene composition. A pooled ClinVar agreement figure on the dashboard
   would be actively misleading in either direction, and I produced both directions from the same data.
3. **Report gene-level essentiality as the stated ceiling on every per-gene score.** For 23 of 40 testable
   genes, and for all 7 untestable ones, no missense prediction can be graded against this screen in any
   cell line. This is a property of the data, not of an agent's ability, and a box that reports a score for
   those genes is reporting noise. This strengthens decision D-017's existing caveat with a per-gene,
   per-cell-line list.
4. **A better second ground truth exists for BRCA2, and probably for BRCA1.** See the companion case study
   `casestudies/brca2-dna-binding-domain-missense-hdr-assay.json`: a homology-directed DNA repair assay on
   252 missense changes in the BRCA2 DNA-binding domain, calibrated against 20 known pathogenic and 46
   known benign variants, with an odds of pathogenicity of 46.0 and a deliberate inconclusive band. Where
   it overlaps our screen it agrees **5 times out of 5** in direction, including one exact substitution
   match (D2723N) and one true negative (R2502C). It is quantitative, two-sided, calibrated, and keyed to
   the exact substitution — everything ClinVar is not. Its per-variant table is supplementary material and
   has not been obtained; getting it is the single highest-value next step for the ground-truth question,
   and it is a request to put to Amit or the orchestrator rather than something this stream can scrape.
   Caveat carried: that assay is in BRCA2-deficient V-C8 hamster cells with transfected human cDNA, not an
   endogenous edit in our lines, so per D-016 the comparison is a hypothesis, not interchangeable truth.
   **Strengthened by the structural finding above**: since BRCA2 has no AlphaFold model at all, a measured
   functional assay is not merely the better option for that gene, it is the ONLY route to a second
   evidence line. For BRCA2 there is nothing to compute.
5. **Try the computed-mechanism route on POLR1C, CUL3 and PEX10, not on BRCA1 or BRCA2.** Those three have
   0.80 to 1.00 of their measured positions confidently modelled. They carry less clinical evidence (26, 43
   and 33 ClinVar pathogenic changes, with 4, 1 and 1 exact overlaps), so they cannot support a large
   scored set — but they are the only genes here where a structural mechanism claim can be made at all
   without the structure itself being a guess.
6. **Keep interface and linear-motif cases in the held-out set deliberately.** A monomer-burial baseline is
   blind to both by construction, as argued above, so they are the items where annotation-aware reasoning
   can actually separate itself from physics rules. TFRC 21/22 is the worked example already in hand
   (`casestudies/tfrc-y20h-endocytosis-motif-immunodeficiency.json`).

## Sources and how each was read

- **Open Targets Platform**, data version 2026-09, via its GraphQL application programming interface
  (in-session tools). Read FULL for the queried fields: per-gene genetic constraint and the top 50 disease
  associations with per-source scores. Raw responses in `disease/raw/ot_assoc_top50_2026-12-01.json`,
  summarised by `disease/summarise_ot.py` into `disease/raw/ot_summary.json`.
- **ClinVar**, via the National Center for Biotechnology Information E-utilities (esearch and esummary,
  `db=clinvar`), fetched 2026-12-01 by `disease/fetch_clinvar.py`. 36,575 records across the 47 genes,
  filtered to missense and nonsense molecular consequences. Read FULL for the returned summary fields.
  Earlier attempts by another unit to read ClinVar's *review-status documentation pages* hit a bot check and
  remain NOT-OPENED (`research/u7-alignment.json`); the star mapping used here is from the field values the
  application programming interface itself returns, not from those pages.
- **UniProt**, REST application programming interface, release 2026_04, for canonical sequences; and
  **RefSeq** protein translations via E-utilities efetch for the eight remapped genes. Read FULL for
  sequence and length.
- **Screen table** `C:\Temp\ffff\curated\guide_lfc.csv`, all 230,156 rows, read FULL by script. Every
  log fold change, essentiality call and overlap count in this file is my own computation.
- **Hanna et al. 2021**, *Cell* 184(4):1064-1080.e20, [DOI](https://doi.org/10.1016/j.cell.2021.01.012),
  PubMed identifier 33606977 — **ABSTRACT only**, via PubMed. The publisher's full text returns HTTP 403 and
  there is no PubMed Central copy, so it is NOT-OPENED; per the house rules, no quotation above is taken
  from anything but the abstract. According to PubMed, attribution as required by that tool.
- **gnomAD** constraint values reach this file *through Open Targets*, not from gnomAD directly; gnomAD's own
  constraint documentation page previously hit a bot check and is NOT-OPENED. The LOEUF column should
  therefore be read as "as served by Open Targets".
- **DisMech** was not used. Per the brief it is AI-drafted with human review and has no peer-reviewed paper,
  so it is a pointer only, and nothing here needed it.
- No fetched page or record asked me to do anything; no injected instructions were encountered in this
  unit's sources.
