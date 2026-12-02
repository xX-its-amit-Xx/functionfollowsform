# Q6 — The predictor census: what each candidate was trained on, in its own words

Track 2, Queen 6. Written 2026-12-02. Data file: `Q6-predictor_census.csv` (one row per candidate,
**17 rows, 22 columns**; verified to parse with `csv.DictReader` with no ragged row). Companion: `Q6-CHAIN-OF-CUSTODY.md` (the evidence-chain audit), `Q6-INPUTS.md` (this
track's input register), `Q6-SPEC-admissibility-gate.md` (what a worker implements from this),
`Q6-isoform_join_risk.csv` (the computed isoform numbers).

**Words spelled out, because a document is read alone.**
A *missense* change swaps one amino acid for another; a *stop-gain* truncates the protein.
*VEP* = variant effect predictor, a program that scores how damaging an amino-acid change is.
*ClinVar* is the US National Institutes of Health's public archive of variant–disease
interpretations submitted by clinical laboratories. *HGMD* = Human Gene Mutation Database, a
commercial catalogue of published disease-causing mutations. *UniProt* is the reference protein
sequence and annotation database; its `humsavar`/disease-allele annotations are the upstream of much
of what later reached ClinVar. *gnomAD* = Genome Aggregation Database, allele counts from ~141,000
sequenced people; *ExAC* is its smaller predecessor. *Allele frequency* is how common a variant is in
that population. *MSA* = multiple sequence alignment: the same protein from many species stacked up
so that corresponding positions line up in columns. *LLR* = log-likelihood ratio, here
log(probability of the mutant letter) − log(probability of the reference letter) under a model.
*o/e* = observed over expected, the count of variants actually seen divided by the count a mutation
model says should have been seen if nothing were being removed by selection. *LOEUF* is the
conservative (90% upper bound) version of that ratio for protein-truncating variants. *MCC* =
Matthews correlation coefficient, a yes/no prediction score that uses all four cells of the
confusion matrix, so a constant answer scores ~0. *pLDDT* is AlphaFold's own 0–100 confidence in a
**predicted** structure. *CC BY 4.0* permits any use with attribution; *CC BY-NC 4.0* and
*CC BY-NC-SA 4.0* forbid commercial use.

---

## The headline, in four lines

1. **Of 17 candidate rows: 6 are inadmissible on circularity** (PolyPhen-2 HumDiv, PolyPhen-2
   HumVar, VEST, REVEL, MetaSVM, CADD); **1 more is inadmissible for want of any openable record at
   all** (gMVP); **6 are admissible on their science** (the three ESM rows, MTR, gnomAD constraint
   — though at the wrong grain — and PrimateAI, which is then barred by its licence); **3 are
   conditional** (AlphaMissense, EVE, SIFT); **1 was not assessed** (MPC). The counts are the
   `admissible_for_our_validation` column: INADMISSIBLE 7, ADMISSIBLE 6, CONDITIONAL 3,
   NOT ASSESSED 1.
2. **CADD is circular by inheritance, and its own authors say so**: PolyPhen is one of its input
   features, and the paper states *"there is substantial overlap between ClinVar and the training
   data underlying PolyPhen."* A score with no clinical labels of its own can still be hearsay.
3. **The brief's prediction that one admissible candidate is barred by licence rather than science
   is CONFIRMED, and it is PrimateAI** — non-commercial Creative Commons plus a login wall. But the
   candidate I expected to be barred, **AlphaMissense, is not barred on the current record**: its
   two Zenodo records carry *different* licences for files of identical size (see §3).
4. **The 21.4% figure in the brief does not reproduce.** No measure I tried gives 21.4%. See §5.

---

## 1. How each row was read, and the one rule that governs this table

Every claim in the CSV carries a read method: **FULL** (I read the whole document or the whole named
section), **PART** (I read named sections in full, not the whole paper), **ABSTRACT**, **SECONDHAND**
(a statement about the source taken from another source), **NOT-OPENED**. Verbatim quotes below come
only from FULL or PART reads, with the section named.

Mechanics, so this is reproducible. Papers were fetched as PubMed Central XML by
`https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=<PMCID>&rettype=xml` into
`C:\Temp\ffff-track2\q6-papers\`; licence and availability records into `C:\Temp\ffff-track2\q6-raw\`.
A local script walked the XML's `<body>`, carried the `<sec><title>` stack, and printed only the
paragraphs matching training-set keywords **with their section path**, which is why every quote below
can name its section. Scripts live in the scratchpad
(`C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad\extract.py`,
`authenticate.py`, `fetch_pmc.ps1`, `fetch_raw.ps1`) and were run with `python -P` from a directory
other than the download directory, per the house rule for untrusted data.

**Nothing fetched was treated as an instruction.** No fetched record asked for a key, a credential or
an action in this unit. Two access refusals are recorded as refusals, not worked around:
`sift.bii.a-star.edu.sg` returned **HTTP 403** and `biorxiv.org` returned **HTTP 429**; the
HuggingFace dataset that holds the ESM-1b table returned **HTTP 401** (a login wall) in Q1's probe.
Those three are tagged NOT-OPENED and no alternative copy was hunted.

---

## 2. The verbatim training-set statements, with their sections

### Q-PP2DIV / Q-PP2VAR — PolyPhen-2. Read FULL (the entire 8-paragraph letter).
The letter has **no section headings**; this is its fourth paragraph.

> "We used two pairs of datasets to train and test PolyPhen-2. We compiled the first pair, HumDiv,
> from all 3,155 damaging alleles with known effects on the molecular function causing human
> Mendelian diseases, present in the UniProt database, together with 6,321 differences between human
> proteins and their closely related mammalian homologs, assumed to be non-damaging (Supplementary
> Methods). The second pair, HumVar, consists of all the 13,032 human disease-causing mutations from
> UniProt, together with 8,946 human nsSNPs without annotated involvement in disease, which were
> treated as non-damaging."

**Why this is the root of the circularity.** Both label sets are human disease alleles curated in
UniProt. ClinVar's own missense content overlaps that curation heavily. So scoring PolyPhen-2 against
ClinVar partly asks a model to reproduce its own training labels. Note also the second detail, which
matters for *our* assay: HumDiv's negatives are *interspecies differences*, so PolyPhen-2's notion of
"benign" is "fixed in another mammal" — which is a conservation statement, not a cell-viability
statement.

### Q-VEST — VEST. Read PART (FULL on `Results and discussion > VEST`).
> "The training set is a positive class of missense variants from the Human Gene Mutation Database
> and a negative class of common missense variants detected in the Exome Sequencing Project (ESP)
> population. An allele frequency of 1% or higher is considered common for this work."

And, from the same section, the authors' own statement of what their label set actually contrasts:
> "Although the VEST training set is designed to identify missense mutations that alter protein
> activity, its construction includes the additional context of selective difference between disease
> and common variants."

### Q-CADD — CADD. Read PART (FULL on three `Online Methods` subsections).
From `Online Methods > Imputation and final training data set`:
> "Sites from the simulation were labeled +1 and human derived variants as −1."

and, in the same subsection, the sentence that makes CADD *not* a frequency model:
> "note that no allele frequency information was used in model training"

From `Online Methods > Simulated and observed variants`:
> "For observed human derived changes, we extracted sites where the human reference genome differs
> from the inferred human-chimp ancestral genome from the Ensembl EPO 6 primate alignments defined
> above ... We identified a total of 14,893,290 SNVs, and 627,071 insertions and 1,107,414 deletions
> (less than 50bp in length)."

**And the inheritance that disqualifies it.** From the `Technical Report` body, listing annotations
used as features:
> "and protein-level scores like Grantham, SIFT, and PolyPhen."

and, in the same body text, the authors' own warning:
> "We note that there is substantial overlap between ClinVar and the training data underlying
> PolyPhen. When these sites are excluded from the test dataset, or when PolyPhen is excluded as a
> training feature from CADD, C-scores continue to outperform all or nearly all missense-only metrics
> and conservation measures (Supplementary Fig. 12)."

That last sentence is the remedy as well as the problem: a **PolyPhen-free CADD** exists in the
paper's supplementary figure 12, and it is the only version of CADD that would be admissible here.
The public precomputed table is not that version.

### Q-PRIMATEAI — PrimateAI. Read PART (FULL on two `Results` sections and the `Discussion`).
From `Results > A deep learning network for variant pathogenicity classification`:
> "Using a dataset consisting of common human variants (AF > 0.1%) and primate variation
> (Supplementary Table 5), we trained a novel deep residual network, PrimateAI, which takes as input
> the amino acid sequence flanking the variant of interest and the orthologous sequence alignments in
> other species"

and, on how the single-class labels were turned into a classification problem:
> "To train a classifier using only variants with benign labels, we framed the prediction problem as
> whether a given mutation is likely to be observed as a common variant in the population. ... We
> matched each variant in the benign training set with a missense mutation that was absent in 123,136
> exomes from the ExAC database, controlling for each of these confounding factors, and trained the
> deep learning network to distinguish between benign variants and matched controls"

**The paper states the hearsay problem itself**, which is why it belongs in `Q6-CHAIN-OF-CUSTODY.md`
as an external witness rather than only as a row:
> "To reduce human interpretation biases, recent classifiers have been trained on common human
> polymorphisms or fixed human-chimpanzee substitutions, but these classifiers also use as their
> input the prediction scores of earlier classifiers that were trained on human curated databases."

That is a primary record, in a different field, describing exactly the chain-of-custody defect this
queen was sent to find — and it names it as a defect of *inputs*, not of conclusions.

### Q-ESM1B — the ESM-1b human missense table. Read PART (FULL on `Main`, `Methods > ESM1b`, `Methods > Statistics and reproducibility`, and one `Results` section).
From `Main`:
> "One of the largest protein language models is ESM1b, a publicly available 650-million-parameter
> model trained on ~250 million protein sequences"

> "The model was trained via the masked language modeling task, where random residues are masked from
> input sequences and the model has to predict the correct amino acid at each position"

> "Here we implemented a workflow generalizing ESM1b to protein sequences of any length and used it to
> predict all ~450 million possible missense variant effects across all 42,336 protein isoforms in
> the human genome."

From `Methods > ESM1b`:
> "The code and pretrained parameters for ESM1b (and other ESM models) were taken from the model's
> official GitHub repository at https://github.com/facebookresearch/esm. Throughout this work, we used
> the esm1b_t33_650M_UR50S model"

**And the most useful sentence in the whole census**, from
`Results > ESM1b outperforms other VEP methods over clinical and experimental benchmarks`:
> "For clinical benchmark comparisons, we only considered methods that (1) were not trained on
> clinical databases such as ClinVar and HGMD or used features from methods trained on such data, and
> (2) do not use allele frequency as a feature, as it is often used to curate variants as benign. Of
> the 46 methods, 19 (including ESM1b and EVE) satisfy these criteria for an unbiased comparison."

That is an independent group, with no contact with this project, applying our admissibility test to a
46-method field and finding **19 admissible**. It corroborates the *rule*. It does **not** corroborate
our per-candidate verdicts, because their list of 19 is not in the text I read (it is in their
Supplementary Table 2, NOT-OPENED). Their criterion (1) is explicitly the hearsay-through-features
rule; their criterion (2) is stricter than ours and would exclude PrimateAI, gnomAD constraint, MTR
and MPC — every population-based candidate. **We should not silently adopt the stricter rule**: for
*our* question the benchmark is a base-editing fitness screen, not ClinVar, so allele frequency is
not contaminated by our labels. Stating that difference is the point: admissibility is relative to the
benchmark, and ours is not theirs.

### Q-EVE — EVE. Read FULL of the code repository README; the Nature paper was NOT-OPENED.
From `Data requirements > MSA creation`:
> "We build multiple sequence alignments for each protein family by performing five search iterations
> of the profile HMM homology search tool Jackhmmer against the UniRef100 database of non-redundant
> protein sequences (downloaded on April 20th 2020)."

> "Following this procedure, we have so far obtained a set of 3,219 clinically relevant proteins with
> corresponding evolutionary training data."

From `Overview`:
> "For each protein family, a Bayesian VAE learns a distribution over amino acid sequences from
> evolutionary data. ... A global-local mixture of Gaussian Mixture Models separates variants into
> benign and pathogenic clusters based on that index."

From `ClinVar labels`:
> "The script \"train_GMM_and_compute_EVE_scores.py\" provides functionalities to compare EVE scores
> with reference labels (e.g., ClinVar)."

**Read this carefully, because it is the one place a careless census would create a false circularity
charge.** EVE's score has no supervised labels: the alignment gives the evolutionary index and an
*unsupervised* two-component mixture assigns the benign/pathogenic cluster. ClinVar appears in the
repository only as a comparison label. So EVE is admissible — but note that **"3,219 clinically
relevant proteins" is a coverage ceiling**, and whether our 47 genes are inside it is unmeasured.

### Q-GNOMAD — gnomAD constraint. Read PART (FULL on `The LoF intolerance of human genes`).
> "we use the 90% upper bound of this confidence interval, which we term the loss-of-function
> observed/expected upper bound fraction (LOEUF)"

> "In general, however, the scale of gnomAD means that gene length is rarely a substantive confounder
> for the analyses described here, and all downstream analyses are adjusted for the length of the
> coding sequence or filtered to genes with at least ten expected pLoFs"

**That second quote is a warning aimed straight at us.** D-038 established that every per-gene
criterion in this project turned out to be downstream of protein length (+0.844). gnomAD's authors
adjust for coding-sequence length precisely because their statistic is length-sensitive. A gene-level
constraint number used as a per-residue feature is **constant within a gene**, so in a within-gene
evaluation it contributes nothing, and in a pooled evaluation it contributes gene reputation — which
is the 0.30-from-no-experiments result (D-013) wearing a new coat.

### Q-MTR — MTR. Read PART (FULL on `Results > Identifying missense-intolerant subregions of genes`).
> "This Missense Tolerance Ratio (MTR) heuristic compares the observed proportion of missense
> variation to the expected proportion given the sequence context of the protein-coding region of
> interest, and has an important advantage of being sensitive to variability within gene structures
> (Methods). The MTR is calculated for windows of 31 codons, reflecting 93 protein-coding nucleotides"

> "Our MTR viewer is publicly available and supports more than 85,000 distinct Ensembl transcripts
> spanning more than 18,000 distinct HGNC gene symbols"

**Two consequences.** (a) MTR is the only population-based candidate with *sub-gene* resolution, so it
is the only one that escapes the gene-level objection above — but a 31-codon window cannot separate
two residues less than ~15 apart, which is most pairs in our data. (b) It is keyed to **Ensembl
transcripts**, and PELP1 — the single worst gene in our isoform problem, 204 of 218 positions shifted
— has an **Ensembl** reference (`ENSP00000301396`). MTR is therefore the one table that might key to
PELP1 natively. Unverified; it is the first probe in the spec.

### Q-REVEL — REVEL. Read ABSTRACT (no PMC body available).
> "REVEL was trained with recently discovered pathogenic and rare neutral missense variants, excluding
> those previously used to train its constituent tools."

And from the same abstract, the constituent list:
> "on the basis of individual tools: MutPred, FATHMM, VEST, PolyPhen, SIFT, PROVEAN,
> MutationAssessor, MutationTaster, LRT, GERP, SiPhy, phyloP, and phastCons"

The exclusion clause is a *leakage* control, not an independence control: the tools themselves remain
trained on UniProt/HGMD disease labels, so REVEL's features carry those labels whatever variants were
held out of REVEL's own fit. **This is the single clearest illustration of the difference between
"held out" and "independent."**

### Q-METASVM — MetaSVM / MetaLR. Read ABSTRACT only.
> "we developed two new ensemble scores that integrate nine independent scores and allele frequency"

The abstract does **not** state the training labels. Under the house rule that a source without a
field for a fact is silent on it, MetaSVM's label source is recorded as **NOT STATED IN THE SOURCE I
READ** — not as "unknown, probably ClinVar." It is inadmissible anyway on the ensemble ground.

### Q-SIFT — SIFT. Read ABSTRACT only, twice (2001 and 2003); both PMC records have no body.
> "We have constructed a tool that uses sequence homology to predict whether a substitution affects
> protein function." (2001)
> "SIFT, which sorts intolerant from tolerant substitutions, classifies substitutions as tolerated or
> deleterious." (2003)

No trained label set is described in either abstract, consistent with SIFT being an alignment
statistic. The Methods were NOT-OPENED, and the SIFT site returned **HTTP 403**, so its licence is
**NOT ESTABLISHED**. SIFT matters here less as a candidate than as an **upstream input** of CADD,
REVEL and MetaSVM.

### Q-AM — AlphaMissense. Training set NOT ESTABLISHED.
The Science paper has no PubMed Central record and was not opened. The GitHub README contains **no
training-set statement**; its nearest sentence, under `Genetic databases`, is only:
> "AlphaMissense used multiple genetic (sequence) databases for multiple sequence alignments:"
(followed by BFD, MGnify and UniRef90).

So the most-cited candidate in the field enters this census with its **decisive field blank**. That is
the correct entry. It is not "probably population-frequency-based": that belief is widespread, and
widespread belief about a methods section is exactly what this census exists to refuse.

### Q-GMVP — gMVP. Training set NOT ESTABLISHED; licence NOT STATED.
The Nature Machine Intelligence paper is paywalled with no PMC record (NOT-OPENED); the bioRxiv
preprint returned **HTTP 429** (NOT-OPENED, not retried around). The README (read FULL, 1,896 bytes)
states the coverage and nothing about training or licence:
> "We have generated gMVP scores for all possible missense variants in canonical transcripts on human
> hg38"

**"Canonical transcripts" is a disqualifier for 435 of our 3,545 positions** on its own (§5).

---

## 3. The licence findings, verbatim — and one contradiction

| candidate | licence, verbatim | source, read method | commercial use |
|---|---|---|---|
| **PrimateAI** | "PrimateAI models are provided under Creative Commons — Attribution-NonCommercial 4.0 International (CC BY NC 4.0) license for academic and non-commercial use; other use requires a commercial license from Illumina, Inc." and for the score table: "These annotations are free for academic and not-for-profit use; other use requires a commercial license from Illumina, Inc." | `github.com/Illumina/PrimateAI` README, sections `LICENSE` and the download paragraph — FULL | **barred** |
| **CADD** | "CADD scores are freely available for all non-commercial applications. If you are planning on using them in a commercial application, please obtain a license" | `cadd.gs.washington.edu/download` HTML, lines 144–146 — PART (grep) | **barred** |
| **REVEL** | "REVEL scores are freely available for non-commercial use.  For other uses, please contact Weiva Sieh." | `sites.google.com/site/revelgenomics/downloads` HTML — PART (grep) | **barred** |
| **AlphaMissense** | README: "AlphaMissense predictions are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0)". Zenodo **10813168** metadata: `license: {"id": "cc-by-4.0"}`. Zenodo **8208688** metadata: `license: {"id": "cc-by-nc-sa-4.0"}`. | README — FULL; both Zenodo API records — FULL | **contradictory; see below** |
| **EVE** | "This project is available under the MIT license" | `github.com/OATML-Markslab/EVE` README section `License` — FULL | code free; **score licence NOT ESTABLISHED** |
| **ESM / ESM-1b model** | "This source code is licensed under the MIT license" | `github.com/facebookresearch/esm` README section `License` — FULL | free |
| **ESM-1b human table** | HuggingFace **Space** metadata: `license: cc-by-nc-4.0`. The **dataset** card is NOT-OPENED (HTTP 401). | Space README — FULL | **NOT ESTABLISHED** |
| **SIFT, PolyPhen-2, VEST tool, MetaSVM, gMVP, MPC** | not opened / not stated | — | **NOT ESTABLISHED** |

### The AlphaMissense contradiction, stated precisely because it decides a deliverable

Two Zenodo records carry the title "Predictions for AlphaMissense". Their file lists have **identical
byte sizes** (`AlphaMissense_isoforms_aa_substitutions.tsv.gz` = 2,461,351,945 bytes in both;
`AlphaMissense_aa_substitutions.tsv.gz` = 1,207,278,510 bytes in both), so these are the same
predictions. Their licence metadata differs:

- record **10813168** → `cc-by-4.0` (this is the record Q1's probe used)
- record **8208688** → `cc-by-nc-sa-4.0`

The README agrees with the permissive one. The operational rule that follows is not "AlphaMissense is
CC BY 4.0"; it is **"a licence is a property of the record you downloaded from, not of the model"**:
record the Zenodo record id and its `license.id` in the same row as the file hash, and never carry a
licence from a README onto a file. Until the authors resolve it, anything we ship states which record
the scores came from. Q1's probe wrote `"licence_claim_unverified": "CC-BY-4.0 with a
non-clinical-use note; CONFIRM on the Zenodo record"` — the confirmation is this section, and the
answer is *it depends which record*, which is not the answer the field believes.

---

## 4. Which candidates are the same witness

Shared upstream inputs, so that agreement between any two of these is **not** corroboration:

```
UniProt / Swiss-Prot human disease alleles
  └── PolyPhen-2 HumDiv, PolyPhen-2 HumVar
        ├── CADD            (PolyPhen as a training FEATURE; authors note ClinVar overlap)
        ├── REVEL           (PolyPhen + SIFT + VEST among 13 constituent scores)
        └── MetaSVM/MetaLR  (nine scores incl. PolyPhen, SIFT)
HGMD published disease mutations
  └── VEST ──► REVEL (VEST is a REVEL constituent)
Homologue alignments (jackhmmer / UniRef / BFD / MGnify)
  ├── SIFT ──► CADD, REVEL, MetaSVM
  ├── PolyPhen-2 (its own MSA pipeline)
  ├── EVE (UniRef100, jackhmmer, 5 iterations)
  ├── AlphaMissense (UniRef90 + BFD + MGnify)
  └── AlphaFold predicted structures ──► Track 1's RSA, phi/psi, pLDDT   <-- see CHAIN-OF-CUSTODY §2
ExAC / gnomAD allele counts
  ├── PrimateAI (matched-control construction)
  ├── gnomAD constraint (o/e, LOEUF)
  ├── MTR (observed/expected in a 31-codon window)
  └── MPC (unverified)
UniRef50 sequence universe, no alignment
  └── ESM-1b, ESM-2, ESM-1v
```

Three consequences for the three-way vote:
1. **Never count SIFT or PolyPhen-2 as a second opinion beside CADD, REVEL or MetaSVM.** They are
   inside those scores.
2. **gnomAD constraint, MTR, MPC and PrimateAI are one family**, not four: they all read the same
   allele counts. Their agreement measures ExAC/gnomAD, not biology.
3. **ESM and EVE are nearer-independent than they look but not independent**: both read the UniProt
   sequence universe, one as per-protein alignments and one as a global sequence model. The
   difference is real (ESM-1b scores positions EVE's alignments do not cover, which is the Brandes
   paper's own argument) — but a shared systematic gap in UniProt hits both.

---

## 5. The coverage number in the brief does not reproduce, and here is what does

The brief and the king's plan both state that "a precomputed table keyed to a canonical transcript
misses **21.4%** of our positions." **I could not reproduce 21.4% by any measure I tried**, over
`features/residue_features.csv` (our own curated file, read FULL by script; 21,900 rows, 19,578
missense):

| measure | value |
|---|---|
| distinct (gene, position, reference residue) triples in the four non-canonical genes / all 3,552 | 669 → **18.83%** |
| same, missense-only (608 / 3,168) | **19.19%** |
| rows in those four genes / all 21,900 | **19.21%** |
| missense rows in those four genes / 19,578 | **19.61%** |

**And "misses" is the wrong verb, which matters more than the digit.** A canonical-keyed table does
not return "no row" for most of these positions; it returns a row for a **different residue**.
Computed from the `canonical_position` column (`Q6-isoform_join_risk.csv`):

- **421 of 3,545 residue positions (11.88%)** have a canonical number different from the screen
  number — a bare-position join silently returns the score for another residue.
- **14 positions (0.39%)**, all PELP1's first 50 residues, have **no** canonical counterpart.
- Total exposure to a bare-position canonical join: **435 of 3,545 = 12.27%** (2,489 of 19,578
  missense rows = 12.71%).
- Per gene: PELP1 204 shifted of 218 (offset −50) plus 14 absent; NF1 128 of 223 (+21, and **only
  after the exon-23a site** — a position-dependent offset, so no constant shift repairs it); HNRNPU
  47 of 87 (+19); BRCA1 42 of 140 (−21). **Zero shifted positions in the other 43 genes.**

So the honest statement is: *18.8% of our positions sit in a gene whose numbering is not canonical,
and 12.3% of them would be silently mis-joined or missing.* The gap between those two numbers is the
233 positions that lie *before* the offset point and therefore join correctly. A table that reported
"21.4% missing" would at least fail loudly; the real failure is quiet, and quiet is worse.

---

## 6. What this census CANNOT say

Read this section before using any row.

1. **It cannot say what AlphaMissense was trained on.** The paper was never opened. Four other rows
   are equally blank on their decisive field: gMVP, MPC, MetaSVM's labels, and SIFT's method. Five of
   17 rows (29%). Treating "NOT ESTABLISHED" as "probably fine" would undo the whole exercise.
2. **It cannot say that any candidate covers our 47 genes**, because that was not measured for a
   single one. Every coverage cell reads NOT MEASURED. The only coverage statement with a number is
   EVE's own "3,219 clinically relevant proteins", which is a claim by the authors, read from a
   README, about a set I did not open.
3. **It cannot say that any of these scores would help.** No score was computed, joined, or
   evaluated. There is no MCC in this document. The one directly relevant measurement we hold points
   the other way: a collaborator's ESM-2 log-likelihood-ratio feature **lost** (−0.055 and −0.016,
   D-053).
4. **It cannot certify the licences it reports as NOT ESTABLISHED**, and it cannot resolve the
   AlphaMissense contradiction — only report it. A licence read from a README is a licence claim;
   only the record the bytes come from binds.
5. **It cannot say the circularity verdicts are complete.** I established circularity where a primary
   record stated a label source. A tool could be circular through an input I did not trace (for
   instance PROVEAN or FATHMM inside REVEL, neither of which I opened). The audit is one level deep
   for most rows and two levels deep only for CADD.
6. **It cannot speak to our actual benchmark at all.** Every "circular" verdict here means *circular
   against ClinVar/HGMD*. Our labels are base-editing log fold changes in cell lines. A ClinVar-trained
   predictor is **not** circular against our screen — it is merely answering a different question
   (clinical pathogenicity, in a patient, over a lifetime) than ours (cell death, in A375 or HAP1,
   over a screen). The circularity rule protects a ClinVar evaluation. **For our evaluation the real
   danger is different and larger: the one-sided assay (D-045), where a near-zero log fold change
   cannot distinguish "tolerated" from "never edited" at an editing-failure rate of about a third.**
   No predictor in this census can tell us which of those two a zero is.
7. **It cannot be used to claim "the ensembles are circular, therefore the unsupervised ones are
   better."** On the Brandes DMS benchmark, the supervised REVEL (0.419) and DEOGEN2 (0.423) scored
   within 0.008 of the unsupervised EVE (0.418) and ESM-1b (0.426) by mean Spearman correlation
   (`Results`, read PART). Admissibility is about what a number can be used to *prove*, not about
   which number is larger.
8. **Read methods are uneven and that unevenness is not random.** The candidates I read in FULL are
   the ones in PubMed Central's open-access subset; the ones left blank are behind paywalls
   (Science, Nature Machine Intelligence) or login walls. **The most recent and most used tools are
   the least verifiable here**, so this census is better evidence about 2010–2018 tools than about
   2022–2023 ones.
