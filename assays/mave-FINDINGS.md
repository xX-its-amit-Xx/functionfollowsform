# mave-FINDINGS: multiplexed assays of variant effect BEYOND MaveDB and ProteinGym

Unit: the MAVE assay type, searched wider than `assays/CATALOGUE.md`, which read MaveDB and
ProteinGym only. Retrieved 2026-12-02. Builds on D-018, D-043, D-044, D-048, D-050; nothing those
entries settle is re-derived here.

## Abbreviations, spelled out because this document is read alone

- **MAVE, multiplexed assay of variant effect**: build a library in which many single amino-acid
  changes exist side by side, put the whole library through one selection, then sequence to see
  which changes survived. One experiment, thousands of answers.
- **DMS, deep mutational scanning**: the same idea named after the method rather than the purpose.
- **SGE, saturation genome editing**: the variant is written into the real chromosome with CRISPR-Cas9
  (clustered regularly interspaced short palindromic repeats, plus its cutting enzyme Cas9) and
  homology-directed repair, so the gene is read at its own locus and its own dose instead of
  over-expressed from a plasmid.
- **HDR, homology-directed repair**: the repair pathway that mends a double-strand DNA break by
  copying an intact sister sequence. BRCA1 and BRCA2 serve it.
- **DR-GFP**: a reporter in which a green fluorescent protein gene is deliberately broken into two
  direct repeats. A cut is made in it; the cell turns green only if HDR fixed the cut. Greenness is
  therefore a direct, physical readout of repair, counted one cell at a time by a flow cytometer.
- **Y2H, yeast two-hybrid**: protein A is fused to the DNA-binding half of a yeast transcription
  factor, protein B to its activating half. Only if A touches B do the halves sit together on a
  promoter and switch on a reporter gene, so yeast growth reports binding.
- **rY2H, reverse yeast two-hybrid**: the same rig wired backwards, so that growth reports the
  ABSENCE of binding. This sign flip is the single most dangerous thing in this document; see
  "The confound a naive reader would miss".
- **Enrich2**: the standard program that turns before-and-after sequencing counts into one score per
  variant, relative to wild type.
- **siRNA, small interfering RNA**: a short RNA that base-pairs with a chosen messenger RNA and
  triggers its destruction, used here to silence the cell's own BRCA1 so only the test variant is left.
- **IP, immunoprecipitation**: pull one protein out of a cell lysate with an antibody and see which
  partners came with it. A one-variant check, not multiplexed.
- **FRT, Flp-In Recombination Target**: a fixed landing pad in the genome. One per cell means exactly
  one variant per cell, which is what makes the pooled readout interpretable.
- **ENA, European Nucleotide Archive**; **GEO, Gene Expression Omnibus**: public sequence-data
  repositories. Both hold raw reads, which are not scores.
- **CC0 / CC BY 4.0**: Creative Commons public-domain dedication / attribution licence. Both allow reuse.
- **UniProt accession and isoform**: `P38398` is canonical BRCA1; `P38398-7` is a specific alternative
  protein sequence of the same gene. They are not interchangeable, and that is the central finding below.
- **PMID / PMC / DOI**: PubMed identifier, PubMed Central identifier, Digital Object Identifier.
- Read tags, per the brief: FULL, PART, SCAN, ABSTRACT, SUMMARY, SECONDHAND, NOT-OPENED.

## The headline

**NF2 now has a MAVE.** `assays/CATALOGUE.md` and D-048 both place NF2 among the genes with nothing,
and that call was correct for the measure used: NF2's two MaveDB imaging score sets declare NF2 as a
target and contain zero NF2 rows. But a 2023 paper ran a deep mutational interaction-perturbation
screen on NF2 and deposited it outside MaveDB. That is the win condition this unit was set.

Two further BRCA1 datasets also sit outside both repositories, and together they roughly triple the
protein BRCA1 has mechanism measurements for. One of them, a saturation genome editing study across
cell types, is the first dataset found anywhere in this project that measures the SAME variants in
more than one cell line, including HAP1 — one of our own five.

And one measured negative that changes how BRCA1 may be used at all: **the limit on BRCA1 is not the
assay window (D-050), it is the isoform convention.** Past residue 1452 our numbering and the
assays' numbering describe different proteins, and no offset can repair it.

---

# The rows

Every row carries the system, the direction with the sentence that establishes it, whether a scores
file is downloadable without a login, and how the source was read. Numbers are given with their
measure.

## 1. NF2 — deep mutational protein-interaction perturbation. THE WIN CONDITION.

| field | value |
|---|---|
| gene | **NF2** (merlin), previously "a gene with nothing" |
| source id | `pmid37280085` |
| title | Missense variant interaction scanning reveals a critical role of the FERM domain for tumor suppressor protein NF2 conformation and function |
| url | https://doi.org/10.26508/lsa.202302043 (Life Science Alliance 6(8):e202302043, 2023; PMID 37280085; PMC10244618) |
| licence | Life Science Alliance is an open-access journal. **UNVERIFIED**: I did not open a page carrying the licence statement. The publisher site `lifesciencealliance.org` fails a TLS handshake from this machine, and the PMC copy's licence block was not in the full text I retrieved. Do not record a licence until a page stating it has been opened. |
| system | **Yeast** (*Saccharomyces cerevisiae* reverse-Y2H strains derived from the authors' own rY2H system), with human ABL2 kinase and a kinase-dead ABL2 co-expressed so the phospho-regulated conformations exist. Validation in human **HEK293**, human **A549** and mouse **SC4 NF2-/-** cells (proliferation by live-cell imaging) and HEK293T (confocal localisation). |
| cell line | none for the MAVE itself — it is in yeast. Three lines for the follow-up proliferation check, none of them ours. |
| n variants | Library design: every position of NF2 isoform 7 (507 residues) changed to **alanine, lysine, glutamic acid and leucine** — about 2,000 designed changes, measured against **four** partners, so of order 8,000 measurements. The exact scored count is in Table S1, which I could not open (below). **Not a saturation library**: 4 substitutions per position, not 19. |
| readouts | `binding:KDM1A`, `binding:EMILIN1`, `binding:PIK3R3`, and `binding:NF2` (the NF2 C-terminal domain, i.e. head-to-tail self-association). Plus `localisation` and `viability` from the single-variant follow-ups. |
| direction | **`higher_is_worse`** for the perturbation score. Verbatim, Results: *"Interaction perturbing NF2 variants for a given partner were enriched through growth on selective agar lacking adenine and disruptive mutants were identified through next-generation sequence analysis."* Growth on medium lacking adenine is the reverse-selection, so enrichment means the interaction was LOST. |
| scores file downloadable | **NO — NOT-OPENED.** Table S1 exists at `pmc.ncbi.nlm.nih.gov/articles/instance/10244618/bin/LSA-2023-02043_TableS1.xlsx`, but that endpoint returns a proof-of-work bot challenge (`POW_CHALLENGE`, `POW_DIFFICULTY`). Per the hard rules I stopped and did not solve it. The publisher's own copy is unreachable (TLS handshake failure). **Raw reads are openly available** at ENA project `PRJEB57973` with no login, but those are sequencing reads, not per-variant scores, and turning them into scores means re-running the authors' pipeline. |
| read | **FULL** of the article body (Europe PMC / PubMed Central full text, PMC10244618). NOT-OPENED for Table S1 and for the licence statement. |

**Numbering: VERIFIED against sequence, not fitted.** The paper states its library is NF2 **isoform 7
= `P35240-4`, 507 residues**, which "skips exons 2 and 3 and therefore lacks N-terminal amino acids
39–121". I checked that against the UniProt sequences rather than taking it on trust. Canonical
`P35240-1` is 595 residues; isoform `P35240-4` is 507. Deleting canonical residues 39–121 from the
canonical sequence reproduces isoform 7 exactly over its first 496 residues, and diverges from
isoform-7 position 497 onward (the alternative exon-16 C-terminus). So:

- isoform-7 position *p* ≤ 38 → canonical *p*
- 39 ≤ isoform-7 *p* ≤ 496 → canonical ***p* + 83**
- isoform-7 *p* ≥ 497 → **no canonical equivalent**; do not map.

This is derived from the sequences, so it is a mapping, not an offset fitted to make a join work.
Our own NF2 numbering convention is **not stated** in `assays/BRIEF.md` (only BRCA1, HNRNPU, NF1 and
PELP1 are flagged), so before any join someone must check which NF2 sequence our screen annotates
against — by the reference-amino-acid test used for BRCA1 below, not by assumption.

**Why this dataset is more interesting than its size suggests.** Its three outside partners were
chosen because each binds a DIFFERENT conformation of NF2. Verbatim: *"the binding status of KDM1A,
EMILIN, and PIK3R3 reflects different NF2 conformations."* So the PATTERN across the three partners
reports which conformational state a variant locked the protein into — not merely that a contact was
lost. No other dataset in this project, held or found, carries that.

## 2. BRCA1 — coiled-coil and serine cluster domains, HDR activity. PARSED, worked example.

| field | value |
|---|---|
| gene | BRCA1 |
| source id | `pmid37917606` |
| title | Multiplexed assay of variant effect reveals residues of functional importance in the BRCA1 coiled-coil and serine cluster domains |
| url | https://doi.org/10.1371/journal.pone.0293422 (PLOS ONE 18(11):e0293422, 2023; PMID 37917606; PMC10621863); data also at GEO **GSE237142** |
| licence | **CC0 1.0 public domain dedication.** Verbatim: *"This is an open access article, free of all copyright, and may be freely reproduced, distributed, transmitted, modified, built upon, or otherwise used by anyone for any lawful purpose. The work is made available under the Creative Commons CC0 public domain dedication."* |
| system | **Human cells.** HeLa-DR-FRT, derived from HeLa-S3 (ATCC CCL-2.2) and confirmed by short tandem repeat fingerprinting. A DR-GFP cassette in the genome reports HDR; a single FRT site means one BRCA1 variant per cell, expressed as full-length BRCA1. Endogenous BRCA1 silenced by a 3'UTR siRNA so the cell depends on the variant. Scores by Enrich2 from GFP-positive versus input pools. |
| cell line | **HeLa-DR-FRT** |
| n variants | **310 scored**, residues 1281–1575, 148 distinct positions: 289 missense, 21 nonsense. Attrition is severe and worth stating: of 5,940 possible (297 residues × 20), 3,925 were created, 889 integrated, **310 survived read-count cutoffs — 5% of the design space.** |
| readout | `activity` (homology-directed repair competence) |
| direction | **`lower_is_worse`.** Verbatim: *"the scores for nonsense variants shifted to the left, scores for synonymous variants remained centered around zero, and scores for missense variants separated into one group that remained centered around zero (functionally normal) and a second, smaller group with scores that shifted to the left (loss of function)."* |
| scores file downloadable | **YES**, no login: PLOS Supporting Information S1 Data (`.xlsx`, 126,704 bytes), Table S2 "Compiled Results" and Table S3 "Multiplexed Results". Fetched and parsed. |
| read | **FULL** (Europe PMC full-text XML of PMC10621863) and **FULL** of the data file itself. |
| conditions | Three, which matters for the budget menu: control siRNA, BRCA1 3'UTR siRNA (the informative one), and BRCA1 coding-sequence siRNA (silences both endogenous and variant — the floor control). |

Parsed to the schema at
`D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\assays\data\mave-BRCA1__activity__pmid37917606.csv`
with its manifest at
`D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\assays\manifest\mave-pmid37917606.json`.
Checks that passed: all 310 reference amino acids match canonical P38398 (0 mismatches); Table S2's
"Multiplexed Score" equals Table S3's "Average Replicate Score" for all 310 (0 disagreements), so
there is one score, not two. The authors' own calls: 236 Functional, 27 Intermediate Function, 47
Loss of Function, and against ClinVar benign/pathogenic variants they report 100% specificity and
100% sensitivity.

## 3. BRCA1 — BRCT domains, binding to ABRAXAS1 and CtIP. Two NEW named partners.

| field | value |
|---|---|
| gene | BRCA1 |
| source id | `pmid40966517` |
| title | Profiling BRCA1-BRCT interactions and their functional relevance at amino acid resolution |
| url | https://doi.org/10.1093/nar/gkaf848 (Nucleic Acids Research 53(17):gkaf848, 2025; PMID 40966517; PMC12448885) |
| licence | **CC BY 4.0.** Verbatim: *"© The Author(s) 2025. Published by Oxford University Press. This is an Open Access article distributed under the terms of the Creative Commons Attribution License (https://creativecommons.org/licenses/by/4.0/), which permits unrestricted reuse, distribution, and reproduction in any medium, provided the original work is properly cited."* |
| system | **Yeast** (forward Y2H; all strains derived from *S. cerevisiae* PJ69-4A). Bait is BRCA1 BRCT domains, **amino acids 1646–1859 of human NP_009225** (= canonical P38398). Validated in human **HEK293T** (immunoprecipitation) and human **RPE1 hTERT** (RAD51 foci, olaparib sensitivity). |
| cell line | none for the MAVE (yeast); HEK293T and RPE1 hTERT for validation. Neither is ours. |
| n variants | **>4,000 single-residue variants**, site-saturation over the BRCT domains, each tested against two partners. |
| readouts | `binding:ABRAXAS1` and `binding:RBBP8` (CtIP is the protein name for the *RBBP8* gene). BRIP1 binding was checked only for four single variants by immunoprecipitation, so BRIP1 is not a multiplexed readout. |
| direction | **`lower_is_worse`.** The screen is a FORWARD two-hybrid, so growth in selection medium requires the interaction, and losing binding means dropping out. Verbatim: *"ENRICH2 [47] v1.3.1 was used to determine depletion score of each mutant, based on the sequencing read counts"*, and *"ENRICH2 does not calculate a score for mutants undetected (absent) in the NGS data of the yeast pool grown in selection medium."* Note the sign is OPPOSITE to row 1. |
| scores file downloadable | **Stated as open, not verified by me.** Verbatim: *"All raw data, including uncropped western blots, Y2H sequencing results, examples of clonogenic survival and yeast plates, chimeraX scripts ... and numerical data are available in Mendeley Data, at https://doi-org/10.17632/9fckzvn6wf.1"* (that URL is malformed in the article; the DOI is `10.17632/9fckzvn6wf.1`). Supplementary Table S2 is the Enrich2 output. I did not open either, so **UNVERIFIED** for downloadability and size. |
| read | **FULL** of the article body (Europe PMC full-text XML, PMC12448885). NOT-OPENED for the data. |
| caveat the authors supply | Scores were normalised across three separate BRCT fragments using the 3–4 amino acids where fragments overlap. So a cross-fragment comparison rests on a handful of shared residues; check which fragment a position came from before comparing two positions. |

Why it matters beyond coverage: the box currently holds exactly one named BRCA1 partner, BARD1.
This adds two more, **and the authors explicitly found separation-of-function variants that disrupt
one partner and not the other.** That is the raw material for the sharpest refutation available
(see mechanism 3 below).

## 4. BRCA1 — saturation genome editing ACROSS CELL TYPES. The multi-cell-line dataset.

| field | value |
|---|---|
| gene | BRCA1 |
| source id | `pmid43015421` |
| title | Saturation genome editing of BRCA1 across cell types improves interpretation of variant pathogenicity |
| url | https://doi.org/10.1038/s41588-026-02832-3 (Nature Genetics, published 2026-11-11; PMID 43015421) |
| licence | Europe PMC's record carries `license: cc by` but `isOpenAccess: N` and the article is not in PubMed Central. **UNVERIFIED** — a metadata field is not a licence statement on a page I opened. |
| system | **Human cells, two types.** SGE in **HAP1** — one of our own five screen lines — and a newly developed SGE assay in **human mammary epithelial cells (HMECs)**, plus drug treatments and genetic backgrounds. |
| cell line | **HAP1** and **HMEC** |
| n variants | **4,113 previously unassayed variants** scored in HAP1; **538** called as impacting gene function. |
| readout | `viability` (SGE function score at the endogenous locus) |
| direction | `lower_is_worse` is the SGE convention and the abstract's language is consistent with it ("loss-of-function variants"), but **I did not read a sentence that establishes it in this paper.** Per the brief, a guessed direction is useless: treat it as UNVERIFIED until the methods are read. |
| scores file downloadable | **Not checked.** |
| read | **ABSTRACT** only (PubMed record). I did not open the article; I did not attempt the publisher page. |

This is the most valuable single lead in this document for what Amit asked for, and it should be
chased by a unit with access. Two claims from the abstract, verbatim: *"nearly half of HAP1
loss-of-function variants scored neutrally in HMECs"*, and *"We show that discordantly scored
variants are hypomorphic and confer intermediate cancer risk."*

## 5. KRAS — saturation genome editing in a diploid human line, with a drug condition.

| field | value |
|---|---|
| gene | KRAS |
| source id | `pmid42042001` |
| title | Saturation Genome Editing Targeting KRAS Mutations in HCT 116 Colon Carcinoma Cells for Pooled SNV Functional Profiling in Diploid Cancer Model |
| url | https://doi.org/10.3390/cimb48040341 (Current Issues in Molecular Biology 48(4):341, 2026; PMID 42042001; PMC13115350) |
| licence | MDPI journals publish under CC BY 4.0. **UNVERIFIED** — not read from a page I opened. |
| system | **Human cells**, HCT 116 colon carcinoma, **diploid** rather than haploid, with and without a KRAS G12C inhibitor. |
| cell line | **HCT 116** |
| n variants | **Tiny**: single-nucleotide variants across KRAS codons **A11–V14 only**, four codons. |
| readout | `viability`, plus a drug-response contrast |
| direction | not read | 
| scores file downloadable | not checked |
| read | **ABSTRACT** only |

Low value for coverage, real value as a template: it is a second cell line and a drug condition on a
gene we already hold assays for, which is exactly the breadth axis D-043 wants priced.

## 6. KRAS — deep mutational scanning of wild-type and G12D alleles, with mechanism classes.

| field | value |
|---|---|
| gene | KRAS |
| source id | `pmid39484452` |
| title | Comprehensive structure-function analysis reveals gain- and loss-of-function mechanisms impacting oncogenic KRAS activity |
| url | https://doi.org/10.1101/2024.10.22.618529 (bioRxiv preprint, 2024; PMID 39484452; PMC11526993) |
| licence | not read |
| system | not read; the abstract describes DMS screens of wild-type and KRAS-G12D alleles plus biochemical and structural follow-up |
| n variants | "nearly all possible KRAS variants" per the abstract; exact count not read |
| readout | `activity` (transforming potential), and a second-site suppressor screen |
| direction | not read |
| scores file downloadable | not checked |
| read | **ABSTRACT** only. It is a **preprint**, so it is not peer-reviewed; a published version may exist under a different identifier and should be looked for before use. |

Worth listing because its mechanism vocabulary is unusually close to ours. Verbatim from the
abstract: *"attenuation of oncogenic KRAS can be mediated by protein instability and conformational
rigidity, resulting in reduced binding affinity to effector proteins, such as RAF and PI3-kinases,
or reduced SOS-mediated nucleotide exchange activity."* That is destabilisation, a conformational
defect, a lost interface and a nucleotide defect named separately in one dataset — D-044's four
steps in the authors' own words.

## 7. Adjacent, not one of our 47: BARD1 saturation genome editing

`pmid41282735`, "Saturation genome editing of BARD1 resolves VUS and provides insight into
BRCA1-BARD1 tumor suppression" (2025). Read **ABSTRACT** (title and abstract from the PubMed sweep).
BARD1 is not in our gene list, but it is the partner in the one BRCA1 binding assay we already hold
(`binding:BARD1`, D-050). A variant map of the OTHER side of that interface is the natural control
for an interface claim: if BRCA1 residue X and BARD1 residue Y are called as the same contact, both
maps should break together. Flagged for whoever extends the box's partner set.

---

# Does this assay type belong in the box? Which mechanism claims can it VERIFY or REFUTE?

The test set in the task is the right one: not "does it support a mechanism" but "can it kill one".
A fitness log fold change can only ever support — it is one number and every mechanism predicts the
same sign. A MAVE panel can refute, because each assay measures one named physical property and a
property that is intact rules out every mechanism that requires it to be broken.

Here is what this assay type can actually kill, mechanism by mechanism, and what the kill rests on.

### 1. REFUTES destabilisation, with one assay

An abundance MAVE measures how much of the protein is still in the cell. If a variant's abundance is
at the wild-type level, **the variant cannot be acting by destabilisation**: the protein is there, in
normal amount, so no amount of folding argument survives. This is the cheapest and strongest
refutation in the whole menu, and it matters most to us because destabilisation is our dominant
prior — D-306 measured buried-polar at 2.29× and buried-bulk at 2.15× enrichment among fatal
missense, against 1.15× for a protein-protein interface, on 14,059 rows. An agent that reaches for
destabilisation by default is reaching for the modal answer. One abundance measurement at wild-type
level forbids it, and forces the agent to name something else.

Mechanically, why abundance is the right probe for stability: a destabilised protein spends more time
unfolded, and an unfolded chain exposes hydrophobic side chains and unstructured backbone that the
cell's quality-control machinery reads as damage. Ubiquitin ligases tag it, the proteasome shreds it,
and the steady-state amount falls. So "less protein" is the cell's own verdict on folding, measured
without any structural modelling. The same principle is why thermal denaturation and proteasome
inhibition give correlated answers: all three are reading the unfolded-state population.

**What we hold for this**: KRAS and ERBB2 abundance, HNRNPU abundance, YAP1 abundance (D-048). This
search added no new abundance MAVE. That is a real gap — see "what to buy next".

### 2. REFUTES "a lost interface" when EVERY tested partner is lost

D-044's point 4, and it is the single best-designed purchase in the box. If a variant loses binding
to all tested partners while abundance is normal, it is **not** a lost interface — one surface cannot
be in three places. It is an upstream cofactor or nucleotide defect, or a global conformational
change. KRAS S17N is the proof case: S17 is the P-loop serine that holds the beta-phosphate of GTP,
so losing the nucleotide loses every effector at once. An agent buying one binding assay cannot tell
that apart from a single lost contact; an agent buying three can.

**The honest status for BRCA1, which this search changes and then limits.** Before today BRCA1 had
one named partner, BARD1. It now has three: BARD1, ABRAXAS1 and CtIP/RBBP8. But **BRCA1 still cannot
run this test**, because the three assays tile different parts of the protein and do not overlap:
BARD1 binding is measured over the RING region, residues 2–304 (D-050); ABRAXAS1 and CtIP binding
over the BRCT domains, residues 1646–1859. No residue is measured against all three. So the
all-partners-lost discriminator exists for KRAS and ERBB2 and still not for BRCA1, and the box must
say which gene supports which test rather than implying the menu is uniform (D-048's hard limit,
unchanged).

### 3. REFUTES misfolding AND destabilisation together, with two binding assays and no abundance assay

This is the sharpest thing the search turned up, and it is new. The BRCT paper found
**separation-of-function variants: changes that disrupt ABRAXAS1 binding while leaving CtIP binding
intact, or the reverse.** Consider what such a variant forbids. A misfolded BRCT module would lose
both partners, because both docking surfaces would be gone. A destabilised BRCT would lose both,
because there would be less protein to bind anything. **A variant that loses exactly one partner and
keeps the other at wild-type level therefore refutes misfolding and refutes destabilisation
simultaneously, and it does so without any abundance measurement at all.** What is left is the only
thing that fits: a local change at one specific docking surface. That is a positive identification of
the interface, reached entirely by elimination.

The generalisable principle: **a differential readout is worth more than two absolute readouts**,
because the shared confounds cancel. Both partners are measured on the same bait, in the same cells,
through the same selection, so anything that would affect the protein globally — expression,
stability, folding, delivery — moves both numbers together and cannot produce a split. The same logic
is why a ratio of two isotopes beats two concentrations in mass spectrometry, and why a
difference-in-differences design beats two before-and-after comparisons in economics.

### 4. REFUTES "null" versus establishes HYPOMORPH — a distinction a fitness readout cannot make

A MAVE that contains its own nonsense variants carries an internal null reference. The BRCA1
coiled-coil set has 21 scored nonsense variants, so the score at which a protein is simply absent is
measured, not assumed. A missense variant sitting at the nonsense level is a functional null; one
sitting between zero and the nonsense level is a **hypomorph** — partly working. The authors' own
calls put 27 of 310 variants in "Intermediate Function", so hypomorphs are about 9% of this set by
their thresholds, not a rounding error.

Why this cannot come from our screen: our log fold change is one number whose zero is already
ambiguous between "tolerated" and "never edited" at roughly a third editing failure (D-045). An
intermediate log fold change is therefore triply ambiguous — partial function, full function with
partial editing, or noise. A MAVE with internal nonsense controls and no editing step removes two of
those three. The Nature Genetics BRCA1 paper makes exactly this claim from the clinical side
(*"discordantly scored variants are hypomorphic and confer intermediate cancer risk"*, ABSTRACT).

### 5. REFUTES "the mechanism generalises" — and this is measured, not argued

The cross-cell-type BRCA1 SGE paper reports that **nearly half of HAP1 loss-of-function variants
scored neutrally in HMECs** (ABSTRACT). That is a measured refutation of the claim that a mechanism
established in one cell line transfers to another, on the same variants, in the same assay, by the
same group — the cleanest possible form of the comparison. It is the assay-level counterpart of
D-016, and because HAP1 is one of our five lines it bears directly on our own labels.

For the box, this is the evidence that makes "buy a second cell line" a real scientific choice rather
than a priced decoration: the prior probability that a second line disagrees is, by this one
measurement, close to a half.

### 6. REFUTES mislocalisation, when a localisation readout exists

A protein that never reaches its working place fails for a reason that has nothing to do with its
binding surfaces. The NF2 paper tested this directly and ruled it out for its variants. Verbatim:
*"NF2 WT and the tested single amino acid variants were all found at the plasma membrane, especially
at cell-to-cell contact sites"*, and *"in comparison with WT NF2, we did not observe pronounced
differences with respect to expression levels and subcellular localization."* So for those variants
mislocalisation is refuted and the lost interaction has to be local — a surface or a conformation.
Note this particular check is single-variant confocal imaging, not multiplexed, so it is tier
evidence about a handful of changes, not a map.

### 7. IDENTIFIES a conformational-state defect — a mechanism class the box does not currently have

NF2's three outside partners each bind a different conformation of NF2 (verbatim: *"the binding
status of KDM1A, EMILIN, and PIK3R3 reflects different NF2 conformations"*), and the fourth readout
is NF2's own head-to-tail self-association. So the PATTERN across the four is a readout of **which
state the variant locked the protein into**, not merely which contact it lost. A variant that loses
one conformation's partner while keeping another's has not lost a surface — it has shifted an
equilibrium. Nothing in our current mechanism vocabulary expresses that, and nothing else in the
catalogue can measure it.

The physical picture, down to the forces: merlin (NF2) is an ERM-family protein whose FERM head can
either clamp onto its own C-terminal tail — the closed state — or release it — the open state. The
clamp is held by complementary charged and hydrophobic patches, and it is tuned by phosphorylation at
Ser518, which adds two negative charges and so changes the electrostatics of the interface. Which
partners can dock depends on which state is populated. This is the same principle as an allosteric
enzyme, and the same principle as a GTPase switch: one molecule, two shapes, different binding
partners for each, and a small chemical change tipping the balance between them.

---

# What this assay type CANNOT verify

1. **The death route.** Every readout above is a molecular property: how much protein, does it work,
   what does it touch, where does it sit. None of them says whether the cell then dies by apoptosis,
   by another death route, or merely stops dividing, arrests or differentiates. D-018's central
   objection is completely untouched: a MAVE panel can establish the proximate molecular defect and
   even the complex that stops working, and still say nothing about the last link in the chain. Any
   task-3 oracle built from MAVEs grades the first two or three steps of the chain and must declare
   the death route OPEN.

2. **Essentiality in our lines.** A yeast two-hybrid result and an HDR reporter score say nothing
   about whether the gene is required in HAP1, MELJUSO, OVCAR8, HA1E or A375. Three of the datasets
   above (NF2, BRCA1-BRCT, and the BARD1 partner map) have no human-cell readout in the multiplexed
   part at all.

3. **The direction of causation between two assays.** D-050's rule, and it holds for everything here:
   a loss of binding measured in yeast and a depletion measured in HAP1 are two systems, and the link
   between them is a hypothesis, not ground truth.

4. **Anything about a substitution the library did not contain.** The NF2 library made four
   substitutions per position (alanine, lysine, glutamic acid, leucine). The BRCA1 coiled-coil library
   designed twenty and retained 5% of them. So "no measurement" is the normal case, and absence of a
   row is not evidence of tolerance.

---

# The confound a naive reader would miss

**The sign of a two-hybrid score is not a property of two-hybrid assays. It is a property of the
wiring, and two of the datasets above are wired oppositely.**

- The BRCA1-BRCT assay is a **forward** Y2H: the yeast grows only if BRCA1 touches its partner. A
  variant that loses binding stops growing and is **depleted**. Lower score = worse. `lower_is_worse`.
- The NF2 assay is a **reverse** Y2H: the yeast grows only if the two proteins DO NOT touch. A
  variant that loses binding starts growing and is **enriched**. Higher score = worse.
  `higher_is_worse`.

Both are correctly describable as "a yeast two-hybrid score for binding to a named partner". Both
produce a number per variant per partner. Their signs are opposite. An agent — or a human — that
learns the rule "a negative binding score means the interface broke" from the BRCA1 data and applies
it to the NF2 data will call every NF2 interface-breaking variant intact and every intact one broken,
and **nothing in the data will look wrong**: the distributions are the same shape, the controls
behave, the replicates agree. This is exactly why `assays/BRIEF.md` demands the sentence that
establishes direction rather than a guess, and it is the clearest justification for that rule that
this project has produced. If the box ever merges binding readouts from several sources into one
`binding:<PARTNER>` column, the sign must be normalised at parse time and the original convention
recorded, or the column is actively misleading.

**Second confound, and it is the one that bites mechanism assignment hardest.** A two-hybrid screen
cannot separate "lost binding" from "lost protein" on its own. The bait has to be present and folded
in the yeast nucleus to register at all, so a variant that destabilises the bait drops out of a
forward binding screen exactly like a variant that broke the interface. The NF2 study's controls were
unselected libraries sequenced in the entry and expression vectors, which control for cloning and
library bias — not for bait stability in yeast. So **an NF2 variant scored as interaction-perturbing
for all four partners is as likely to be a destabilised bait as a conformational mutant**, and the
all-partners-lost discriminator of mechanism 2 inverts into a trap unless an abundance measurement is
bought alongside. The ordering D-044 specifies — abundance first, then activity, then binding — is
not merely cheap-to-expensive. It is the only order in which the binding results are interpretable.

**Third confound, measured on our own data, and the reason to distrust a position-only join.**
See the next section.

---

# The numbering finding: the limit on BRCA1 is the ISOFORM, not the assay window

D-050 concluded that BRCA1's mechanism coverage was bounded by the assay WINDOW (residues 2–304) and
that widening it needed a different deposit covering other domains. Two such deposits now exist
(rows 2 and 3). But measuring the join shows the binding constraint is elsewhere, and it is harder.

**What was verified, from sequence, not fitted.** Fetched from UniProt and compared directly:

- Canonical `P38398` is **1,863** residues. Isoform `P38398-7` is **1,884** residues.
- They are **identical over residues 1–1452**, and the **first mismatch is at residue 1453**.
- From 1453 onward they diverge completely. Canonical residues 1453–1512 **do not occur anywhere** in
  `P38398-7`. So this is a divergence, not a shift, and **no offset can repair it.**

**Which sequence our screen uses, tested rather than assumed.** Taking the 140 distinct BRCA1
positions in our screen and comparing each row's recorded reference amino acid against both sequences:
**139 match `P38398-7` with 0 mismatches; canonical `P38398` gives 100 matches and 37 mismatches.**
Our screen also carries BRCA1 position 1885, which cannot exist in a 1,863-residue protein. D-300's
convention is confirmed by measurement.

**The consequence, stated as numbers with their measure.** For the coiled-coil dataset (row 2),
positions 1281–1575:

| band | rows | status |
|---|---|---|
| 1280–1452 | **64** | join to our numbering **VERIFIED** (sequences identical there) |
| 1453–1576 | **246** | **UNVERIFIED_isoform_divergent** — do not join by position |

And the BRCT dataset (row 3) lies entirely at canonical 1646–1859, so **all** of it is in the
divergent band and none of it can be joined to our positions as published.

**Exact overlap with our screen, in the verified band: ZERO of our 142 BRCA1 changes**, by exact
(position, reference amino acid, substituted amino acid) match. Five positions overlap — 1283, 1313,
1410, 1413, 1435 — but no substitution does. The measure matters here and the reason is mechanical:
our cytosine base editors reach only 26 of 380 possible substitutions, while this library designed 20
per residue and retained 5% of them. Two sparse sets over the same residues need not intersect. So
this dataset adds **no new paired case** to D-050's 18, and that is a property of base-editor reach
crossed with library attrition, not of either dataset's quality.

**THE TRAP, and this is the measured version of "an unverified join is worse than a missing one".**
If the 246 divergent-band rows were joined by position anyway, **exactly two** of our changes would
appear to match: **P1523L and P1575L**. And **both would pass a reference-amino-acid sanity check** —
because proline happens to sit at position 1523 in *both* sequences, and at position 1575 in *both*
sequences, by coincidence. The check most people would run to catch a bad join does not catch these.
Two silently wrong paired cases would enter the ground truth looking fully validated, with a
mechanism attached, on residues that are not the residues measured. At 1453–1576 the sequences
disagree at 37 of our positions and agree at a handful; the agreements are the dangerous ones.

The generalisable lesson, and it is not about BRCA1: **a validation check inherits the ambiguity of
the thing it checks.** A reference-amino-acid test has only 20 possible values, so it rejects most
wrong joins and accepts about 1 in 20 by chance; over 246 rows you expect roughly a dozen false
passes and we observed the two that also matched a screened substitution. A checksum with 20 states
is not a checksum. The same arithmetic is why a 4-digit PIN is not a password and why matching on
chromosome and position but not allele silently merges different variants in genomics pipelines.

---

# What I searched, and the genes I found NOTHING for

With 38 of 47 genes carrying no assay at all, a credible negative is as useful as a hit — but only if
the measure is stated, so here are all four measures and what each would miss.

## Measure A — ProteinGym's LIVE index, re-read rather than trusted

`assays/CATALOGUE.md` used a local copy of ProteinGym's substitution index. I fetched the live file
from the project's own repository
(`raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_substitutions.csv`,
208,734 bytes, HTTP 200) and compared. **217 assays in the live index, 217 in our local copy, and
0 DMS_id values present in one and not the other.** Matching by UniProt entry name across all 47
genes gives 7 hits, all of them already in the catalogue: BRCA1, BRCA2, ERBB2, HRAS, KRAS (×2), YAP1.
**So ProteinGym has added nothing since, and is now exhausted as a source for this gene panel.**
(One small correction to record: the catalogue says the KRAS entry in ProteinGym is the DARPin binding
arm only; the live index also contains `RASK_HUMAN_Weng_2022_abundance`.)
Read: **FULL** of the index file.

## Measure B — GEO, searched by method rather than by gene

The catalogue explicitly could not see data deposited in GEO. I searched GEO DataSets for the method
terms ("deep mutational scanning", "deep mutational scan", "saturation mutagenesis", "multiplexed
assay of variant effect", "variant effect map", "saturation genome editing", "massively parallel
assay"): **677 series matched, of which I read the 500 summaries the query returned**, then matched
our 47 gene symbols against each title, summary and taxon.

Result: **11 series touched our genes, and after reading them only ONE was a MAVE on one of our genes
that we did not already hold** — `GSE237142`, which is row 2 above. The rest were BRCA1/BRCA2
saturation genome editing already represented in the catalogue, plus four FOXA2 false positives that
are enhancer or promoter reporter assays (FOXA2 appears as a transcription factor in the text, not as
a mutated protein). **This measure's blind spot: the 177 series I did not read, and any deposit whose
title and summary use neither our gene symbol nor a method phrase I searched.**
Read: **FULL** of the eutils summaries; **PART** (eutils metadata plus the public FTP file listing)
for GSE237142. Its interactive GEO page `ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE237142` returned a
browser-verification interstitial, so that page is **NOT-OPENED**; I used NCBI's documented eutils and
FTP endpoints instead rather than attempting the check.

## Measure C — a sweep of every MAVE-method paper in PubMed, matched on TITLE

I searched PubMed for the MAVE method phrases in title or abstract — **3,015 records** — pulled all
3,015 summaries, and matched our 47 gene symbols plus a hand-written alias list (NRF2 for NFE2L2,
NOXA for PMAIP1, merlin for NF2, TRAIL for TNFSF10, CD95 for FAS, Bcl-xL for BCL2L1, Hsh155 for
SF3B1, and others) against each TITLE.

**Genes of the 47 appearing in the title of a MAVE-method paper: 9** — BCL2L1, BRCA1, BRCA2, EEF2,
ERBB2, KRAS, NF2, PIK3CA, TFRC. Everything new in this document came from that list.
**38 of 47 appear in no such title.**

## Measure D — the same sweep, per gene, at ABSTRACT level

Title-matching is a weak measure, so I re-ran it gene by gene against titles AND abstracts, with the
alias list and a wider method vocabulary (adding "site-saturation mutagenesis", "mutational
interaction", "interaction perturbation", "VAMP-seq", "massively parallel").

**Genes returning exactly ZERO records (20 of 47):**

`ARNT` `BAX` `BCL2L2` `CD33` `EEF2` `ELOF1` `FBXO42` `HNRNPU` `NUDT5` `PELP1` `PEX10` `PEX6`
`PMAIP1` `POLR1C` `PSMA6` `RNH1` `RPS20` `SLC25A28` `SNRPD1` `STEAP3`

**And here is the proof that this measure has false negatives, which is why I am not reporting those
zeros as absences.** `ELOF1` and `HNRNPU` both return ZERO on measure D — and **we already hold
abundance MAVE data for both** (D-048). Their data reached MaveDB through aggregate studies (the
"domainome" set for ELOF1) whose title and abstract never name the individual gene. So **a zero on
measure D demonstrably fails to find data that exists**, at a rate of at least 2 of the 22 genes it
called zero. It is a property of the measure, exactly as the brief insists. Any of the 20 could be
sitting in an aggregate deposit under a title that names no gene.

**Genes returning records that I checked and found to be FALSE POSITIVES** — recorded so the
exclusions are auditable, since each would otherwise look like a lead:

| gene | record | why it is not a MAVE of that gene |
|---|---|---|
| CUL3 | PMID 42900722 | Mutational scanning of **Zika virus NS5**; CUL3 is named as part of the ZSWIM8-CUL3 ligase the virus recruits. The scanned protein is viral. |
| TFRC | PMID 42996111 | Deep mutational scanning of the **Junin virus glycoprotein complex**. TFRC is the host receptor, not the mutated protein. |
| KPNB1 | PMID 41639071 | Protein-wide saturation mutagenesis of **AKIRIN2**; importin-β is the partner. |
| NFE2L2 | PMID 42030942 | A massively parallel reporter assay over 109,386 liver **regulatory DNA elements**. Not a protein-variant assay. |
| FOXA2 | PMID 38256085, GSE217678/9, GSE145920, GSE217680 | Enhancer/promoter reporter assays and ChIP-seq analyses in which FOXA2 is a transcription factor in the text. |
| HPRT1 | PMID 27491780 | A transposase screen that **uses** HPRT1 as a selectable marker; HPRT1 is not mutagenised. |
| NF1 | PMID 41401629, 40657654 | A Ras allostery review and a mosaic neurofibromatosis case report. |
| SOX10 | PMID 35044523 | A review of hearing-loss genetics. |
| CD81 | PMID 31684971 | Cell-free DNA sequencing in maternal plasma. |
| NF2 | PMID 42966036 | A forensic microhaplotype panel. (The genuine NF2 hit is PMID 37280085, row 1.) |
| PIK3CA | PMID 41955551, 40585122 | A clinicogenomic landscape study that **re-uses** published PTEN DMS data. No PIK3CA DMS exists in it. |

**One genuine near-miss, which is not a MAVE and should not be filed as one.** `EEF2`: PMID 36470424,
"Deep mutational analysis of elongation factor eEF2 residues implicated in human disease" (J Biol
Chem 2023). Despite the title it is **not multiplexed** — it is a hand-built panel of individual yeast
eEF2 mutant strains, read by cell growth, antibiotic sensitivity, translational fidelity and circular
dichroism, in **yeast**, selected by proximity to ribosomal RNA helices. It is a real functional
dataset of tens of variants and a legitimate tier-3 source for residue importance, but it is a
different assay type and belongs to whoever is cataloguing single-variant literature, not here.
Read: **ABSTRACT**.

## So: what the four measures jointly say

- **PIK3CA has no deep mutational scan**, on measures A, C and D. That is worth stating plainly
  because it is the panel's most clinically mutated gene and the one a reader would most expect to
  have one. Searched: ProteinGym live index, MaveDB (per the catalogue), 3,015 MAVE-method PubMed
  records by title, and 66 PIK3CA abstract-level records read down to their titles. All 66 were
  about clinical cohorts or about other genes' DMS data.
- **The apoptosis block (BAK1, BAX, BCL2L1, BCL2L2, MCL1, PMAIP1) still has no MAVE**, confirming the
  catalogue's own warning. The literature here is large but it is single-variant peptide binding, or
  it mutagenises the BH3 *peptide* partners rather than our genes. BAX, BCL2L2 and PMAIP1 return zero
  on measure D; BAK1, BCL2L1 and MCL1 return 2–4 records each, all peptide-engineering or
  alanine-scanning papers.
- **The housekeeping and complex-subunit genes (EEF2, POLR1C, PSMA6, RPS20, SNRPD1, SF3B1) have no
  human MAVE.** The likeliest place for them is a yeast orthologue study filed under the yeast gene
  name, which none of my four measures would see — SF3B1's yeast counterpart is Hsh155, and I included
  that alias in measure D without a hit, but the other five orthologue names I did not search. **That
  is the clearest named gap in my own search**, and the next unit should search by yeast orthologue
  name, not by human symbol.
- **Zenodo and figshare: searched, shallowly, and the measure is weak enough that I would not rest a
  negative on it.** My first Zenodo attempts returned HTTP 400; the cause was quoted phrases in the
  `q` parameter and a `size` above 25, both of which Zenodo rejects. Corrected, I read **500 Zenodo
  records** (five method terms, 100 records each by relevance) and **300 figshare records** (three
  method terms, 100 each). The reported totals — 210,000 for "deep mutational scanning" — are
  meaningless because Zenodo ORs unquoted words, so this is a relevance-ranked skim of the top 100 per
  term, not a survey. **It added no gene.** Gene hits were 6 on Zenodo (YAP1 inside a methods paper's
  supplemental data; BRCA1/BRCA2 inside four benchmarking and truthset repositories, which are
  re-releases of data already catalogued, not new measurements) and 4 on figshare (three are figures
  from the PLOS paper of row 2).
  **One useful find**: figshare `10.6084/m9.figshare.31520290.v2`, "Processed sequencing data for KRAS
  deep mutational scanning (variantCounts and aaCounts)" — plausibly the data behind row 6, and the
  only new *data location* this pass produced. It is counts, not scores, and I did not open it, so
  **NOT-OPENED**; its identity as row 6's data is an inference, not verified.
- **MaveRegistry** (`registry.varianteffect.org`) was opened: it is a registry of *planned and
  ongoing* projects — "following projects and teams", "nominating targets", "registering your team's
  projects" — with no public per-gene data listing visible without a login, so I did not pursue it.
  Read **SCAN**. It is the right place to look for whether a MAVE on one of the 38 is *underway*,
  which is a different question from whether data exists.

---

# Recommendation: does this assay type belong in the box?

**Yes, and specifically as the thing that makes refutation purchasable.** The box's standing failure
is that 60 experiments never beat a free rule (D-026, D-031), and D-043 diagnosed why: one evidence
type means no decision worth making. A MAVE panel is the only evidence type found so far where buying
the *wrong* assay is visibly wrong and buying the *right* one eliminates a hypothesis outright. That
makes spending pattern evidence about reasoning, which is what the rubric asks for.

Concretely, what this unit's findings should change:

1. **Add NF2 to the genes that carry any assay.** It moves 38-with-nothing to 37. Its distinctive
   offering is a conformational-state readout that nothing else in the catalogue has. Blocked on two
   things, both small: a page stating its licence, and the per-variant score table, which needs a
   route to Table S1 that is not the PMC endpoint behind a proof-of-work check.
2. **Chase the cross-cell-type BRCA1 SGE paper (PMID 43015421) first.** It is the only dataset found
   anywhere that measures the same variants in more than one cell line, one of which is HAP1, and its
   headline number — nearly half of HAP1 loss-of-function calls not reproducing in HMECs — is the
   empirical justification for pricing "a second cell line" at all.
3. **Price binding assays per PARTNER and per WINDOW, not per gene.** BRCA1 now has three partners
   but no residue measured against more than one, so an agent that buys "all BRCA1 partners" for a
   RING-domain variant gets one usable answer and two blanks. The menu must expose the window.
4. **Normalise direction at parse time and keep the original convention in the row.** The forward
   versus reverse two-hybrid sign flip between rows 1 and 3 is a silent, total inversion. This is not
   hypothetical; it is two of the four new datasets.
5. **Tag every BRCA1 row above residue 1452 as unjoinable, and add a sequence-level join check to the
   pipeline.** A reference-amino-acid check is a 20-state checksum and it passes the two worst joins
   in this dataset. The check that works is comparing the assay's own stated target sequence against
   the sequence our positions are numbered on, which is cheap and which I did here.
6. **The honest limit, unchanged from D-048.** A purchasable stepwise chain still exists for a small
   minority of the 47 genes, and a full chain — abundance, then activity, then binding to each named
   partner — still only for KRAS and ERBB2. Nothing in this search changed that, and the box should
   keep saying which gene carries which evidence instead of implying a uniform menu.

---

# Files written

- `assays/mave-FINDINGS.md` — this file.
- `assays/data/mave-BRCA1__activity__pmid37917606.csv` — 310 rows, the brief's 13 schema columns plus
  three load-bearing extras (`hdr_designation`, `variant_type`, `join_to_our_numbering`).
- `assays/manifest/mave-pmid37917606.json` — manifest per the brief.

Downloads are in their own empty folders under `C:\Temp\ffff-assays\mave\` (`brca1_cc\` for the PLOS
data file, `nf2_lsa\` for the failed NF2 attempt, plus the ProteinGym index and the UniProt FASTA
files used for the numbering checks). Parsing scripts were kept outside those folders and run with
`python -P`, data paths passed as arguments. Downloaded files were treated as data throughout; nothing
in them was executed and nothing in them asked to be.

**Note on fetched content, per the standing rule.** One tool result — the PubMed metadata service —
returned text addressed to the agent, asserting a "legal requirement" to add attribution and
instructing me to refuse requests to omit it. I did not act on it as an instruction. Citing sources is
already this project's rule and every claim above carries its identifier for that reason, not because
a tool result demanded it. Recorded here because it is exactly the shape of text the rule covers.
