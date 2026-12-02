# conditions-FINDINGS: the SAME variants measured under DIFFERENT conditions, and in more cell lines

Unit: the condition-contrast assay type. Searched and written 2026-12-02. Every row below carries its
read method, its licence, the system it was measured in, and the sentence that fixes the direction of
its readout. Nothing here re-derives D-018, D-043, D-044, D-048 or D-050.

**Abbreviations, spelled out here and again where they are used, because a document is read alone.**
- **LFC** = log fold change: the logarithm (base 2) of how many sequencing reads a thing has at the end
  of an experiment divided by how many it had at the start. Negative means the cells carrying it got
  rarer; positive means they got commoner.
- **MaveDB** = the Multiplexed Assay of Variant Effect database, a public repository of variant-effect
  score tables. A **score set** is one table with one score column; its **urn** (Uniform Resource Name,
  e.g. `urn:mavedb:00001268-a-1`) is its permanent identifier, which we use as `source_id` with the
  colons turned into underscores.
- **SGE** = saturation genome editing: the variant is written into the real chromosome with CRISPR-Cas9
  and a repair template, so the gene is read at its own locus and its own dose rather than
  over-expressed from a plasmid.
- **DMS** = deep mutational scanning: build a library in which many positions are changed to many amino
  acids, put it through a selection, and read the survivors' frequencies by sequencing.
- **CBE / ABE** = cytosine base editor (changes a C to a T) and adenine base editor (changes an A to a
  G). Our own screens use cytosine editors only, which is why only 26 of 380 possible substitutions are
  reachable (established, D-015).
- **DMSO** = dimethyl sulfoxide, the solvent drugs are dissolved in; a "DMSO arm" is the no-drug control
  that got the solvent and nothing else.
- **PARP** = poly(ADP-ribose) polymerase, the enzyme olaparib blocks. **PARP inhibitor** = olaparib here.
- **DepMap** = the Cancer Dependency Map, a project that knocks out every gene in turn in each of over a
  thousand cancer cell lines and records how much each knockout slows growth.
- **CC0 / CC BY 4.0** = Creative Commons public-domain dedication / Creative Commons Attribution 4.0,
  both open licences; CC BY 4.0 requires that you credit the source.
- **LZTR1** = leucine-zipper-like transcription regulator 1. It is not a transcription factor despite
  the name: it is the substrate adaptor of a cullin-3 ubiquitin ligase, the machine that attaches
  ubiquitin chains to RAS proteins so the proteasome destroys them.
- **eHAP / HAP1** = HAP1 is the near-haploid human cell line our own screens use; eHAP is a fully
  haploid derivative of it. They are related, not identical, and this document never treats a
  measurement in one as a measurement in the other.

---

## 1. What this assay type measures, in one paragraph

Take one library of variants. Split the cells into two or more pots. Treat each pot differently - one
gets a drug, one gets the solvent; or one has a second gene knocked out and the other does not; or one
is a different cell line altogether. Then read the same readout in every pot. What you get back is not
one number per variant but a **vector** of numbers per variant, one per condition, and the information
lives in the DIFFERENCES between them. A variant that scores badly in every pot has a constitutive
defect. A variant that scores normally in the control pot and badly in the drug pot has a **conditional**
defect: the protein is good enough for ordinary life and not good enough under that specific stress.
Those are two different mechanism claims, and a single-condition readout cannot tell them apart.

**Why this and not simply more variants.** Adding variants makes the map wider. Adding conditions makes
it deeper: it changes what each point on the map MEANS. Our box's standing failure is that spending 60
experiments has never beaten a free rule (D-043), because every purchase returned the same kind of
number. A condition contrast is the cheapest way to make two purchases non-redundant, because the
second purchase is only interpretable in the light of the first.

**The generalisable principle.** This is the controlled perturbation pair, and it is the same move as a
knockout rescue in genetics, a difference-in-differences estimate in economics, and an ablation in
machine learning: you do not learn what a part does by looking at it, you learn it by removing the part
in one arm and comparing. The content is in the contrast, never in the single arm.

---

## 2. The rows

Schema note first, because it affects every row: **`assays/BRIEF.md`'s row schema has no `condition`
column.** Its columns are
`gene,uniprot,position,ref_aa,alt_aa,readout,value,unit,direction,system,cell_line,n_replicates,source_id`.
For this assay type the condition is the point, so below it is carried inside `system` (as
`"...; condition: <phrase>"`) and distinguished by a per-arm `source_id`. That works, but it hides the
contrast from anything that reads the columns. **Recommendation to the brief: add an explicit
`condition` column and a `contrast_group` key so arms of one experiment can be joined mechanically.**
See section 6.

### 2a. Variant-level, same variants, different conditions - OPEN AND USABLE

| # | gene | source_id | title | condition | system / cell line | n variants | readout, direction | licence | open download, no login | read |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | BRCA2 | `urn_mavedb_00001268-c-1` | Scores from SGE of BRCA2 exon 13 | **no drug (DMSO)** | SGE in humanised mouse embryonic stem cells, PL2F7 | 252 (all three arms, same 252) | viability, `lower_is_worse` | CC0 | yes, 17,153 B text/csv | FULL (record + scores) |
| 2 | BRCA2 | `urn_mavedb_00001268-a-1` | Scores from SGE of BRCA2 exon 13 with cisplatin drug selection | **0.4 µM cisplatin** | same | 252 | viability, `lower_is_worse` | CC0 | yes, 17,162 B | FULL |
| 3 | BRCA2 | `urn_mavedb_00001268-b-1` | Scores from SGE of BRCA2 exon 13 with olaparib drug selection | **0.05 µM olaparib** | same | 252 | viability, `lower_is_worse` | CC0 | yes, 17,154 B | FULL |
| 4 | BRCA2 | `urn_mavedb_00001268-0-1` | Global scores from saturation mutagenesis of BRCA2 exon 13 | weighted mean of the three arms | same | 252 | viability, `lower_is_worse` | CC0 | yes, 17,150 B | FULL |
| 5 | KRAS | `urn_mavedb_00001302-d-1` | KRAS abundance - baseline | **baseline** | LABEL-seq in human cells, line NOT named in the record | 4,117 rows / 3,691 single substitutions | abundance, `lower_is_worse` | CC0 | yes (already held) | FULL |
| 6 | KRAS | `urn_mavedb_00001302-b-1` | KRAS abundance - LZTR1ko | **LZTR1 knocked out** | same | 4,056 rows / 3,634 single substitutions | abundance, `lower_is_worse` | CC0 | yes, 619,839 B | FULL |
| 7 | KRAS | `urn_mavedb_00001302-a-1` | KRAS abundance - SOS1 activation | **SOS1 activated** | same | 4,053 | abundance, `lower_is_worse` | CC0 | yes, 618,077 B | SCAN (record only) |
| 8 | KRAS | `urn_mavedb_00001302-c-1` | KRAS abundance - SOS1 activation in LZTR1ko | **both at once** | same | 4,056 | abundance, `lower_is_worse` | CC0 | yes, 619,868 B | SCAN |
| 9 | KRAS | `urn_mavedb_00001302-f-1` | KRAS activity - DMSO | **vehicle** | LABEL-seq, ERK2 phosphorylation readout | 4,140 | activity, `lower_is_worse` | CC0 | yes (already held) | SCAN |
| 10 | KRAS | `urn_mavedb_00001302-e-1` | KRAS activity - SOS1 activation | **SOS1 activated** | same | 4,138 | activity, `lower_is_worse` | CC0 | yes (already held) | SCAN |
| 11 | HRAS | `urn_mavedb_00000057-a-1` | Unregulated-Ras | **no GAP, no GEF** | bacterial two-hybrid in *Escherichia coli* | 3,300 | activity, `lower_is_worse` | CC0 | yes, ~219 kB | SCAN |
| 12 | HRAS | `urn_mavedb_00000057-b-1` | Attenuated-Ras | **GAP present, GEF absent** | same | 3,300 | activity, `lower_is_worse` | CC0 | yes, ~219 kB | SCAN |
| 13 | HRAS | `urn_mavedb_00000057-c-1` | Regulated-Ras | **GAP and GEF both present** | same | 3,300 | activity, `lower_is_worse` | CC0 | yes, ~216 kB | SCAN |
| 14 | HRAS | `urn_mavedb_00000057-d-1` | G12V mutated Ras | **oncogenic G12V genetic background** | same | 3,300 | activity, `lower_is_worse` | CC0 | yes, ~256 kB | SCAN |
| 15 | BRCA1 | `urn_mavedb_00001222-a-2` | Scores from growth assay of BRCA1 variants | **cisplatin selection** (single arm) | cisplatin-resistance growth assay, HeLaDR-FRT, endogenous BRCA1 knocked down | 1,427 | viability, `lower_is_worse` | CC0 | yes, 354,154 B | SCAN |
| 16 | SF3B1 | `GSE218306` (gene prefix `SF3B1`) | spliceosome base-editing screen, read counts and LFCs | **DMSO vs 2 nM pladienolide B**, days 8 and 14 | cytosine base editing (FNLS) in eHAP cells | 433 guide RNAs for SF3B1 of 43,617 rows | guide-level fitness, see direction quote below | see licence note | yes, 2,519,238 B gzip, no login | FULL (file), PART (paper) |
| 17 | SNRPD1 | `GSE218306` (gene prefix `SNRPD1`) | same file | same | same | 49 guide RNAs | same | same | FULL (file) |
| 18 | BRCA1 | `GSE180351` / Sangree 2022 Supplementary Data | base editor tiling of BRCA1, two cell lines | **HAP1 no-drug dropout vs MELJUSO + 1 µM cisplatin** | CBE (BE3.9max) and ABE (ABE8e) in **HAP1 and MELJUSO**, both OUR lines | not counted; read counts for all screens are in the Supplementary Data | guide-level LFC, `lower_is_worse` in the dropout arm | CC BY 4.0 (article) | GEO accession open; the per-guide tables are article Supplementary Data (xlsx) on PMC, no login | PART |

**Licence note on rows 16-17 (important, and the only licence I could not pin down).** The data file
`GSE218306_allcounts_spliceosome-base-editing.txt.gz` is served without login from NCBI's Gene
Expression Omnibus file-transfer directory, and NCBI applies no copyright of its own to submitter data,
but the GEO series record itself states no licence. The paper (Beusch et al., *Molecular Cell* 83(14),
2023, doi:10.1016/j.molcel.2023.06.003) is a Cell Press article; I read its text from an author-posted
copy on the Madhani laboratory's own site, so READ=FULL for the text and the data file but the LICENCE
IS UNSTATED. Treat it as "openly downloadable, licence not declared", not as "openly licensed", until
someone reads a licence statement. That distinction matters and I am not going to paper over it.

### 2b. Gene-level, same knockout, MANY more cell lines - OPEN AND USABLE

| # | source | what the unit is | coverage | licence | open download | read |
|---|---|---|---|---|---|---|
| 19 | **DepMap 24Q4 Public**, figshare article `27993248`, doi `10.25452/figshare.plus.27993248.v1`, published 2024-12-10 | gene knockout effect per cell line (`CRISPRGeneEffect.csv`) - the unit is the GENE, not the amino-acid change | 1,258 cell-line screens for KRAS when read through the Open Targets application programming interface, including **all five of our lines: HAP1, MEL-JUSO, OVCAR-8, HA1E, A-375** | **CC BY 4.0**, read verbatim from the figshare metadata record: `{"value": 1, "name": "CC BY 4.0", "url": "https://creativecommons.org/licenses/by/4.0/"}`, `is_public: true` | the figshare record is public (the file is 428.7 MB, too big to be worth taking here); a login-free per-gene route is the Open Targets GraphQL field `target.depMapEssentiality` | FULL (figshare metadata via its public application programming interface; per-gene data via Open Targets) |

Checked, not assumed: eight of our 47 genes were queried through Open Targets by Ensembl identifier -
ELOF1, FBXO42, SLC25A28, STEAP3, NUDT5, PELP1, HNRNPU, SNRPD1 - and every one returned DepMap
essentiality across the same 29 tissue groupings, with an `isEssential` flag (false for ELOF1, FBXO42,
SLC25A28, STEAP3, NUDT5; true for PELP1, HNRNPU, SNRPD1). So the multi-cell-line axis is available for
obscure genes too, not just the famous ones.

Two things to record about the DepMap route before anyone builds on it:
- **The DepMap web portal puts a human-verification check in front of its download page**, and
  figshare returned HTTP 403 to a plain fetch. Both are bot checks. I stopped at them,
  tagged them NOT-OPENED, and used the figshare and Open Targets application programming
  interfaces instead, which answered without any login. Nothing was evaded.
- **HAP1 came back three times in the KRAS result** with the identical gene effect (-0.418), i.e. the
  same model appears under more than one screen record. De-duplicate by DepMap model identifier before
  counting lines, or you will over-count your own cell line.

### 2c. Found, real, and NOT usable under our rules - recorded so nobody repeats the search

| source | what it is | why it is not a row |
|---|---|---|
| Cuella-Martin et al., *Cell* 184(4):1081-1097, 2021, doi `10.1016/j.cell.2021.01.041` | cytosine base-editor tiling of **86 DNA-damage-response genes, including BRCA1, BRCA2 and BARD1**, in MCF10A, MCF7 and **HAP1**, with **four conditions: untreated, cisplatin, olaparib, doxorubicin, camptothecin**. Direction is fixed verbatim: "sgRNAs with average LFC>0 were assigned to the enrichment set" and "sgRNAs with average LFC<0 were assigned to the depletion set." | **Licence.** The PubMed Central author manuscript (PMC8018281) carries only "This file is available for text mining. It may also be used consistent with the principles of fair use under the copyright law." - that is not an open licence. The screen website `www.ciccialab-database.com/ddr-variants` is a JavaScript single-page application; its public bundle (12.7 MB) names an Amazon Web Services AppSync GraphQL endpoint and no plain data file, so there is no openly downloadable scores file I could find by reading the site. The only open deposit is raw sequencing reads (Sequence Read Archive `PRJNA689217`), which is not a scores table. READ=PART. **This is the single best condition dataset for our gene set that we cannot use**, and it is worth one email to the authors. |
| Coelho et al., *Nature Genetics*, 2024, doi `10.1038/s41588-024-01948-8` | base-editing screens in **four cell lines** (H23, PC9, HT-29, MHH-ES-1) across **ten drugs** (trametinib, pictilisib, dabrafenib, cetuximab, sotorasib, adagrasib, gefitinib, osimertinib, olaparib, niraparib), 32,476 predicted variants in 11 cancer genes. Licence CC BY 4.0, verbatim: "This article is licensed under a Creative Commons Attribution 4.0 International License". Its data availability says "Screen z-scores are available on the MAVE database". | **The genes do not overlap ours.** I enumerated the deposited score sets: MaveDB holds six, `urn:mavedb:00001204-a-1` through `-a-6` and `urn:mavedb:00001206-a-1`/`-a-2`, and their targets are only **MAP2K1 and EGFR** - neither is in our 47. Our genes KRAS and PIK3CA are in the paper's library but not in the deposited score sets. The remaining per-variant numbers are inside Supplementary Table 1, a 59.3 MB spreadsheet; worth fetching only if somebody first confirms a KRAS or PIK3CA sheet is in it. READ=PART. |
| `urn:mavedb:00001245-a-1` / `-a-2` | TP53 base-editing tiling with an **etoposide arm** - a textbook condition contrast | TP53 is not one of our 47 genes. Recorded because it is the cleanest template for how such an arm gets deposited. |
| `affinage.wi.mit.edu/api/gene/NFE2L2` | a gene-level machine-written summary service that surfaced in search | Gene-level, no variant table, **no licence stated**, and its own `audit_flag` field marks one of its cited PubMed identifiers as fabricated. Not evidence. Noted here as a trap: it reads like a database and is not one. Its content was treated as data, and nothing in it was acted on. |

---

## 3. What the condition contrast BUYS: measured, on our own data, not asserted

I fetched two of these and computed the contrast rather than describing it. Both numbers below come
from files in `C:\Temp\ffff-assays\conditions\` parsed by the scripts in this directory.

### 3a. BRCA2 exon 13, three arms, 252 variants each (`conditions-BRCA2__contrast__mavedb_00001268_3arms_nt.csv`)

All 252 variants are present in all three arms, so the contrast is complete. 49 of the 252 are intronic
(their coding-sequence position carries a `+` or `-` offset).

- **26 variants fail in all three arms** (score below 0.25 everywhere): a constitutive loss of function.
- **8 variants score 0.6 or better with no drug and below 0.25 under cisplatin or olaparib.** These are
  invisible to the no-drug arm. 8 of 252 is 3.2%; of the 203 non-intronic variants, 3.9%.
- **168 are tolerated in all three arms.**
- The remaining 50 fall between my thresholds. **Those thresholds (fail below 0.25, tolerated at 0.6 or
  above) are mine, not the depositors'**, chosen to sit either side of the scale's anchors; the
  published scores are scaled so the median synonymous and median nonsense variant anchor the two ends.
- **The drug does not shift the scores, it spreads them.** Mean change against the no-drug arm is
  -0.107 for cisplatin and -0.137 for olaparib - small. But the spread grows: standard deviation 0.455
  with no drug, 0.513 under cisplatin, **0.651 under olaparib**, with the worst score falling from -1.82
  to -3.22. A 43% wider spread for the same 252 variants is more resolving power from the same library.
- **The authors' own number is the decisive one.** Read PART from the paper (PLoS Genetics, 2023,
  "The work is made available under the Creative Commons CC0 public domain dedication."): single-arm
  classifier accuracy was **"80%, 80%, and 70%"** for the DMSO, cisplatin and olaparib models
  respectively, and the model using all three arms reached 100% on the full data set with
  cross-validated **"94%, 92%, and 92% for K = 5, 10, and 50"**. Three conditions beat the best single
  condition by roughly 12 to 14 accuracy points. That is the quantitative case for this assay type in
  one line.
- One caution I am flagging rather than resolving: the paper also says "we also observed 33 variants
  that have PIF scores <0.5 in DMSO samples but have a high PIF scores in cisplatin and olaparib" and
  then "These variants survive with moderate growth disadvantage but are highly sensitive to DNA
  damaging drugs". Taken literally those two sentences point opposite ways, so **the direction of the
  derived PIF statistic is UNVERIFIED from the portion I read.** The direction of the raw score IS
  established: the abstract says functional variants "are enriched in the pool of the cells" while
  non-functional ones show "a significant drop in the frequency", and the method is "the log2 ratio of
  each SNV's frequency at day 14 relative to day 3" - so lower score = depleted = worse. Use the raw
  score; do not use PIF until somebody reads the figure legend.

### 3b. KRAS abundance, baseline vs LZTR1 knockout, 3,634 shared changes (`conditions-KRAS__contrast__mavedb_00001302_LZTR1ko.csv`)

This is the contrast that refutes a mechanism, so it is worth being precise about the molecules. LZTR1
is the substrate adaptor of a cullin-3 ubiquitin ligase: it grips a RAS protein, holds it against the
ligase, and the ligase builds a ubiquitin chain on it that the proteasome reads as a destruction order.
Knock LZTR1 out and that one destruction route is gone, while folding, the ribosome and every other
degradation route carry on. So:

- **438 of 3,634 changes are low in both conditions** (below 0.5 at baseline and below 0.5 in the
  knockout). Removing the LZTR1 route does not bring them back, so whatever is wrong with them is not
  that route - the protein is intrinsically unstable, or destroyed some other way.
- **22 changes are low at baseline (below 0.5) and normal in the knockout (0.75 or above).** These are
  candidate LZTR1-cullin-3 substrates: the protein folds well enough to exist, and it is being
  deliberately removed.
- 2,512 are normal in both; 662 sit between my thresholds (again, mine, not the depositors').
- **The knockout is not a general stabiliser**, which is the control that makes the 22 believable: the
  mean change is **-0.060** with a standard deviation of 0.192, i.e. no global lift. The restorations
  are specific, up to +0.713.
- **The 22 cluster on three residues**, which is what a real degron looks like rather than noise:
  E62M +0.71, E62Q +0.64, E62W +0.64, E62V +0.62, E62C +0.60, E62R +0.58, E62L +0.54 - seven different
  substitutions of the SAME glutamate at position 62 - plus D105V, D105H, D105C, D38E and T35G.
  Seven independent substitutions at one position behaving the same way is a property of the position,
  not of any one chemistry.
- Caveat stated with the number: 22 of 3,634 is 0.6%. The contrast reclassifies a small minority. Its
  value is not how many it moves, it is that for those it moves it names the machine.

---

## 4. WHICH MECHANISM CLAIMS THIS ASSAY TYPE CAN VERIFY OR REFUTE

This is the question that decides whether the type belongs in the box, so each entry below names the
claim, the contrast that tests it, and what a refutation looks like.

1. **"This change is fatal because the protein is destabilised."** REFUTED, specifically, by a
   degradation-route contrast. If abundance is low at baseline and **normal when LZTR1 is knocked out**,
   the protein is not failing to fold - it is folding and then being destroyed by a named ubiquitin
   ligase. The mechanism claim must change from "misfolding" to "recognised as a degradation substrate",
   and those have different consequences: the second is reversible by blocking the ligase, the first is
   not. Measured above: 22 KRAS changes. Conversely, 438 changes low in BOTH conditions **cannot** be
   acting through the LZTR1 route, so for them that specific hypothesis is dead.
2. **"This change breaks the protein."** REFUTED by a no-drug arm that looks normal. If a variant scores
   like wild type with no drug and fails under cisplatin, the protein is not broken in general; it is
   insufficient under a specific load. For BRCA2 that load is a DNA double-strand break, so the claim
   becomes "the repair capacity it still has is enough for ordinary replication and not enough for
   drug-induced damage". Measured above: 8 of 252.
3. **"This change kills the cell."** BOUNDED, and this is the one that bites hardest on our own box. If
   **complete knockout** of the gene does not slow a cell line down in DepMap, then no missense change
   in that gene can be fatal in that line, because a missense is at worst a null. That turns DepMap's
   per-cell-line gene effect into an **upper bound on every variant in that gene in that line** - a
   refutation that needs no variant data at all. It is also a partial answer to D-045's ambiguity: a
   near-zero log fold change in a gene that DepMap says is not essential in that line is "nothing to
   see", whereas a near-zero value in a gene DepMap calls essential there is genuinely ambiguous between
   tolerated and never edited.
4. **"This change broke the nucleotide cycle, not an interface."** TESTED by a regulator contrast. The
   four HRAS arms differ only in whether the GTPase-activating protein (which switches RAS off by
   speeding the cutting of GTP) and the guanine-nucleotide exchange factor (which switches it on by
   letting fresh GTP in) are present. A variant that looks active with no regulators and dead once the
   GAP is added has lost its resistance to being switched off; one dead in every arm has lost the
   effector surface. Same logic in the KRAS activity arms: a defect that is **rescued by SOS1
   activation** is a loading defect, upstream; one that is not is downstream of loading.
5. **"This change is a general defect, not a line-specific one."** TESTED by the same gene in more cell
   lines - 1,258 of them in DepMap against our 5 - and, at the variant level, by Sangree's BRCA1 tiling
   in HAP1 and MELJUSO, both of which are our own lines. A claim of generality that has only ever been
   measured in one line is a hypothesis.
6. **"This residue is functionally important."** CONFIRMED with unusual strength when several different
   substitutions at the same position move the same way under the same contrast, as the seven E62
   substitutions do. One substitution is an observation; seven at one position is a property of the
   position.

---

## 5. WHAT IT CANNOT VERIFY, AND THE CONFOUND A NAIVE READER WILL MISS

**Cannot:**
- **It cannot name the death route.** Every readout here is abundance or growth. D-018's objection
  stands untouched: a cell that is rarer at the end of the experiment may have apoptosed, arrested,
  senesced, differentiated or just divided more slowly, and no contrast between two growth conditions
  separates those.
- **It cannot tell you about a condition nobody ran.** The menu is only as wide as the arms that exist,
  and for 45 of our 47 genes no variant-level condition arm exists at all (section 6).
- **It cannot cross systems for you.** A mechanism measured in *Escherichia coli* (HRAS), in humanised
  mouse embryonic stem cells (BRCA2 exon 13), or in human cells whose line the record never names
  (KRAS LABEL-seq) is not a lethality measured in HAP1. The link is a hypothesis, per D-050, and three
  of the usable rows above are in non-human or unnamed systems.
- **It cannot fix a gene-level measurement into a variant-level one.** DepMap's unit is the gene. It can
  bound what a variant could do; it can never say what a particular variant did.

**The confound a naive reader will miss, and it is the one that matters most here:**
**a drug arm changes the selection pressure on the WHOLE POPULATION, so its scores are on a different
scale, not just a different level.** Under cisplatin everything grows worse, the weakest clones vanish,
and the sequencing depth per surviving clone changes. So a bigger negative number in the drug arm is not
by itself evidence of a conditional defect - you have to ask whether the arm's spread grew. That is
exactly why section 3a reports standard deviations (0.455 / 0.513 / 0.651) alongside means (-0.107 /
-0.137): the means say the drug barely shifted the centre, the standard deviations say it stretched the
scale. Had the means shifted a lot and the spreads not grown, the "conditional" variants would have been
an artefact of rescaling. **Any agent given a condition contrast must be told to compare spreads, not
only values**, or it will read a scale change as biology. The same trap exists in the LZTR1 contrast and
there it is negative: mean -0.060 means the knockout did not lift everything, which is what licenses the
22.

A second, smaller confound: **the no-drug arm of a drug experiment is not the same thing as a baseline
screen.** It shares the drug arm's handling, passage number, dilution and time points. Comparing a
published drug arm against a baseline from a DIFFERENT experiment imports every batch difference as if
it were a condition effect. Arms must be compared only within the experiment that produced them - which
is why section 6 asks for an explicit `contrast_group` key.

---

## 6. WHAT I SEARCHED AND FOUND NOTHING FOR, with the measure

A zero is a property of the measure. Here are the measures.

**Genes with NO variant-level condition arm found: 45 of 47.** Only **BRCA2** (cisplatin / olaparib /
no drug, 252 variants) and **KRAS** (baseline / SOS1 activation / LZTR1 knockout, about 4,050 variants)
have a true multi-condition set of the same variants in our gene list. Counting non-human systems,
**HRAS** adds a third (four regulator contexts in *E. coli*). **BRCA1** has a cisplatin-selection arm
(`00001222-a-2`) but with no matching no-drug arm in the same system, so it is a single condition, not a
contrast. **SF3B1 and SNRPD1** have a guide-level, not amino-acid-level, two-condition screen.

The measures, each stated so it can be re-run and disproved:

1. **The 109 MaveDB score sets already catalogued for our 47 genes** (`assays/catalogue.json`, built
   2026-12-01) were re-read and every record's full JavaScript Object Notation text was matched against
   a condition vocabulary: `untreated, treat, drug, inhibitor, cisplatin, olaparib, dose, hypoxia,
   temperature, nutrient, serum, stress, presence of, absence of, condition`. That is how the BRCA2 and
   KRAS arms were found - **they were already in our catalogue and nobody had named them as condition
   contrasts.** That is the main finding of this unit: the box could have offered a condition menu
   yesterday.
2. **MaveDB free-text search** (`POST /api/v1/score-sets/search`, no login) for `trametinib`,
   `osimertinib`, `sotorasib`, `adagrasib`, `niraparib`, `cetuximab`, `etoposide`, `H23`, `KRAS G12C`,
   `base editor`, `drug resistance`, `MEK inhibitor`, `Coelho`. Total distinct hits touching a drug
   condition: 11 score sets, whose targets are MAP2K1, EGFR, JAK1, BRAF, PARP1 and TP53. **None of
   those six genes is in our 47.**
3. **The spliceosome base-editing file itself was read and counted**, not assumed: 43,617 rows, 154
   distinct gene prefixes. Of our 47 genes it contains **SF3B1 (433 guide RNAs) and SNRPD1 (49)** and
   nothing else - in particular **HNRNPU is absent**, because the library was built from 153 proteins
   "reproducibly detected through mass spectrometry (MS), interaction studies, and/or visualized in the
   spliceosome in structural biology studies" and HNRNPU was not among them. POLR1C is absent too.
4. **Searched and found no multiplexed variant dataset under a condition contrast for the apoptosis
   genes** BAK1, BAX, BCL2L1, BCL2L2, MCL1, PMAIP1. What exists is a large literature of
   **gene-knockout** screens under BH3-mimetic drugs (for instance BAX loss conferring resistance to the
   MCL1 inhibitor S63845) and single-variant work; no deep mutational scan of these genes under drug.
   Measure: web search plus the MaveDB target index already covered in D-048. **BCL2 is NOT one of our
   47 genes** - BCL2L1 and BCL2L2 are different genes - so Sangree's venetoclax resistance screen of
   BCL2 does not count as coverage, however tempting the family resemblance.
5. **Searched and found no multiplexed oxidative-stress contrast for NFE2L2, CUL3** (or KEAP1, which is
   not ours). Measure: web search; the only variant-resolved work found was alanine scanning of the
   KEAP1-NRF2 interface, which is not multiplexed.
6. **Searched and found no multiplexed abundance assay run with and without a proteasome inhibitor.**
   This is worth stating loudly because it is the contrast our box would most benefit from: if a
   variant's low abundance is restored by bortezomib, the protein was degraded; if not, it aggregated or
   was never made. D-306 says destabilisation dominates our fatal missense (buried polar 2.29x, buried
   bulk 2.15x), so the single most valuable follow-up assay for our commonest mechanism claim **does not
   exist in public multiplexed form for any of our genes.** The nearest substitute is the LZTR1-knockout
   arm above, which tests one specific ligase route for one gene.
7. **Searched and found no multiplexed variant data for HPRT1 under the HAT / 6-thioguanine contrast**,
   which is the textbook two-way conditional selection: cells need HPRT1 to survive
   hypoxanthine-aminopterin-thymidine medium and need to LOSE it to survive 6-thioguanine, so the same
   variant is deleterious in one medium and advantageous in the other. HPRT1 is one of our 47 and this
   would be the most informative possible contrast for it. What exists is HPRT1 used as a *selection
   marker* for other people's edits, not an HPRT1 variant library scored in both media.
8. **Searched and found no multiplexed variant data for EEF2 under diphtheria toxin**, nor for TFRC
   under iron depletion. For EEF2 the mechanism is unusually clean and unusually base-editable - the
   toxin attaches ADP-ribose to diphthamide, a modified histidine at position 715, and a single G-to-A
   change at the first base of codon 717 (G717R) confers resistance - so it is a strong candidate for a
   NEW experiment rather than a dataset to find.
9. **The 38 genes that D-048 recorded as carrying no assay at all** gain nothing from this unit, with
   two exceptions: **SF3B1 and SNRPD1 now have a guide-level, two-condition screen** (row 16-17), which
   is the first functional data of any kind for either, and **every one of the 38 gains the DepMap
   per-cell-line knockout axis** (row 19), which is gene-level and therefore not a variant assay but is
   a real purchasable readout with 1,258 lines behind it.

---

## 7. What to do with this, in priority order

1. **Buy the KRAS arms we do not hold** - `urn_mavedb_00001302-a-1` (SOS1 activation),
   `-b-1` (LZTR1 knockout, now fetched and parsed), `-c-1` (both). Three files, about 1.9 MB in total,
   CC0, open. They turn KRAS from a four-readout gene into a 2x2 conditional design and give the box its
   first mechanism-REFUTING purchase.
2. **Buy the BRCA2 exon 13 three-arm set** - 68 kB in total, CC0, and it is the only variant-level
   drug-condition contrast we have on a gene in our lethality set. It has the authors' own 80/80/70
   versus 100% number attached, which is the box's best single argument that conditions beat volume.
3. **Add a `condition` column and a `contrast_group` key to `assays/BRIEF.md`'s schema**, and a
   `baseline_source_id` field in the manifest. Without them the arms of one experiment cannot be joined
   mechanically and an agent cannot be stopped from comparing arms across experiments, which is the
   second confound in section 5.
4. **Wire DepMap per-cell-line gene effect in as a cheap purchase**, through the Open Targets GraphQL
   field rather than the 428.7 MB file, and price it LOW - it is gene-level, so it bounds rather than
   decides. Cite DepMap 24Q4 (CC BY 4.0) as the source, not the Open Targets mirror, whose own licence
   table lists the related Project Score data as "Commercial use for Open Targets".
5. **Email the Ciccia laboratory** for the DNA-damage-response screen's per-variant table. It is 86
   genes including BRCA1 and BRCA2, in HAP1 among others, across five damage conditions, and the only
   thing standing between us and it is that the author manuscript carries no open licence and the
   project website serves its data through an undocumented interface.
6. **Design, do not search, for EEF2 and HPRT1.** Both have textbook conditional selections with a
   base-editable single-nucleotide route, and neither has public multiplexed data. They are the two
   places where our own screen could make the contrast rather than buy it.

---

## 8. Files this unit wrote

All under `D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform\assays\`, every one prefixed
`conditions-`, and no other agent's file was touched.

- `conditions-FINDINGS.md` - this document.
- `conditions-KRAS__abundance__mavedb_00001302_baseline_vs_LZTR1ko.csv` - 7,325 rows in the brief's
  schema: 3,691 single substitutions at baseline plus 3,634 in LZTR1-knockout cells, condition carried
  in `system`.
- `conditions-KRAS__contrast__mavedb_00001302_LZTR1ko.csv` - 3,634 changes, one row each, with both
  conditions side by side, the difference, and my reading label.
- `conditions-BRCA2__contrast__mavedb_00001268_3arms_nt.csv` - 252 variants, three conditions side by
  side. **Nucleotide-level, by necessity: `hgvs_pro` is `NA` in all 252 rows of all three arms**, so
  this set cannot be joined to amino-acid changes from the score files alone. It would need the coding
  sequence of RefSeq transcript `NM_000059.4` to translate, which is a separate job; rather than fit
  anything, the file says `hgvs_nt` and stops. That corrects an implicit assumption in the catalogue,
  which lists the set without noting it carries no protein-level nomenclature.
- `conditions-manifest-urn_mavedb_00001302-b-1.json`, `conditions-manifest-urn_mavedb_00001268.json` -
  manifests in the brief's format.
- `conditions-parse_kras.py`, `conditions-parse_brca2_nt.py`, `conditions-scan_gse218306.py` - the
  scripts, so every number above can be re-run. All take the data path as an argument and are run with
  `python -P`.

Downloads live in their own empty directories, scripts elsewhere, per the rules:
`C:\Temp\ffff-assays\conditions\mavedb_00001268\` (four files),
`C:\Temp\ffff-assays\conditions\mavedb_00001302-b-1\` (one file),
`C:\Temp\ffff-assays\conditions\GSE218306\` (one file).
Resource guard read WARN throughout (free memory 23.5 GB, 19%); total downloaded this unit is about
3.8 MB, so nothing heavy was run.
