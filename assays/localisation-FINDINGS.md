# Localisation, trafficking and imaging assays: what exists, for which of our 47 genes, and what it can prove

Swarm unit: validation track, assay type "localisation / trafficking / imaging". Searched and written
2026-12-02. Every row below was read from a record I opened; nothing is from memory.

---

## 0. Words spelled out before they are used

Read alone, this file explains its own vocabulary. That is deliberate: an expansion in another report
does not travel with this one.

- **Localisation** — where inside the cell a protein sits: the nucleus, the cytoplasm (the watery
  interior), the plasma membrane (the cell's outer oily skin), the Golgi apparatus (the sorting
  station), the mitochondria (the power plants), and so on. A protein is sent to its compartment by
  short stretches of its own sequence, so a single changed amino acid can send it to the wrong place.
- **Mislocalisation** — the protein is still made, but ends up somewhere other than where the normal
  (wild-type) version goes. It is a *different* failure from being destroyed: the molecule exists, it
  is just in the wrong room.
- **Trafficking** — the transport process itself: budding into a vesicle, moving along, fusing with the
  target membrane. A trafficking assay watches the journey rather than the destination.
- **Wild type (WT)** — the unchanged, reference version of the protein. Every localisation call in this
  file is a *comparison to the wild type measured in the same experiment*, never an absolute.
- **Immunofluorescence (IF)** — you make an antibody (a protein that grips one specific shape) that
  grips a tag attached to your protein, and you chemically bolt a dye molecule to the antibody. Shine
  the right colour of light at the dye, it re-emits a different colour, and a microscope camera records
  where in the cell that light came from. The picture is therefore a map of where your protein is.
- **Epitope tag** — a short peptide (here `3xFLAG-V5`, two standard tag sequences in a row) fused onto
  the protein so one antibody works for every gene. Fusing it to the **C terminus** (the protein's
  tail end) matters enormously; see the confound in section 4.
- **mNeonGreen** — a protein that is itself fluorescent: no antibody needed, you fuse it to your
  protein and the fusion glows green on its own. Used by the MaveDB dataset below.
- **CellProfiler** — free, open-source image-analysis software (Broad Institute) that measures hundreds
  of numbers per cell from a microscope image: how bright, how granular, how spread out, how close to
  the nucleus. A "profile" is that vector of numbers. Comparing a variant's profile to the wild-type
  profile gives a *distance*, which is how the imaging becomes a score.
- **Cell Painting** — a recipe of six dyes that stains the nucleus, nucleoli, endoplasmic reticulum,
  mitochondria, actin cytoskeleton, Golgi and plasma membrane at once, so one image carries many
  compartments. The "Cell Painting Gallery" is the public archive of such images.
- **ORF / ORFeome** — open reading frame: the stretch of DNA coding one protein. An ORFeome collection
  is a library of cloned ORFs, one per gene, ready to be put into cells. `hmORFeome1.1` is the human
  one used below.
- **Transient transfection** — DNA is pushed into cells for a few days without being inserted into the
  chromosome, so the protein is made from many plasmid copies and is typically far more abundant than
  the cell's own. This is the central difference from our own base-editing screens, which change the
  gene in its own place at its own dose.
- **DMS** — deep mutational scanning: make every variant you can, select, and sequence to see which
  survived. **Pooled imaging DMS** replaces the sequencing-based selection with a microscope.
- **MaveDB** — the public Multiplexed Assay of Variant Effect database. A *score set* is one table of
  measurements; its `urn` (e.g. `urn:mavedb:00001237-a-1`) is its permanent identifier.
- **CC0 / CC BY 4.0 / CC BY-NC-ND** — Creative Commons licences. CC0 = public domain, do anything.
  CC BY 4.0 = reuse freely with citation. CC BY-NC-ND = read and redistribute, but **no commercial
  use and no derivatives**, which matters when we reformat someone's table into our schema.
- **LUMIER** — an assay in which one protein is pulled down and a luminescent (light-emitting) enzyme
  fused to a second protein reports whether the second came along. Used in the Cell paper to ask
  whether a mislocalised variant binds chaperones (the cell's folding helpers). It measures *binding
  to a chaperone*, not how much protein is present, which is why section 4 says the stability claim is
  indirect.
- **ClinVar** — the public archive of human genetic variants with clinical interpretations
  (pathogenic, benign, uncertain).

---

## 1. Verdict first

**This assay type belongs in the box, and it is the only one in our catalogue that can REFUTE a
mechanism rather than merely add support to one.** Two datasets exist that are public, openly
licensed, downloadable without a login, and keyed to a named amino-acid change in one of our 47 genes.
Together they add **12 of the 47 genes** and **96 schema rows**, where the box previously held one
localisation score set covering one gene with the amino-acid change unresolved.

| | before this unit | after this unit |
|---|---|---|
| localisation score sets for the 47 genes | 1 (`urn:mavedb:00001237-a-1`), amino-acid change UNRESOLVED | 2, both resolved to `ref_aa / position / alt_aa` |
| genes with a localisation readout | 1 (BRCA1), and the join was flagged unverified | 12: BRCA1 ERBB2 FAS HPRT1 HRAS ICAM1 KRAS NF2 NFE2L2 NRAS PIK3CA SOX10 |
| parsed localisation/abundance rows | 0 | 96 (55 + 42, minus 1 BRCA1 gene double-count across sources) |
| cell lines offering localisation | U2OS | U2OS **and** HeLa |

Two concrete results that are worth the whole unit:

1. **BRCA1 E455K is the single mislocalisation hit among 42 measured BRCA1 changes** in the U2OS
   dataset — and E→K is the *only* charge flip our cytosine base editors can make (established,
   D-015). So the one localisation hit in that dataset is in the substitution class our own screens
   produce. I did **not** verify whether our screen contains BRCA1 E455K; the BRCA1 saturation
   landscape file in the repo (`variantbox/data/public/brca1_landscape_v1/variants.csv`) has no row at
   position 455, because its window excludes that exon. That join is the obvious next step.
2. **The BRCA1 numbering problem flagged in `assays/CATALOGUE.md` is now resolved, and resolved
   rigorously rather than by fitting an offset.** See section 6.

---

## 2. The rows the schema asks for

`direction` is stated for every row with the sentence it was read from. `system` names the actual
experimental system, not the gene. "open GET" means an unauthenticated HTTP GET returned the file for
me today; no login, no paywall, no bot check was met or evaded.

### 2.1 `cpg0026_lacoste_haghighi` — the large HeLa imaging screen. THE MAIN FIND.

| field | value |
|---|---|
| **source_id** | `cpg0026_lacoste_haghighi` (Cell Painting Gallery prefix `cpg0026-lacoste_haghighi-rare-diseases`) |
| **title** | Pervasive mislocalization of pathogenic coding variants underlying human disorders |
| **authors / year** | Lacoste J., Haghighi M., Haider S., Lin Z.-Y., Segal D., Reno C., Qian W.W., Xiong X., Shafqat-Abbasi H., Ryder P., Senft R., Cimini B., Roth F., Calderwood M., Hill D., Vidal M., Yi S., Sahni N., Peng J., Gingras A.-C., Singh S., Carpenter A., Taipale M. — 2024 |
| **doi** | journal `10.1016/j.cell.2024.09.003` (Cell 187(23):6725–6741.e13); preprint `10.1101/2023.09.05.556368` |
| **url (data)** | `s3://cellpainting-gallery/cpg0026-lacoste_haghighi-rare-diseases/broad/` — also over plain HTTPS at `https://cellpainting-gallery.s3.amazonaws.com/cpg0026-lacoste_haghighi-rare-diseases/broad/...` |
| **url (code)** | `https://github.com/carpenter-singh-lab/2024_LacosteHaghighi_Cell_Mislocalization` (BSD-3-Clause) |
| **licence** | **Data: CC0 1.0** (the Cell Painting Gallery's stated licence, "CC0 1.0 Universal, but please do cite the corresponding publication for each dataset"). **Text of the paper: not open** — the journal version is "Copyright © 2024 Elsevier Inc. All rights reserved." (read from the PubMed copyright record) and the bioRxiv preprint is **CC BY-NC-ND** (read from the bioRxiv API `license` field: `cc_by_nc_nd`). See the licence note in section 7. |
| **system** | HeLa cells, transient transfection of a 3xFLAG-V5 **C-terminally** tagged ORF from `hmORFeome1.1`, 96-well format, immunofluorescence, high-content confocal microscopy |
| **cell_line** | HeLa (human cervical adenocarcinoma) — **not one of our five screen lines** |
| **n_variants (whole study)** | "Altogether, our collection includes 3,448 variants across 1,269 unique genes" (verbatim, STAR Methods / Systematic analysis of protein localization). Of these, "Our screen identified 250 (11%) confirmed mislocalized variants out of 2,280 variants that were detected by imaging" (verbatim). The widely quoted **16%** is the fraction of *pathogenic or likely pathogenic* variants, a different denominator from the 11%; both are stated so a reader can see which measure is which. |
| **n_variants (our 47 genes)** | **54 distinct amino-acid changes across 12 genes**, measured in 74 wells, from the full per-well annotation table (6,789 wells, 1,369 distinct gene symbols, all five variant batches) |
| **DIRECTION** | `higher_is_worse` for the mislocalisation hit flag. Established by: "**Variants that had a visually different localization pattern than the reference protein**" were the ones scored as mislocalised (verbatim, section "Widespread mislocalization of pathogenic missense variants"), confirmed by "**Variants that passed the secondary validation round (which used the same analysis parameters)**". So the readout is *difference from the wild-type well*, and more difference is more abnormal. |
| **scores file downloadable without login?** | **Yes.** Two small files carry everything: `workspace/metadata/reprocessed/set1_set2.csv` (1,199,912 bytes, per-well annotation for all five variant batches) and `workspace/metadata/raw/RC4_IF_standardized_annotations_20180813.xlsx` (432,171 bytes, the authors' own hit calls for the PILOT_1 plates). Both fetched today by unauthenticated HTTPS GET. |
| **read method** | **FULL** for both data files (parsed in their entirety). **PART** for the paper: the PubMed Central author manuscript PMC11568917, read in two windows with targeted quotation; I did not read the whole 196,000-character text. **PART** for the GitHub README. **ABSTRACT** for the bioRxiv record. |
| **controls for abundance?** | **No, not in the released per-variant annotation.** See section 4.1. |

The authors' own hit column exists only for the PILOT_1 plates. For our 47 genes it gives:

| gene | change | author `Hit-confirmed` | wild-type location (same plate) | variant location |
|---|---|---|---|---|
| **NF2** | **L535P** | **1 (confirmed mislocalised)** | cytoplasm, foci | cytoplasm, **nucleoplasm**, foci |
| NF2 | N220Y, R418C | 0 | cytoplasm, foci | cytoplasm, foci |
| NF2 | G197C | 0 | cytoplasm, foci | not expressed |
| ICAM1 | K29M, G214R | 0 (flagged in round 1, **not** confirmed) | plasma membrane | plasma membrane / cytoplasm |
| HRAS | E63K, K117R, A146V | 0 | cytoplasm, nucleoplasm | cytoplasm, nucleoplasm |
| HPRT1 | R50G, D193H | 0 | not expressed | nucleus / cytoplasm |
| HPRT1 | G70V, V129D | 0 | not expressed | not expressed |
| FAS | H95P, E256G | 0 | plasma membrane, cytoplasm, Golgi | same |
| FAS | T225P | 0 | plasma membrane, cytoplasm, Golgi | not expressed |
| SOX10 | S135T | 0 | not expressed | nuclear membrane, cytoplasm, nucleus |
| BRCA1 | T1773S | 0 | not expressed | cytoplasm |
| BRCA1 | V11A, Y179C, R1495M | 0 | not expressed | annotation blank / `NA` |

**One confirmed hit in one of our genes: NF2 L535P.** Leucine 535 to proline. Proline is the one amino
acid whose backbone nitrogen carries no hydrogen to donate, and whose ring pins the backbone angle, so
a proline dropped into the middle of an alpha-helix cannot make the i→i+4 hydrogen bond that holds the
helix together and the helix breaks there. NF2's protein, merlin, works as a membrane-attached scaffold
in the cytoplasm; break its C-terminal helical region and it gains a nucleoplasmic pool it should not
have. That is a mechanism statement with a measured consequence — exactly the shape task 3 asks for
(D-018). Note also that proline is **never introduced by our base editors** (0 of 19,578 rows), so
NF2 L535P can only ever be a mechanism *illustration* in this box, never a joined case.

### 2.2 `urn_mavedb_00001237-a-1` — VarChAMP imaging in U2OS. ALREADY CATALOGUED; NOW RESOLVED.

| field | value |
|---|---|
| **source_id** | `urn_mavedb_00001237-a-1` |
| **title** | VarChAMP_Imaging_Localization_May_2025 |
| **url** | `https://mavedb.org/score-sets/urn:mavedb:00001237-a-1`; scores at `https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00001237-a-1/scores` |
| **licence** | **CC0** (from the MaveDB record's `license` field) |
| **system** | U2OS (human osteosarcoma) cells, mNeonGreen-tagged variant expressed from a lentiviral construct, fluorescence microscopy, CellProfiler profile of the **protein channel** |
| **cell_line** | U2OS — **not one of our five screen lines** |
| **n_variants** | 430 rows total, 28 declared target genes; **42 of those rows are BRCA1**, and BRCA1 is the only one of our 47 genes with rows (KRAS and NF2 are declared targets and have **zero** rows — confirmed again today by parsing the whole file) |
| **DIRECTION** | `higher_is_worse`. Established by the score column being a mislocalisation **distance** accompanied by a boolean `Mislocalization_hit`, and by the experiment abstract: "**This study measured protein subcellular localization and abundance, and cell morphological changes using fluorescence microscopy.**" The one row with `Mislocalization_hit = True` carries score 0.967, the highest BRCA1 score in the file; the 41 `False` rows run 0.505–0.825. Higher score, abnormal. |
| **scores file downloadable without login?** | **Yes**, 33,217 bytes, `text/csv`, unauthenticated GET |
| **read method** | **FULL** (scores file and score-set record both parsed in full) |
| **controls for abundance?** | **Partly, and only in principle**: the companion abstract says abundance was measured in the same experiment, but the *released* score set carries one number per variant, with no abundance column. The sibling set `urn_mavedb_00001237-a-2` carries cell-morphology features from the DNA, actin/Golgi/plasma-membrane and mitochondria channels — also not abundance. |
| **what changed today** | The catalogue recorded "hgvs_pro is 'NA' on every row … so the amino-acid change must come from the mapped variants endpoint or from translating against the stated transcript — an unverified join otherwise." That is now **verified**, not fitted: see section 6. All 42 BRCA1 rows are missense, positions 1–671, zero reference-base mismatches. |

**The hit: BRCA1 E455K** (`BRCA1:n.1363G>A`, score 0.967, `Mislocalization_hit = True`). Of the 42
BRCA1 changes, **4 are glutamate-to-lysine (E→K)** — E116K, E143K, E455K, E631K — which is the only
charge flip our cytosine base editors produce (D-015), and the single hit is one of those four. With
1 hit in 4 E→K changes against 0 hits in the other 38, the measure is **1/4 versus 0/38**; on a
two-sided Fisher exact test that is p ≈ 0.09, so it is **not** evidence of enrichment and must not be
reported as such. It is stated only because it tells us the base-editor-reachable subset is not empty
here: four of the changes in this dataset are of a kind our screens can actually make.

### 2.3 Datasets found, openly licensed, and covering NONE of our 47 genes

These are recorded because the method matters even when the gene list does not.

| source | title / id | licence | system | n variants | genes | direction | our 47? |
|---|---|---|---|---|---|---|---|
| **VIS-seq** (Pendyala et al. 2025) | Image-based, pooled phenotyping reveals multidimensional, disease-specific variant effects; bioRxiv `10.1101/2025.07.03.663081`, PMC12236469; portal `https://visseq.gs.washington.edu/` | **CC BY 4.0** (quoted on the PMC page: "This work is licensed under a Creative Commons Attribution 4.0 International License") | U2OS *LMNA*-knockout; WTC11-derived induced pluripotent stem cells and iPS-derived neurons for *PTEN*; pooled library genotyped by in-situ sequencing of RNA barcodes | ~1,767 *LMNA* + 1,228 *PTEN* ≈ 3,000 | **LMNA, PTEN only** | morphological impact score and per-variant AUROC, both `higher_is_worse`; PTEN mislocalisation score `higher_is_worse` ("higher indicates more nuclear PTEN") | **0 of 47** |
| **OpenCell** (Cho et al., Science 2022) | `10.1126/science.abi6983`; `s3://czb-opencell`, docs `opencell.czbiohub.org/download` | CC BY-SA 4.0 per the AWS Open Data registry entry (**read: SUMMARY** — I did not open the licence file itself) | HEK293T, CRISPR endogenous split-mNeonGreen tagging, confocal | 1,310 proteins imaged of 1,757 targeted | **wild type only, no variants** | n/a | **0 variant rows** |
| **Human Protein Atlas**, subcellular section | `proteinatlas.org`, "Protein location data across 13658 genes" | **CC BY 4.0** — quoted from the licence page: "The Human Protein Atlas is licensed under the Creative Commons Attribution 4.0 International License" (**read: PART**) | human cell lines, antibody immunofluorescence | 13,658 genes | **wild type only, no variants** | n/a | **0 variant rows** |

OpenCell and the Human Protein Atlas carry no variants at all, so they are **not** purchasable
experiments. They are the **reference map** the box needs anyway: "mislocalised" is meaningless without
knowing where the protein normally lives, and for the 35 genes with no variant imaging, the wild-type
location is still the thing that tells an agent *which* compartment a targeting-signal change would
break. Both cover essentially all 47 genes at the wild-type level.

---

## 3. The question that decides whether this assay type belongs in the box: WHICH MECHANISM CLAIMS CAN IT VERIFY OR REFUTE?

The box's weakness (D-043) is that one experiment buys one number, so the agent's only decision is
*which change to look at*. A localisation purchase is different in kind, because an image of a protein
in its normal compartment is **positive evidence against** several mechanisms at once. Here is the list,
stated as the task demanded — specifically, and with the refutation direction named.

**R1. REFUTES "the protein is degraded / grossly misfolded" (destabilisation).**
If the variant protein is visible, at wild-type brightness, in the wild-type compartment, then the
molecule is being made, folded well enough to pass the cell's quality control, and delivered. A
destabilisation claim then has to explain why a protein that is present and correctly delivered is
nonetheless "destabilised". This is the strongest thing in the box, because **destabilisation is the
mechanism our own features say dominates** — buried polar 2.29x and buried bulk 2.15x enrichment among
fatal missense, against a protein–protein interface at 1.15x, on 14,059 rows (D-306). A readout that
can say "not this one" against the prior-favoured mechanism is worth more per experiment than one that
can only say "yes, consistent".
*Worked case:* HRAS E63K, K117R and A146V all show the wild-type pattern (cytoplasm + nucleoplasm) with
no hit. Whatever those changes do, they do not do it by the protein vanishing.

**R2. REFUTES "this change breaks the interface with partner X" — or rescues that claim from a false positive.**
Two proteins can only touch if they are in the same compartment. If a variant never reaches the plasma
membrane, a binding assay that reports lost binding to a membrane partner has measured a *consequence
of mislocalisation*, not a broken interface. So localisation **re-interprets** a binding result that the
box already holds. This is the single most useful pairing available: the box holds binding to named
partners for KRAS (RAF1, SOS1, RALGDS, PIK3CG, LZTR1) and BRCA1 (BARD1). A KRAS variant that is
cytosolic rather than at the membrane cannot be said to have lost the RAF1 *interface*; the RAS–RAF
interaction happens at the membrane, because RAF1 is recruited there by RAS. Conversely, a variant with
wild-type membrane localisation **and** lost RAF1 binding has a genuinely broken interface, and the
localisation purchase is what licenses that word.
*Worked case:* KRAS E62K is the one change in the Cancer_Mutations batch whose annotated location
differs from its wild-type well — wild type "cytosol, plasma membrane", E62K "cytosol, nucleoplasm",
i.e. the membrane pool is gone. That is a mislocalisation hypothesis for a switch-II residue, and it is
testable against the KRAS binding data the box already holds. **This is my derived call, not the
authors' — the Cancer_Mutations batch has no author hit column.** Flagged as such in the parsed file.

**R3. VERIFIES OR REFUTES a named targeting-signal mechanism, with a predicted compartment.**
This is the only mechanism class in the whole project where an agent can make a *falsifiable,
directional prediction before seeing the data*: "this residue is in a targeting signal, therefore the
protein will be found in compartment B instead of compartment A." Localisation imaging answers yes or
no. The signals and the compartments they name:
- a **nuclear localisation signal**, a short run of positively charged lysines and arginines that the
  importin proteins grip — break it and the protein stays cytoplasmic (relevant to our FOXA2, PAX8,
  SOX10, NFE2L2, YAP1, MED12, HNRNPU);
- a **CAAX box** at the extreme C terminus — a cysteine whose sulphur gets a greasy 15-carbon farnesyl
  group bolted on, which is what glues RAS to the membrane; break it and RAS is cytosolic (HRAS, KRAS,
  NRAS);
- a **peroxisomal targeting signal** (PTS1, the three residues -Ser-Lys-Leu at the C terminus, gripped
  by the receptor PEX5) — break the import machinery and matrix enzymes stay in the cytosol as a
  diffuse haze instead of bright dots (PEX6, PEX10);
- a **mitochondrial targeting sequence**, a positively charged amphipathic helix at the N terminus
  (SLC25A28);
- an **endocytosis motif**, e.g. the YTRF tyrosine motif in the transferrin receptor's cytoplasmic
  tail, which the adaptor AP-2 grips to pull the receptor into a vesicle — break it and the receptor
  piles up at the cell surface instead of cycling (TFRC, and our existing case study
  `tfrc-y20h-endocytosis-motif-immunodeficiency`).
**None of these five genes has variant imaging data** (section 5), so R3 is currently a *capability* of
the assay type rather than a stock of purchasable rows. That is itself the finding: the assay type the
box most needs is the one with the thinnest coverage.

**R4. REFUTES a mislocalisation claim outright.**
If an agent answers "this change kills the cell by mislocalisation", a wild-type image kills the answer.
Of the 21 author-called rows in our genes, 20 are `Hit-confirmed = 0`. A readout that returns "no" 95%
of the time is a *discriminating* readout: buying it is a real risk, which is exactly what makes
spending the budget a decision rather than a formality.

**R5. Separates "mislocalised" from "not made at all" — but only with the abundance channel beside it.**
This is R1's converse and it is where the confound lives, so it is in section 4, not here.

**What this means for the box's menu.** Localisation should be priced as a *second, different* purchase
that an agent buys after a destabilisation hypothesis, not instead of one: abundance tells you whether
the protein is there, localisation tells you whether it is in the right place, and only the pair
distinguishes the two commonest mechanisms. The ordering from D-044 extends naturally:
abundance → **localisation** → activity → binding to a named partner, cheap to expensive, early to
late in the causal chain. An agent that buys localisation *before* abundance has made a sequencing
error that is visible in its spending pattern, which is the kind of gradeable reasoning D-044 wants.

---

## 4. What it CANNOT verify, and the confounds a naive reader would miss

### 4.1 The headline confound: this assay type does NOT control for abundance, and the famous finding depends on that

The Cell paper's own summary line is "Mislocalization is primarily driven by effects on protein
stability and membrane insertion rather than disruptions of trafficking signals or specific
interactions". Read that carefully against what was actually measured. The evidence offered for the
stability half is **chaperone binding measured by LUMIER** — "These results establish that protein
instability, more so than loss of specific PPIs, is a major factor driving protein mislocalization" —
and chaperone binding is a *proxy* for being unfolded, not a measurement of how much protein is left.
I found no proteasome-inhibitor experiment, no half-life measurement, and no screen-wide
abundance-versus-mislocalisation regression in the sections I read. **So the dataset establishes that
variants mislocalise; the claim that they mislocalise *because* they are unstable rests on an indirect
measure.**

Consequence for us, stated plainly: **a mislocalisation hit from this dataset does not by itself
distinguish mislocalisation from destabilisation.** An unstable protein gets grabbed by chaperones and
diverted to degradation machinery, and the diversion itself *looks like* a change of compartment. To
separate them you need the amount and the place from the same cells. In this dataset the amount is only
available as a crude three-way annotation (`Metadata_Efficiency`: very low / low / med / high) or as
the underlying CellProfiler intensity features in `workspace/population_profiles/`, which are per-well
numbers we would have to compute with ourselves — the authors did not release a per-variant abundance
score. **If the box sells a localisation experiment, it must sell the abundance of the same variant in
the same well alongside it, or the purchase cannot do job R1.**

The model to copy is **VIS-seq**, which reports, for the same cells, a PTEN abundance feature
(mEGFP-PTEN intensity) *and* a mislocalisation score (nuclear PTEN). That is the design that makes
"abundance normal, location abnormal" a measurement rather than an inference.

### 4.2 "Not expressed" is NOT evidence of instability. The paper says so.

Verbatim: "**Upon further investigation, over 90% of non-expressed clones were caused by technical
reasons.**" So a well with no signal is, nine times in ten, a cloning or transfection failure, not a
destroyed protein.

This is the **exact structural twin of D-045**, and the box should say so in the same words: a near-zero
log fold change is ambiguous between "tolerated" and "never edited"; a "not expressed" imaging well is
ambiguous between "degraded" and "never transfected". In both cases the informative signal is one-sided:
a *strong* abnormal reading informs, a *blank* reading does not. Thirteen of our 54 changes are blanks
of exactly this kind — ERBB2 R897Q, T182I, V842I; HRAS G12D; KRAS G12S, G12V; NFE2L2 G31A, G31R, G31V,
N160S, T80K; PIK3CA D1045V, H1047Y. They are written to the parsed file as `abundance` rows with
`value = 0` and the unit `detected_by_immunofluorescence_0_or_1`, **not** as localisation rows, and they
must never be read as "destabilised".

That KRAS G12V and HRAS G12D — two of the best-studied oncogenic variants in biology, proteins known to
be abundantly present in tumours — come back "not expressed" is the cleanest possible demonstration
that the blank is a technical artefact and not biology.

### 4.3 The confound a naive reader would miss: a C-terminal tag can destroy a C-terminal targeting signal

The paper's own limitation sentence: "variant localization was largely characterized in a single cell
line (HeLa) with a single **C-terminal** epitope tag".

Why that is not a minor caveat, in molecular terms. Several of the strongest targeting signals in the
cell are *at the C terminus and work only when the C terminus is free*: the CAAX box of RAS proteins,
where a farnesyl group is attached to the cysteine four residues from the end and the last three
residues are then cut off; the peroxisomal PTS1 tripeptide; the ER-retrieval KDEL signal; a GPI anchor
attachment site. Fusing 3xFLAG-V5 onto the tail of such a protein puts ~30 extra residues past the
signal, and the enzyme that modifies it can no longer reach it. **The protein can then be cytosolic for
reasons that have nothing to do with the variant.**

Three of our twelve covered genes — HRAS, KRAS, NRAS — are CAAX proteins. So the three RAS genes are
precisely the ones whose localisation calls in this dataset are least trustworthy. The data itself shows
the instability: HRAS wild type is annotated "cytoplasm, nucleoplasm" in the PILOT_1 batch (no plasma
membrane at all), but "cytoplasm, nucleoplasm, plasma membrane" in the Replicates batch. The same
wild-type protein, two batches, two answers about whether it reaches the membrane. A naive reader
comparing a RAS variant to the PILOT_1 wild type would conclude that wild-type RAS is not at the
membrane, which is false biology and a tag-and-batch artefact.

### 4.4 Every call is relative to the wild-type well, so a failed wild-type well voids the whole gene

For **BRCA1, HPRT1 and SOX10** in PILOT_1, and for **PIK3CA and NFE2L2** in the Cancer_Mutations batch,
the *wild-type* well reads "not expressed". There is then nothing to compare a variant against. For
SOX10 this produces an absurdity if read naively: wild-type SOX10 "not expressed", variant S135T
"nuclear membrane, cytoplasm, nucleus" — the variant looks like the only thing that localises. Four
BRCA1 wells have a blank or `NA` annotation entirely. My parser drops all of these and says so; they
are counted in the "dropped" list, not quietly omitted.

### 4.5 Things this assay type is simply silent about

- **Catalytic activity.** A protein can be in exactly the right compartment and catalytically dead.
  HPRT1 R50G sits in the nucleus and cytoplasm like the reference, and that says nothing about whether
  it can still transfer a phosphoribosyl group onto hypoxanthine.
- **Binding affinity within the correct compartment.** R2 cuts both ways: localisation can refute an
  interface claim, but a normal location cannot confirm one.
- **Splicing, dosage, and anything happening to the RNA.** A transfected ORF has no introns.
- **Quantitative abundance**, as in 4.1.
- **Which death route the cell then takes.** D-018's central problem is untouched: mislocalisation is a
  proximate molecular defect, not a mode of death.

### 4.6 System mismatch, which the project's own rule already governs

Our lethality is measured in HAP1, MELJUSO, OVCAR8, HA1E and A375. These localisation data are in HeLa
(cpg0026) and U2OS (MaveDB), from **transiently over-expressed, tagged** protein, not from the
endogenous gene edited in place. By D-050's rule, extended from cell lines (D-016) to systems: a
mislocalisation measured in over-expressed tagged protein in HeLa and a depletion measured in base-edited
HAP1 are two systems, and the link between them is **a hypothesis about mechanism, not ground truth for
it**. That sentence must travel with every one of these 96 rows.

---

## 5. What I searched for and found NOTHING for — with the measure, not the conclusion

Two independent measures were used, because "one metric's zero is not an absence".

**Measure 1 — direct parse of the complete per-well annotation table** (`set1_set2.csv`, 6,789 wells,
1,369 distinct gene symbols, covering all five variant batches: PILOT_1_maxproj 4,197 wells,
Maxproj_Replicates_Original_Screen 1,530, Maxproj_Cancer_Mutations_Screen 572, Maxproj_Kinase_Plates
278, Maxproj_Common_Variants 212). This is the whole screen, not a sample, so a gene absent from it was
not screened.

**35 of our 47 genes have no well in the largest variant-localisation screen that exists:**
ARNT, BAK1, BAX, BCL2L1, BCL2L2, BRCA2, CD33, CD81, CUL3, EEF2, ELOF1, FBXO42, FOXA2, HNRNPU, KPNB1,
MCL1, MED12, NF1, NUDT5, PAX8, PELP1, PEX10, PEX6, PMAIP1, POLR1C, PSMA6, RNH1, RPS20, SF3B1,
SLC25A28, SNRPD1, STEAP3, TFRC, TNFSF10, YAP1.

**Measure 2 — targeted literature search per mechanism class.** Searched, and the result:

| what I searched for | result | read |
|---|---|---|
| PEX6 / PEX10 missense panel scored by peroxisomal import microscopy (complementation, anti-catalase or anti-SKL staining, eGFP-SKL) | **No multiplexed variant panel found.** Only single-patient case reports, one of which states its complementation result with "data not shown". The method exists and is standard; a *dataset* keyed to many variants does not. | SUMMARY (search results); case reports NOT-OPENED |
| YAP1 missense variants scored by nuclear-to-cytoplasmic ratio imaging | **No variant-level screen found.** The YAP1 imaging literature measures wild-type shuttling dynamics (nuclear exodus and re-entry, Src/actomyosin control of export), not variants. YAP1 is also absent from cpg0026. | SUMMARY |
| TFRC internalisation / BAX mitochondrial translocation / KPNB1 nuclear-import variants, imaging, multi-variant | **Nothing imaging-based and multiplexed.** The one TFRC variant result found is a cycloheximide-chase western blot in HEK293T measuring protein *instability* — an abundance assay, not an imaging assay. All three genes are absent from cpg0026. | SUMMARY |
| MaveDB, every score set naming any of the 47 genes, readout `localisation` | **Exactly one study**, `urn:mavedb:00001237-a-1/-a-2`, already in `assays/CATALOGUE.md`. No second localisation deposit exists for these genes. (Re-confirmed: KRAS and NF2 are declared targets of that study with **zero rows** in the file.) | FULL for the file; the catalogue's own API sweep of 2026-12-01 for the rest |
| pooled imaging deep mutational scanning (the method that could generate what we lack) | **VIS-seq exists and is CC BY 4.0, but covers LMNA and PTEN only — 0 of our 47 genes.** | PART (PMC12236469) |
| Human Protein Atlas variant-level imaging | **None.** The HPA subcellular resource is wild-type protein location across 13,658 genes; it has no variant arm. | PART (download and licence pages) |
| OpenCell variant-level imaging | **None.** 1,310 endogenously tagged wild-type proteins; no variants. | SUMMARY (AWS registry + search) |

**One source was not opened, and it is named here rather than left out:** the paper's data-availability
statement points to a Spring Science workspace, `app.springscience.com/workspace/utoronto`, for the
imaging data. I did not open it, so I do not know whether it needs an account; the Cell Painting Gallery
route made it unnecessary. Tag: **NOT-OPENED**.

---

## 6. The BRCA1 numbering: verified, not fitted

`assays/CATALOGUE.md` flags `urn:mavedb:00001237-a-1` as unusable without an unverified join, because
`hgvs_pro` is `NA` on all 430 rows and the variants are written as gene-prefixed nucleotide HGVS
(`BRCA1:n.1363G>A`). Here is how that was closed without fitting an offset, which the project's rules
forbid as circular.

1. The score-set record carries **its own target sequence** for each of its 28 genes. BRCA1's is
   **2,097 nucleotides of DNA**, declared *Homo sapiens*. 2,097 / 3 = **699 codons exactly**, no
   remainder — so the sequence is a clean coding region, not an arbitrary window.
2. It begins `ATGGATTTATCTGCTCTTCGC...`. Translating from base 1 gives
   **`MDLSALRVEEVQNVINAMQK`**, which is BRCA1 residues 1–20 of the canonical UniProt sequence P38398.
   So `n.1` is the first base of the start codon and codon *k* spans bases 3k−2 … 3k. No offset was
   chosen; it was read off the sequence.
3. Independent check, and this is the part that makes it a verification rather than an assumption: for
   **all 42 BRCA1 rows**, the reference base named in the HGVS string matches the base at that position
   in the deposit's own sequence. **Zero mismatches out of 42.** A wrong frame or a wrong offset would
   have produced mismatches almost immediately.
4. Canonical P38398 and the isoform **P38398-7** that our screen numbers BRCA1 against are identical
   over residues 1–1452 (established, D-050). The 42 rows span positions **1–671**, entirely inside
   that identical stretch. **So these positions carry the same number in our screen and in this
   dataset, and no mapping is required.**
5. After translation: 42 of 42 rows are **missense** — no synonymous changes, no nonsense changes, so
   nothing had to be discarded.

Numbering status of the other genes, stated honestly because the source does not state it:

- **cpg0026 gives no transcript or isoform for any gene.** The variants come from `hmORFeome1.1`
  clones, and the file carries only a symbol and a change like `NF2 L535P`.
- **Confirmed by hotspot concordance** (an external check, not a fitted offset): KRAS G12A/C/D/S/V,
  A59G, D33E, E62K; HRAS G12A/C/D, Q61K/L/R, A59T, A146V, K117R; NRAS G12A/C, Q61H/K/L/R, Y64D;
  ERBB2 V842I, R897Q; PIK3CA H1047Y, D1045V; NFE2L2 G31A/R/V, T80K, N160S. Every one of these is the
  canonical, literature-standard position for that hotspot in that gene, so those genes' positions
  follow canonical UniProt numbering.
- **UNVERIFIED** for FAS, ICAM1, HPRT1, NF2, SOX10 and BRCA1 in cpg0026: the changes are plausible
  published disease variants (HPRT1 R50G, V129D, G70V, D193H; NF2 L535P) but I did not translate a
  supplied sequence as I did for the MaveDB set, and no sequence is supplied. The parsed file leaves
  `uniprot` empty for all cpg0026 rows for exactly this reason, and BRCA1 rows from cpg0026 are the
  riskiest of all, because BRCA1 T1773S and R1495M lie **beyond residue 1452**, where canonical P38398
  and our P38398-7 stop being identical. Those two must not be joined to our screen without resolving
  the isoform first.

---

## 7. Licence note, stated because it constrains reuse rather than reading

- The **data** for both usable datasets are cleanly reusable: **CC0** for the Cell Painting Gallery
  (cpg0026) and **CC0** for the MaveDB score set. Those are the files we parsed, and CC0 permits
  reformatting into our schema without condition beyond citing the paper.
- The **paper text** for cpg0026 is not open: Elsevier all-rights-reserved for the journal version, and
  **CC BY-NC-ND** for the bioRxiv preprint. CC BY-NC-ND forbids derivatives of *that text*. Everything
  quoted in this file is short, attributed, verbatim quotation for verification, which is the ordinary
  scholarly use; nothing of the text is reproduced in bulk and no adaptation of it is distributed. The
  numbers and measurements we reuse come from the CC0 data files, not from the copyrighted text.
- No login, paywall or bot check was met on any route used. The one login-capable route
  (`app.springscience.com`) was not entered.

---

## 8. Files written

In `assays/` (every file prefixed `localisation-` as instructed; nothing in `assays/manifest/` was
touched, because those files belong to other units):

- `assays/localisation-FINDINGS.md` — this file.
- `assays/localisation-cpg0026-panel-rows.csv` — 55 rows in the `assays/BRIEF.md` schema, 54 distinct
  amino-acid changes, 12 genes. Three readout labels, kept separate on purpose:
  `localisation` (21 rows, the **authors' own** confirmed hit call, PILOT_1 plates only);
  `other:loc_vs_wt_derived` (21 rows, **our** comparison of the annotated location set against the
  wild-type well of the same batch — a stand-in where no author call exists, labelled so it can never
  be mistaken for theirs); `abundance` (13 rows, the "not expressed" wells, value 0, which per section
  4.2 are **not** evidence of instability).
- `assays/localisation-mavedb-00001237-a-1-BRCA1.csv` — 42 rows, BRCA1, `localisation`, U2OS, with
  `uniprot = P38398-7` because the numbering is verified over this window.
- `assays/localisation-manifest-cpg0026.json` and
  `assays/localisation-manifest-urn_mavedb_00001237-a-1.json` — manifest entries in the brief's shape.
  The second is a corrected copy of the stub at `assays/manifest/urn_mavedb_00001237-a-1.json`, which I
  deliberately left unedited; its "unverified join" caveat is resolved by section 6 and whoever owns
  that file should fold this in.

Downloads (own empty folder, scripts kept elsewhere, paths passed as arguments, `python -P`), in
`C:\Temp\ffff-assays\localisation\`:
`set1_set2.csv` (1,199,912 B), `RC4_IF_standardized_annotations_20180813.xlsx` (432,171 B),
`mavedb_00001237-a-1_scores.csv` (33,217 B), `mavedb_00001237-a-1_record.json` (75,416 B),
`brca1_target_seq.txt`, `parsed_cpg0026_panel.csv`, `parsed_mavedb_00001237-a-1_BRCA1.csv`.
Nothing over 1.2 MB was downloaded; the 460 MB harmonised metadata draft and the terabytes of images
were deliberately left on the server.

One further thing seen on the server and worth a design decision, not acted on: under
`workspace/results/feature_interpretability_and_subpopulation_analysis/WT-MT-same-plates-p/` there is a
folder **per wild-type/variant pair** containing exemplar cell images and feature-importance plots —
e.g. `WT-MUT-KRAS_G12C/Cancer_Mutants_6/cluster0_examplar.png` (600,483 B) exists. `WT-MUT-NF2_L535P`
and `WT-MUT-ICAM1_G214R` do **not** (that analysis covers a subset). So for some variants the box could
sell **the picture itself** as an experiment, not only a number — which is the most direct answer there
is to D-043's complaint that the budget buys more of one thing.

---

## 9. Standing-rule note

Nothing in any page, record, README or downloaded file addressed itself to an AI agent, asked for a
credential or key, or tried to direct this work. All downloaded files were treated as data.
