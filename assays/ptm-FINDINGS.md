# Post-translational modification assays: can they earn a place in the BroadBox menu?

Agent: validation-track swarm, assay type "post-translational modification", 2026-12-02.
Files written: `assays/ptm-FINDINGS.md` (this), `assays/ptm-sites-uniprot.csv`,
`assays/ptm-ablating-changes-schemashape.csv`.
Download kept in its own empty folder: `C:\Temp\ffff-assays\ptm\uniprot_ptm_47genes.tsv` (47 kB).

---

## 0. Every abbreviation and term, spelled out before it is used

A document is read alone, so nothing here is assumed from an earlier report.

- **PTM, post-translational modification.** After a ribosome has finished building a protein, enzymes
  bolt small chemical groups onto particular side chains. The common ones here:
  - **Phosphorylation**: a kinase transfers the terminal phosphate group of ATP (adenosine
    triphosphate, the cell's energy currency) onto the **hydroxyl group** (an -OH) of a serine,
    threonine or tyrosine. A phosphate carries two negative charges, so the side chain goes from
    neutral and small to bulky and strongly negative. That is why phosphorylation changes behaviour:
    the new negative charge either repels a nearby acidic surface or is gripped by a partner protein
    built to read it.
  - **Ubiquitination**: an enzyme cascade attaches ubiquitin, a 76-amino-acid protein, through an
    **isopeptide bond** between ubiquitin's C-terminal glycine and the **epsilon-amino group** (the
    -NH2 at the far end of the side chain) of a **lysine**. A chain of four or more ubiquitins is the
    tag the **proteasome** (the cell's protein shredder) reads as "destroy this".
  - **SUMOylation**: the same chemistry with SUMO (Small Ubiquitin-like MOdifier) instead of
    ubiquitin, again onto a lysine, and usually changing where a protein goes rather than destroying it.
  - **Acetylation**: an acetyl group (CH3-CO-) is placed on a lysine's epsilon-amino group. The amino
    group is normally positively charged; acetylation neutralises it, so the protein loses a positive
    charge at that spot.
  - **Methylation**: one, two or three methyl groups (CH3-) added to a lysine or an arginine. Charge is
    kept but bulk and hydrophobicity rise, which changes which reader proteins can dock.
  - **Glycosylation**: a sugar tree is attached, either to the amide nitrogen of an **asparagine**
    (**N-linked**) or to the hydroxyl of a serine or threonine (**O-linked**). N-linked glycosylation
    happens only inside a three-residue pattern called a **sequon**, written **N-X-S/T**: an
    asparagine, then any residue except proline, then a serine or a threonine. The enzyme
    oligosaccharyltransferase reads all three.
  - **Lipidation** (palmitoylation, farnesylation): a fatty acid or isoprenoid chain is attached,
    usually to a cysteine's **thiol** (-SH), which glues the protein to a membrane.
- **Degron.** A short stretch of sequence that acts as a destruction address: a ubiquitin ligase binds
  it and tags the protein for the proteasome. Many degrons must be phosphorylated first (a
  **phosphodegron**), so the cell can switch a protein's lifetime on and off.
- **CBE, cytosine base editor.** The editing tool our screens use. A disabled Cas9 protein is steered
  by a guide RNA to one spot in the genome, where it opens a short single-stranded bubble of DNA; a
  fused **cytidine deaminase** enzyme chemically converts a **cytosine (C)** in that bubble to uracil,
  which DNA replication then reads as **thymine (T)**. So the only chemistry available is C-to-T on
  whichever strand the enzyme sits on. Because the two DNA strands are complementary, a C-to-T edit on
  the template strand appears as **G-to-A** on the coding strand. No other base change is possible.
- **LFC, log fold change.** Our screen's readout: how much a guide RNA's barcode became rarer
  (negative) or commoner (positive) in the cell population over the experiment. Strongly negative
  means cells carrying that edit were lost, i.e. the change hurt them.
- **MOD_RES / CARBOHYD / CROSSLNK / LIPID.** UniProt's four feature keys for, in order, a modified
  residue, a glycosylation site, an isopeptide cross-link (ubiquitin or SUMO) and a lipid attachment.
- **RSA, relative solvent accessibility.** How much of a residue's surface is exposed to water, scaled
  0 (completely buried inside the fold) to 1 (fully exposed). Buried positions are where adding bulk
  breaks the fold.
- **plDDT, predicted local distance difference test.** AlphaFold's own confidence in a residue's
  predicted position, 0 to 100. Values below about 50 mean the model has no confident structure there,
  which in practice means the region is **intrinsically disordered**: a floppy tail with no fixed shape.
- **CC BY 4.0 / CC BY-NC-SA.** Creative Commons licences. "BY" = you must credit the source. "NC" =
  **non-commercial use only**. "SA" = share-alike, derivatives must carry the same licence. CC BY 4.0
  is open; anything with NC in it is **not** open under our hard rule, because it forbids a whole class
  of downstream use.
- **Read tags** used below, per the project rule: FULL (read the whole thing), PART (read the relevant
  sections), SCAN, ABSTRACT, SUMMARY, SECONDHAND, NOT-OPENED.

---

## 1. The headline, before the detail

**This assay type is worth adding, but not as a purchasable measurement.** It is the only evidence
type in the box that can predict a change making a cell GROW BETTER rather than worse, and it is the
only one that can refute the destabilisation story by exclusion. But it cannot be priced as an
experiment the way an abundance assay can, because a PTM site database contains **no per-variant
number at all**. Four findings, each measured:

1. **The genetic code, not database coverage, is the hard wall.** Five amino acids are **immutable**
   under a cytosine base editor: **phenylalanine, isoleucine, LYSINE, ASPARAGINE, tyrosine**. Derived
   from the codon table, not inferred: see section 4. Lysine is the acceptor for ubiquitination,
   SUMOylation and acetylation; asparagine for N-linked glycosylation; tyrosine for tyrosine
   phosphorylation. So **our screen can never destroy a ubiquitination site, a SUMOylation site, a
   lysine-acetylation site, an N-glycosylation asparagine or a phosphotyrosine.** 146 of 414 annotated
   modification records (35%) sit on an acceptor our editors cannot touch.
2. **What is left is still real: 47 measured changes across 16 genes destroy a mapped modification
   site.** Every one of the 47 replaces the acceptor residue with one that cannot carry the group
   (section 5). Mostly serine-to-leucine/phenylalanine and threonine-to-isoleucine.
3. **The motif beats the acceptor.** A modification is placed by an enzyme that reads several
   residues, not one. Our editors are *better* at hitting the recognition motif than the acceptor:
   10 more changes destroy the proline that marks a cyclin-dependent-kinase site, 9 destroy the
   arginine that marks a basophilic kinase site, and 6 destroy the serine or threonine of an
   N-glycosylation sequon while leaving its asparagine untouched (section 6). These are invisible to
   any analysis that looks only at annotated site positions, which is what everyone does.
4. **PTM evidence is the only thing we hold that predicts a gain of function.** YAP1 S61L and S382L
   both destroy inhibitory phosphorylation sites, and both have **positive** LFC in all five cell
   lines (section 7). The destabilisation-dominant feature set (D-306) can only ever predict "worse".

---

## 2. Dataset rows

Schema fields per the task: gene, source id, title, url, licence, SYSTEM, number of variants,
DIRECTION with the sentence that establishes it, downloadable without a login, read method.

### Row A — UniProt PTM features (THE ONLY ONE THAT PASSES OUR LICENCE RULE)

| field | value |
|---|---|
| genes | **40 of 47** carry at least one record; 413 records in the fresh download |
| source_id | `uniprot_2026_04` |
| title | UniProtKB feature annotations MOD_RES, CARBOHYD, CROSSLNK, LIPID |
| url | `https://rest.uniprot.org/uniprotkb/stream?query=accession:...&format=tsv&fields=...,ft_mod_res,ft_carbohyd,ft_crosslnk,ft_lipid` |
| version | release **2026_04**, release date **04-November-2026** (from response headers `X-UniProt-Release`, `X-UniProt-Release-Date`) |
| licence | **CC BY 4.0**. Verbatim, from `https://rest.uniprot.org/help/license` (read FULL): *"We have chosen to apply the Creative Commons Attribution 4.0 International (CC BY 4.0) License to all copyrightable parts of our databases."* |
| system | **none — this is a curated annotation, not an experiment.** Each record aggregates mass-spectrometry evidence from many papers and cell types; the entry cites evidence codes (e.g. `ECO:0007744`) but the feature itself has no single system |
| n_variants | **ZERO.** 413 *sites*, 0 variants |
| direction | **not applicable, and this is the central structural problem** (section 3) |
| downloadable without login | **yes**, direct REST, no account, 47 kB |
| read | FULL (the data file and the licence page) |

### Row B — PhosphoSitePlus, including its PTMVar variant file

| field | value |
|---|---|
| why it matters | the largest curated human PTM site set, and **PTMVar** is precisely "variants that hit PTM sites" — the exact resource this assay type wants |
| url probed | `https://www.phosphosite.org/downloads/Phosphorylation_site_dataset.gz` and `.../PTMVar.xlsx` |
| result | **NOT-OPENED — login wall.** Both return `HTTP/1.1 302 Found` with `Location: https://www.phosphosite.org/oauth2/start?rd=...`. An OAuth2 sign-in. Not evaded, per the hard rule |
| licence | **CC BY-NC-SA 3.0** (non-commercial). Even past the login this would fail "openly licensed": NC forbids commercial use, so it cannot ship inside the box |
| read | SCAN of secondary descriptions + a header probe of the download endpoints (no content retrieved) |

### Row C — dbPTM 2025

| field | value |
|---|---|
| source_id | `dbPTM_2025` |
| title | dbPTM 2025 update: comprehensive integration of PTMs and proteomic data |
| url | `https://biomics.lab.nycu.edu.tw/dbPTM/download.php` |
| scale | over 2.79 million PTM sites, 2.243 million experimentally validated, 72 modification types, plus 12 cancer proteomics datasets (read ABSTRACT for the counts) |
| licence | **NONE DECLARED.** The download page carries no licence or terms text — only the footer `© 2024 Institute of Bioinformatics and Systems Biology, NYCU`. So under our rule it is **not usable**: free to access is not the same as openly licensed |
| downloadable without login | yes, direct links, no registration mentioned |
| system | mixed; the cancer sets are human tumour tissue proteomics |
| n_variants | 0 (sites, not variants) |
| direction | not applicable for the site files |
| read | PART (the download page in full; the paper ABSTRACT only) |
| verdict | **the best coverage we could get and we cannot take it.** Worth one email asking the authors to state a licence; that is a cheap unblock |

### Row D — iPTMnet

| field | value |
|---|---|
| url | `https://research.bioinformatics.udel.edu/iptmnet/license` |
| licence | **CC BY-NC-SA 4.0**, verbatim: *"the iPTMnet database is protected under the CC BY-NC-SA 4.0"* and *"You may not use the material for commercial purposes."* |
| verdict | non-commercial, so excluded by the same rule as PhosphoSitePlus |
| read | PART (the licence page) |

### Row E — DEGRONOPEDIA (degron mapping)

| field | value |
|---|---|
| url | `https://degronopedia.com/degronopedia/about` |
| licence | **split.** Its own generated data is **CC BY**; the third-party data it displays keeps the source licence, and its own table lists iPTMnet and PhosphoSitePlus as CC BY-NC-SA |
| verdict | the CC BY part is usable, but the part that carries experimental PTM sites is the NC part. Usable for degron *motif position*, not for site evidence |
| read | SUMMARY (search result quoting the About page); NOT fetched directly |

### Row F — DegronMD

| field | value |
|---|---|
| url | `https://bioinfo.uth.edu/degronmd/` |
| scale | 89,318 mutations said to destroy ubiquitin-proteasome-system signalling, over 180,000 that regulate it; degron motifs from ELM; somatic missense mutations from five cancer datasets |
| licence | **not found.** The site asks for a citation and names no licence |
| verdict | the right *shape* (mutations mapped onto degrons) and unusable on licence grounds until that is settled |
| read | SUMMARY (search results and page titles); NOT-OPENED as a data download |

### Row G — Viéitez et al. 2022: the one real multiplexed PTM-variant ASSAY I found

This is the only dataset I found where a **phosphosite mutation has a measured number attached**.

| field | value |
|---|---|
| source_id | `vieitez_2022_PMC7612524` |
| title | High-throughput functional characterization of protein phosphorylation sites in yeast |
| journal / doi | Nature Biotechnology, 2022, `10.1038/s41587-021-01051-x`, PMC7612524 |
| url read | `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7612524/fullTextXML` (Europe PMC open full text). **The PMC web page itself was NOT-OPENED: it served a browser verification check, which I did not attempt to pass** |
| **SYSTEM** | **budding yeast, *Saccharomyces cerevisiae*, colony growth on agar.** Not human, not a cell line |
| n_variants | **474 phospho-mutant strains across 125 yeast genes**, screened in 102 conditions. Verbatim: *"A total of 474 unique phospho-mutant strains, in 125 diverse genes, were generated with each position mutated to alanine at the genomic locus"* |
| readout | the **S-score**, a deviation of colony size from expected growth |
| **DIRECTION** | **lower_is_worse.** Verbatim: *"Positive and negative S-scores indicate that the mutant has increased or decreased resistance to stress, respectively."* |
| downloadable without login | the growth scores are in Supplementary Data on the publisher site. Verbatim data availability: *"Yeast mutant strain growth measurements are provided in Supplementary Data."* Mass spectrometry in PRIDE `PXD017929`. I did not fetch the supplementary file |
| licence | **not open.** The Europe PMC permissions block reads: *"Users may view, print, copy, and download text and data-mine the content in such documents, for the purposes of academic research, subject always to the full Conditions of use"* — Springer Nature accepted-manuscript terms, academic use, not a CC licence |
| read | PART (full text via Europe PMC: abstract, methods passages, data availability, permissions) |
| **two reasons it still cannot join our data** | (1) **the substitution is alanine**, and serine-to-alanine is a C-to-G transversion that **no cytosine base editor can make** — so it is evidence about the *site*, never about *our* change, exactly the limit D-018's consequence already recorded for UniProt Mutagenesis entries; (2) yeast. Linking a yeast growth defect to a HAP1 lethality is a hypothesis, not ground truth (D-050) |
| gene overlap, with the measure stated | **0 of 16** yeast ortholog symbols I grepped for (HSH155, KAP95, EFT1, EFT2, RPS20, PRE5, SMD1, RPC40, CDC53, RSP5, YAP1, HPRT, RAS1, RAS2, PRP, SRP1) appear anywhere in the full text. That is a weak measure: the complete 125-gene list lives in Supplementary Data 1, which I did not open. **So "no overlap" here is UNVERIFIED, not established** |

### Row H — a dataset we already own and have mislabelled

The ERBB2 and KRAS LABEL-seq `activity` sets in `assays/CATALOGUE.md` are **phosphorylation
readouts**. The catalogue's own quoted sentence says the assay is *"a barcode-sequencing assay that
converts MAPK pathway activity (ERK2 phosphorylation) into a sequencing-based readout in human
cells"*. The number each variant gets is the ratio of barcode enrichment by a phosphorylated versus an
unphosphorylated ERK2-binding reagent. So the box **already holds 11,142 ERBB2 and 4,138 KRAS
variants with a phospho-state number attached, in human cells** — the only large per-variant PTM
measurement in the whole collection. It is filed as `activity`, which is correct for what it means
biologically but hides that the measurement is a modification state. Read: PART (the catalogue's
quoted source field; the MaveDB records themselves were read by the agent who built the catalogue,
SECONDHAND for me).

---

## 3. The structural problem: this assay type does not fit the schema, and that is the finding

`assays/BRIEF.md` requires every row to carry `value`, `unit` and `direction`. A PTM site annotation
has none of the three. It says "a phosphate has been observed on this threonine", full stop. There is
no number, nothing to be higher or lower, and therefore no direction. I wrote the schema-shaped file
anyway, `assays/ptm-ablating-changes-schemashape.csv`, 47 rows, with `value`, `unit`,
`n_replicates` and `cell_line` **empty** and `direction` set to `not_applicable`, rather than invent
a value. Those empty columns are the honest output.

**What this means for the box.** A PTM site catalogue cannot be a purchasable *experiment*. It can be
two other things, and both are more useful than a thirteenth priced measurement:

- **Free context handed to the agent up front**, like the structure features: "this residue carries a
  phosphothreonine placed by eEF2 kinase". That gives an agent a mechanism to propose.
- **A purchasable follow-up that is a genuine experiment**, which is what the scientist actually asked
  for. Its name is not "PTM database lookup", it is **"measure the modification state of this
  variant"**: take cells carrying the change, pull the protein down, and ask by mass spectrometry or by
  a modification-specific antibody whether the phosphate is still there. That readout *does* have a
  number and a direction (lower occupancy = site lost). **We do not hold such data for any of the 47
  genes, and I could not find it for any of them.** That is the gap, stated as a gap.

---

## 4. The hard wall, derived rather than counted

Our screen never changes five amino acids. Measured: across 3,467 distinct changes (17,335 gene x
cell-line rows in `starter/sandboxes/ffff-proto5/private/lfc_by_line.csv`), the `ref_aa` column never
contains **F, I, K, N or Y**.

A reader should not accept that as a coverage accident, and it is not one. I enumerated the standard
genetic code and asked which amino acids have a codon set **closed** under the only two DNA changes a
cytosine base editor can make — C-to-T on either strand, which is C-to-T or G-to-A on the coding
strand — allowing any number of edits:

| amino acid | its codons | why it is trapped |
|---|---|---|
| phenylalanine | TTT, TTC | TTC to TTT is silent; TTT has no C or G at all |
| isoleucine | ATT, ATC, ATA | ATC to ATT is silent; the other two have no C or G |
| **lysine** | AAA, AAG | AAG to AAA is silent; AAA has no C or G |
| **asparagine** | AAT, AAC | AAC to AAT is silent |
| tyrosine | TAT, TAC | TAC to TAT is silent |

The set the code predicts is **exactly {F, I, K, N, Y}**, exactly the set the screen never changes. The
agreement is complete, so this is a property of the chemistry, not of our sample size. Consequence,
stated flatly:

> **Every ubiquitination, SUMOylation and lysine-acetylation site in the human proteome is beyond the
> reach of a cytosine base editor, by the genetic code. So is every N-linked glycosylation asparagine
> and every phosphotyrosine.**

In our 414 records: ubiquitination 13 sites, SUMOylation 40, succinylation 4, lysine acetylation 56,
N-linked glycosylation asparagines 26, phosphotyrosine 15 — **0 of them reachable at the acceptor**.
146 of 414 records (35%) are on an unreachable acceptor.

**The generalisable principle, which is the real lesson.** The space of perturbations a tool can make
is a property of the tool's chemistry, and it is not uniform over biology. Base editing's reachable
set is defined by which codons admit a transition, so whole *mechanism classes* drop out silently:
not because nobody looked, but because the instrument cannot ask. The same shape of error appears
whenever an instrument's blind spot lines up with a category — a fragment-based screen that cannot
reach allosteric pockets, a tagging method that destroys the N-terminus of every protein it labels,
an antibody panel with no reagent for a modification. The honest move is always the one here:
enumerate what the instrument can reach *before* reading the hit list, so an absence is attributed to
the instrument and not to the biology.

**And the reverse direction is open.** Our editors cannot *destroy* a lysine but they can *create*
one: **559 of 3,467 distinct changes (16%) introduce a lysine**, a brand new candidate acceptor for
ubiquitination, acetylation or SUMOylation where none existed. Caveat with its measure: glutamate-to-
lysine and arginine-to-lysine need a **single** base edit (GAA to AAA, AGA to AAA), but
glycine-to-lysine needs **two or three** (GGA to AAA, GGG to AAG), so those rows depend on multiple
deamination events in one guide window and should be the *most* exposed to the editing-failure
ambiguity of D-045. 352 further changes introduce an **asparagine**, which can create a new
glycosylation sequon.

---

## 5. The intersection: 47 measured changes destroy a mapped modification site

Computed from `features/residue_annotation.csv` (the repo's own cached UniProt features, which I
re-verified against a fresh download: **413 of 414 records agree, 99.76%**, one discrepancy explained
in section 9) joined to the screen's measured changes. All 16 genes:

| gene | changes | the sites hit |
|---|---|---|
| SF3B1 | 13 | phosphothreonines T203, T227, T235, T244, T248, T278, T296, T303, T313, T341, T350, T434 and phosphoserine S194 — all to isoleucine or leucine |
| BRCA1 | 4 | phosphoserines S395F, S753N, S1009L, S1328F |
| EEF2 | 4 | phosphothreonines T54I, T59I, T435I and phosphoserine S595F |
| HNRNPU | 4 | S66F; citrulline R236H; asymmetric dimethylarginines R708C, R743H |
| YAP1 | 4 | S61L (placed by LATS1/LATS2), T110I, S274N, S382L |
| MED12 | 3 (4 records) | S698N; methylarginines R1899W, R1994Q |
| NF1 | 3 | T2493I, S2494N, S2500F |
| TFRC | 2 | phosphothreonine T21I; O-glycosylated T104I |
| BRCA2 | 2 | S1970L; S3291F (placed by CDK1 and CDK2) |
| CUL3 | 1 | N-acetylserine S2L |
| ERBB2 | 1 | S1083F |
| FAS | 1 | O-glycosylated T28I |
| FOXA2 | 1 | S283L |
| HRAS | 1 | N-acetylthreonine T2M |
| NFE2L2 | 1 | glycated R499W |
| PELP1 | 1 | S63F |

**All 47 replace the acceptor with a residue that chemically cannot carry the group.** A serine or
threonine offers a hydroxyl for the phosphate; leucine, isoleucine and phenylalanine offer a plain
hydrocarbon side chain with no oxygen to bond to. So the site is destroyed, not weakened.

Numbering was **verified, not fitted**, which matters because four of these genes are numbered
against non-canonical sequences. The repo's table carries both the screen position and the canonical
position, and the reference amino acid agrees at both: HNRNPU screen 236 = canonical 255, arginine at
both (offset -19); NF1 screen 2493 = canonical 2514, threonine at both (offset -21); PELP1 screen 63
= canonical 13, serine at both (offset +50); BRCA1 offset 0 over this window. No offset was chosen to
make a join work.

---

## 6. The motif intersection, which nobody computes and which is larger

A modification is not placed on a lone residue. The enzyme reads a short pattern, so a change
**next to** the acceptor can abolish the modification while leaving the acceptor intact. Our editors
are better at this than at hitting acceptors, because proline and arginine are both heavily changed in
our data (proline-to-leucine 1,030 rows, proline-to-phenylalanine 680, arginine-to-glutamine 410,
arginine-to-cysteine 235, arginine-to-tryptophan 250).

**(a) Proline-directed phosphosites — the cyclin-dependent-kinase, MAP-kinase and GSK3 class.** These
kinases require a proline immediately after the acceptor (the pattern S/T-P), because their active
site has a pocket shaped for proline's rigid ring. Destroy the proline and the kinase cannot dock,
though the hydroxyl is untouched. Annotated in our genes: **81** such sites; **10** have a measured
change at the +1 proline:

    EEF2  S502-P503   P503S        PELP1 S527-P528  P528L        PAX8  S303-P304  P304F
    SF3B1 T211-P212   P212L        SF3B1 T248-P249  P249L        SF3B1 T257-P258  P258F
    SF3B1 T273-P274   P274L        SF3B1 T341-P342  P342L        SF3B1 T354-P355  P355F
    SF3B1 T436-P437   P437F

**(b) Basophilic phosphosites — the AKT, PKA and RSK class.** These kinases read a positive charge
two to five residues before the acceptor, usually an arginine, whose guanidinium group makes a salt
bridge with acidic residues in the kinase's substrate groove. Annotated with an arginine at -2, -3 or
-5: **39** sites; **9** have a measured change at that arginine, each removing the positive charge:

    ERBB2 T1166 (R1161Q)   MED12 S1269 (R1266C)   NF1 S2167 (R2162Q)   NF1 S2796 (R2791Q)
    SF3B1 T273 (R270*)     SF3B1 T434 (R429Q)     TFRC S24 (R22Q)
    YAP1  S109 (R106Q)     YAP1  S164 (R161Q)

**(c) N-glycosylation sequons destroyed from the far end.** The asparagine is unreachable, but the
sequon N-X-S/T also needs its serine or threonine, and *that* is reachable. Of **27** intact
annotated sequons, **6** have a measured change that destroys the sequon without touching the
asparagine:

    CD33  N113-G114-S115  S115L        ERBB2 N124-N125-T126  T126I
    ERBB2 N571-G572-S573  S573L        ICAM1 N130-L131-T132  T132I
    ICAM1 N145-L146-T147  T147I        ICAM1 N183-F184-S185  S185L

That last group matters out of proportion to its size: CD33, ICAM1 and ERBB2 are cell-surface
proteins whose glycans are needed for folding in the endoplasmic reticulum and for reaching the
membrane, so losing a sequon is a plausible route to a protein that never arrives. **None of these 25
motif-level changes appears in the 47 of section 5**, and none would be found by any method that
checks annotated site positions only. Total reachable PTM-relevant changes: **47 + 25 = 72**.

---

## 7. What this assay type can VERIFY or REFUTE, specifically

This is the question that decides whether it belongs in the box. Stated as the task asks: not
"supports destabilisation" but what it rules out.

**It REFUTES destabilisation, by exclusion, for changes in disordered regions.** Destabilisation needs
a fold to destabilise. If a residue is intrinsically disordered and solvent-exposed, there is no
buried packing to disrupt and no hydrogen-bond network to break, so "the change destabilised the
protein" is not available as an explanation. The repo's own structure columns settle this per residue.
Measured, for the headline cases:

| change | RSA | plDDT | disordered? | what the geometry allows |
|---|---|---|---|---|
| TFRC T21I | 0.687 | 34.1 | floppy cytoplasmic tail | **destabilisation is excluded.** The PTM/motif story is the only one left |
| YAP1 S382L | 0.737 | 37.0 | yes | destabilisation excluded |
| YAP1 T110I | 0.713 | 49.5 | yes | destabilisation excluded |
| SF3B1 T313I | 0.718 | 34.5 | yes | destabilisation excluded |
| HNRNPU R708C | 0.820 | 33.2 | yes | destabilisation excluded |
| **EEF2 S595F** | **0.028** | **95.9** | no, a confident beta strand | **buried and folded: destabilisation is the better explanation** (section 8) |
| ICAM1 S185L | 0.121 | 97.7 | no | buried: both stories live |
| CD33 S115L | 0.173 | 98.2 | no | buried: both stories live |

**It REFUTES "the protein is gone" as a mechanism for gain-of-function changes.** Two of our measured
changes destroy *inhibitory* modification sites, and the prediction a PTM mechanism makes is that the
cell does **better**, not worse. YAP1 is a growth-driving transcriptional co-activator held in check
by the Hippo pathway: the kinases LATS1 and LATS2 phosphorylate it, the phosphate is then gripped by
a 14-3-3 protein that keeps YAP1 out of the nucleus, and a second phosphorylation in the
transactivation domain creates a phosphodegron that a ubiquitin ligase reads for destruction. Remove
either phosphate and YAP1 stays nuclear and long-lived. The measured LFCs:

    YAP1 S61L  (LATS1/LATS2 site)   A375 +0.42  HA1E +0.08  HAP1 +0.26  MELJUSO +0.24  OVCAR8 +0.32
    YAP1 S382L (transactivation)    A375 +0.32  HA1E -0.00  HAP1 +0.23  MELJUSO +0.29  OVCAR8 +0.08

Positive in nine of ten gene-by-line measurements. Small, single-guide, and not individually
significant — but **directionally what the mechanism predicts, and the opposite of what every
structural feature in the box predicts.** D-306 established that destabilisation dominates fatality:
buried polar 2.29x, buried bulk 2.15x. A feature set built on burial can only rank changes by how
bad they are. PTM evidence is the only evidence type we hold that says "this one should help".
*Caveat, stated: S382 sits in the region where the literature's beta-TrCP phosphodegron serine lies,
but I did not verify that our S382 is that residue across isoform numbering. The identity is
**UNVERIFIED**; the UniProt annotation I rely on says only "Modified residue: Phosphoserine", in the
transactivation domain, disordered.*

**It verifies a two-step phosphorylation chain, with the second step measured.** EEF2 carries the
cleanest example in the panel. Three threonines sit in a row: T54, **T57** and T59. UniProt annotates
T57 verbatim as *"Phosphothreonine; by EEF2K"* — eEF2 kinase, which phosphorylates elongation factor
2 to stop the ribosome translocating, the cell's switch for shutting down protein synthesis under
stress. Separately, UniProt annotates S595 as *"Phosphoserine; by CDK2"* and records a mutagenesis
result on that very residue: *"Strongly reduced phosphorylation at Thr-57."* So S595 phosphorylation
licenses T57 phosphorylation — a hierarchy, where one modification is the prerequisite for another.
What our screen measures:

    EEF2 T54I   HAP1 -1.61  HA1E -1.83  MELJUSO -1.53  OVCAR8 -1.29  A375 -0.70   (1 guide)
    EEF2 T59I   HAP1 -0.88  HA1E -1.06  MELJUSO -1.16  OVCAR8 -1.10  A375 -0.35   (1 guide)
    EEF2 S595F  HAP1 -3.08  HA1E -1.08  MELJUSO -2.85  OVCAR8 -2.79  A375 -1.31   (1 guide)
    EEF2 T57    NOT MEASURED

The flagship site is **one residue outside our reach**, flanked on both sides by changes we do
measure, both fatal. That is a specific, checkable statement about what the screen can and cannot say.

**The exact refutation shape the box should price, written as the scientist asked.** For a proposed
mechanism "variant V kills by destroying modification M at residue R":
- *Measure the variant's abundance.* **If abundance is at wild-type level, destabilisation is refuted**
  and the modification story survives. If abundance is low, the modification story is unnecessary:
  the protein is simply gone, and the change at R did that by bulk or charge, not by losing a phosphate.
- *Measure the modification state of the variant protein.* **If the modification is still present at
  wild-type occupancy, the mechanism is refuted outright** — whatever else the change did, it did not
  destroy the site. This is the only assay that can refute a PTM mechanism directly, and **we do not
  have it for any of the 47 genes.**
- *For a motif-level change (section 6), the two measurements come apart usefully:* the acceptor is
  still there, so a lost modification proves the enzyme stopped recognising the substrate rather than
  the chemistry being removed. No other evidence type in the box separates recognition from chemistry.

---

## 8. What it CANNOT verify, and the confound a naive reader will miss

**The confound: a change at a modification site is also, always, a change in the protein's sequence.**
This is the single most important caveat and it is easy to miss, because the annotation makes the PTM
story feel like the explanation.

EEF2 S595F is the worked example of being wrong. The PTM story is seductive: S595 is a CDK2
phosphosite, mutating it strongly reduces phosphorylation at T57, T57 phosphorylation is the brake on
translation elongation, LFC is -3.08 in HAP1 — the most negative value in this whole analysis. But the
story does not even have the right sign. Losing S595 phosphorylation should *reduce* the inhibitory
T57 phosphorylation, which means **more** translation, not less. Meanwhile S595 has RSA 0.028 — it is
almost completely buried — in a beta strand at plDDT 95.9, and the change is serine to
**phenylalanine**: swapping a small polar side chain for a benzene ring inside a packed core. That is
exactly D-306's buried-bulk class, enriched 2.15x among fatal missense. **The change is almost
certainly fatal by destabilisation, and the phosphosite is a coincidence of position.**

Generalised: **a PTM site annotation at position R tells you nothing about why a change at R is
fatal, because every substitution at R simultaneously (i) removes the modification, (ii) changes the
side chain's volume, charge and hydrogen-bonding, and (iii) may sit in a binding interface.** Serine
and threonine are small and polar; the changes our editors make replace them with leucine,
isoleucine or phenylalanine, which are all larger and hydrophobic. So **every single one of our 47
PTM-ablating changes is also a polarity-and-bulk change**, and in a buried position the second effect
will usually dominate. The RSA and plDDT table in section 7 is the discriminator, and the rule it
suggests is: **trust a PTM mechanism only where the residue is exposed and disordered.** By that test,
roughly half of the 47 are credible PTM cases and the rest are confounded.

Three further things it cannot do:

- **It cannot tell you whether the site was occupied in our cell lines.** A PTM annotation is the
  union of what anyone has ever detected, in any cell type, under any stimulus. Phosphorylation
  occupancy is often a few per cent and is condition-dependent; a site mapped in stimulated HeLa may
  be unmodified in resting HAP1. So "this threonine is phosphorylated" is a statement about
  detectability somewhere, not about our experiment. Our screens are HAP1, MELJUSO, OVCAR8, HA1E and
  A375, and I found no PTM dataset in any of those five lines for any of the 47 genes.
- **It cannot distinguish a lost modification from a lost binding site.** Kinase recognition motifs
  sit in the same short, exposed, disordered stretches that carry binding motifs, and the residues
  overlap. TFRC is the case: T21 is annotated both as a phosphothreonine *and* as part of the
  `Motif: Endocytosis signal`, the YXRF pattern that the clathrin adaptor protein AP-2 grips to pull
  the receptor into the cell. T21I (HAP1 -1.85, MELJUSO -1.22) destroys both at once, and no PTM assay
  can say which loss mattered. Only the *binding* assay can. The PTM annotation and the motif
  annotation are not independent evidence; they are two labels on one residue.
- **It cannot be a ground truth for task 3**, because it names the proximate molecular defect and
  stops. "Phosphosite destroyed" is not a death route. D-018's objection stands untouched.

---

## 9. A defect found in the repo while cross-checking, with its one-line test

Re-fetching UniProt independently and comparing to `features/residue_annotation.csv` gave 413 records
versus 414, agreeing on 413 (**99.76%**). The single discrepancy is a genuine bug in the repo's table:

> `features/residue_annotation.csv` annotates **BCL2L2 position 177 as "Modified residue:
> Phosphoserine", where the canonical residue is ALANINE.**

Cause, confirmed from the raw UniProt cell: the annotation is written `MOD_RES Q92843-2:177`, i.e. it
belongs to **isoform Q92843-2** at that isoform's own position 177, not to the canonical sequence. The
canonical BCL2L2 is 193 residues and residue 177 is alanine (checked against the sequence in the
fresh download). The same entry also carries isoform-2 sites at positions 262 and 286, which cannot
exist on a 193-residue protein. The repo's parser dropped the isoform prefix and placed one of them on
the canonical sequence. Our screen's BCL2L2 numbering is canonical, so the record is simply misplaced.

**Harmless today** — no measured change exists at BCL2L2 177, so nothing downstream used it. Worth
fixing because the failure mode is silent, and because the test is trivial: **every modification
annotation implies its acceptor residue, so check it.** I ran that validator over all 306
`Modified residue` annotations in the repo (phosphoserine must be on S, phosphothreonine on T,
N6-acetyllysine on K, asymmetric dimethylarginine on R, and so on): **1 mismatch in 306, 0.33%**, the
BCL2L2 one. Three annotation names had no expectation encoded and were not checked
(`n6,n6,n6-trimethyllysine`, `dimethylated arginine`, `(microbial infection) adp-ribosyldiphthamide`),
so the measure is 1 of 303 checked, not 1 of 306.

This generalises past PTMs: **any annotation that implies a property of the thing it is attached to
can check itself.** The reason it is worth building in is that an isoform-coordinate error produces a
perfectly plausible-looking row, and a human reading 414 rows will never catch it.

---

## 10. Genes searched and found NOTHING for

Per the rule that a credible negative is as useful as a hit, and with the measure stated.

**Measure 1 — UniProt release 2026_04, features MOD_RES, CARBOHYD, CROSSLNK, LIPID, all 47
accessions, fresh download.** Seven genes carry **zero** records of any of those four kinds:

> **CD81, ELOF1, PEX10, PIK3CA, PMAIP1, SLC25A28, TNFSF10**

What that measure would miss: UniProt's MOD_RES is **curated**, so it is a small and conservative
subset of what proteomics has detected. PhosphoSitePlus and dbPTM hold roughly 240,000 and 2.79
million human sites against UniProt's few hundred thousand, so a zero here means "nothing curated into
UniProt", not "no modification exists". PIK3CA in particular is a heavily studied kinase and almost
certainly has mapped phosphosites in PhosphoSitePlus; I could not check, because that is the login
wall of Row B. **These seven zeros are therefore properties of UniProt's curation, and I have not
tested them a second way.** Testing them a second way requires either dbPTM (licence absent) or
PhosphoSitePlus (login wall), which is why both rows above matter.

**Measure 2 — the whole panel, for per-variant PTM measurements.** I searched for a dataset in which
a *variant* of one of the 47 genes has a *measured modification state* (phosphosite occupancy,
ubiquitination level, degradation rate, glycan occupancy). Searched: PhosphoSitePlus and its PTMVar
variant file, dbPTM 2025, iPTMnet, ActiveDriverDB, DEGRONOPEDIA, DegronMD, GlyGen, the funscoR
phosphosite functional-score package, and Europe PMC for multiplexed phosphosite assays. **Result:
zero such datasets for any of the 47 genes.** The closest things that exist are (a) Viéitez 2022, which
is yeast and uses alanine, and (b) our own LABEL-seq ERBB2 and KRAS sets, which are per-variant
phospho readouts in human cells but cover two genes, neither essential in our lines.

**Measure 3 — degrons, where the panel has two textbook cases and our screen touches neither.**
NFE2L2 (the transcription factor NRF2) is destroyed by a CUL3-KEAP1 ubiquitin ligase that grips two
short motifs, and CUL3 is itself in our panel. UniProt annotates the motifs and quotes mutagenesis
results on them verbatim: at E79, G81 and E82, *"Abolished interaction with KEAP1."*

> **Measured changes at NFE2L2 D29, L30, G31 (the DLG motif) and E79, T80, G81, E82 (the ETGE motif):
> ZERO of 7 residues.** Likewise **MCL1's phosphodegron serines and threonine S121, S159, S162, T163:
> ZERO of 4 measured**, although UniProt annotates T163 as *"Phosphothreonine; by MAPK"* with a
> mutagenesis record attached. **YAP1 S127, the famous 14-3-3 site: NOT MEASURED. BAX S184, the AKT
> site: NOT MEASURED.**

So the four best-documented degron and regulatory-phosphosite stories in the panel are each
completely outside our screen's measured set. That is a clean negative, measured residue by residue,
and it bounds how much of this mechanism class the box could ever test even with a perfect database.

**What I did not open, and should be recorded as such:** GlyGen's licence page (its HTTPS certificate
was rejected by the fetch tool, so its licence is UNVERIFIED and no GlyGen row appears above);
the PMC web page for Viéitez (browser verification check — NOT-OPENED, used Europe PMC's open API
instead); the Viéitez Supplementary Data files; PhosphoSitePlus and PTMVar (login wall); the
funscoR data files (the repository declares no licence at all, so there was nothing to take).

---

## 11. Recommendation, in one place

1. **Add the 414 PTM site records as FREE context, not as a priced experiment**, alongside the
   structure features. They are CC BY 4.0, 47 kB, versioned, and already 99.76% consistent with the
   repo's cache. `assays/ptm-sites-uniprot.csv` is ready.
2. **Add the 72 reachable PTM-relevant changes as a labelled subset** (47 acceptor-destroying + 25
   motif-destroying), with the RSA and plDDT of each, so an agent proposing a PTM mechanism can be
   checked against whether destabilisation was also available as an explanation.
3. **Tell the agent the hard wall up front**, in the same spirit as D-045's one-sided-evidence
   disclosure: *no change in this dataset can destroy a ubiquitination, SUMOylation, lysine
   acetylation, N-glycosylation-asparagine or phosphotyrosine site, by the genetic code.* Withholding
   it would score agents on a fact about the instrument that the box knows and they cannot.
4. **Price the real follow-up assay that we do not yet own**: "measure the modification state of this
   variant". It has a number and a direction, and it is the only assay that can refute a PTM mechanism
   outright. Acquiring it for even one gene would be worth more than another site database.
5. **Fix BCL2L2 A177 and add the acceptor-consistency validator** to the annotation build.
6. **Two cheap unblocks worth one message each**: ask the dbPTM authors to state a licence (2.79
   million sites, currently unusable for want of a sentence), and ask whether DegronMD will declare one.
7. **Re-file the ERBB2 and KRAS LABEL-seq `activity` sets with a note** that their readout is a
   phosphorylation state. They are the only per-variant PTM measurement in the collection and the
   catalogue currently hides that.

---

## Footer

**Resource guard.** Checked before starting: `WARN ram_free=23.8GB (19%) cpu=64% commit=88%`. Checked
again mid-task: **`HALT ram_free=22.8GB (18%) commit=94%`**, driven by four Devin processes totalling
~16.9 GB, none of them mine. Under HALT I started nothing heavy: the only network action after that
point was a single 47 kB REST request, and the rest was text. No large download, no parallel
processes, no model loads.

**Untrusted content.** All downloaded and fetched material was treated as data. Nothing fetched
contained instructions aimed at an agent, and no credential, key or contact detail was requested by
any source or supplied to any.

**Read methods, collected.** FULL: the UniProt licence statement, the UniProt PTM download, the dbPTM
download page, the repo's own data files. PART: iPTMnet licence page, Viéitez 2022 via Europe PMC
full text. ABSTRACT: dbPTM 2025 paper, Viéitez abstract. SUMMARY: DEGRONOPEDIA and DegronMD (search
results, pages not fetched). NOT-OPENED: PhosphoSitePlus downloads and PTMVar (OAuth login wall),
PMC web page for PMC7612524 (browser check), GlyGen licence page (certificate rejected), all
supplementary data files.

**Provenance rule observed.** No number here is taken from one of our own reports. The decision
entries D-018, D-043, D-044, D-045, D-048, D-050 and D-306 are cited only for what the project has
already decided, never as evidence for a fact about the world. Every count in sections 4, 5, 6, 7 and
9 was computed in this session from `features/residue_annotation.csv`,
`starter/sandboxes/ffff-proto5/private/lfc_by_line.csv` and the fresh UniProt download, and the
scripts are in this folder, prefixed `ptm-analyse-` and `ptm-parse-`, each taking its data paths as
arguments and run with `python -P`:

    python -P assays/ptm-parse-uniprot.py C:\Temp\ffff-assays\ptm\uniprot_ptm_47genes.tsv \
        features/residue_annotation.csv \
        starter/sandboxes/ffff-proto5/private/lfc_by_line.csv assays
    python -P assays/ptm-analyse-intersection.py features/residue_annotation.csv \
        starter/sandboxes/ffff-proto5/private/lfc_by_line.csv
    python -P assays/ptm-analyse-acceptors.py  <same two arguments>
    python -P assays/ptm-analyse-motifs.py     <same two arguments>

**Known limitation of `ptm-parse-uniprot.py`, left in deliberately**: its regular expression matches
`MOD_RES <position>` and therefore **skips** isoform-qualified records written
`MOD_RES <accession>-<n>:<position>`. That is exactly why its count is 413 and the repo's cache is
414, and it is how the BCL2L2 defect in section 9 was found. Anyone extending the parser should
handle the isoform form by **mapping it through that isoform's own sequence**, never by using its
position number on the canonical sequence — which is the mistake the repo's cache made.
