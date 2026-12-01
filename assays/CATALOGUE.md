# CATALOGUE: functional assay data keyed to amino-acid changes, for the 47 genes

Built by `assays/build_catalogue.py` from the MaveDB public application programming interface
(api.mavedb.org, no login needed) and from our local copy of the ProteinGym assay index, both read
on 2026-12-01. Nothing was downloaded except metadata; two small score files were read by an
HTTP header probe to check a specific claim, and that is said where it matters.

**How to read the readout column.** The vocabulary is the one `assays/BRIEF.md` fixes:
`abundance` (how much protein is left), `activity` (does it still work),
`binding:<PARTNER>` (binding to one named partner, partner written as a gene symbol),
`localisation`, `viability` (do the cells live), `splicing`, `other:<word>`. Every row carries the
sentence the call was read from and the field it came from, so a reader can check the call rather
than trust it. Where a record does not say, the readout is written `unclear`, not guessed.

**Abbreviations, spelled out once here and again where they are used.**
MaveDB = the Multiplexed Assay of Variant Effect database, a public repository of variant-effect
score sets. A *score set* is one table of measurements with one score column; its `urn` (Uniform
Resource Name, e.g. `urn:mavedb:00001309-a-1`) is its permanent identifier, and we use that urn,
with colons turned into underscores, as the `source_id` the brief asks for.
DMS = deep mutational scanning: build a library in which every position is changed to many amino
acids, put the library through a selection, and read the surviving frequencies by sequencing.
SGE = saturation genome editing: the variant is written into the real chromosome with CRISPR-Cas9
and homology-directed repair, so the gene is read in its own locus at its own dose, instead of
over-expressed from a plasmid. Because the edit is made by changing DNA bases, only the amino-acid
changes reachable by a single nucleotide substitution exist in such a library.
PCA = protein-fragment complementation assay: the protein of interest is fused to half of an
enzyme (usually DHFR, dihydrofolate reductase); the two halves only reconstitute a working enzyme
when the fusions are present and bound, so growth of the cell reports abundance (abundancePCA) or
binding (bindingPCA). ddPCA = double deep PCA, the version that measures double mutants so that
free energies in kilocalories per mole can be fitted.
HGVS = Human Genome Variation Society nomenclature, the standard way of writing a variant;
`hgvs_pro` is the protein-level form (`p.Gly12Asp`) and `hgvs_nt` the nucleotide form (`c.35G>A`).
LABEL-seq = a barcode-sequencing assay in which a circular-RNA barcode co-expressed with each
variant converts protein abundance, pathway activity or binding into read counts.
HDR = homology-directed repair, the DNA double-strand-break repair pathway BRCA1 and BRCA2 serve;
DR-GFP is the reporter in which a break in a broken green-fluorescent-protein gene is repaired
from a second copy, so the cell turns green only if repair worked.
CC0 = the Creative Commons public-domain dedication; every score set below is CC0.
Y2H / M2H = yeast or mammalian two-hybrid: two proteins are each fused to half of a transcription
factor, and a reporter gene is switched on only if the two halves are brought together, so growth
or fluorescence reports binding.
ACMG = American College of Medical Genetics and Genomics, whose evidence-strength scale some
depositors use in place of a raw score; where that is the score column it is said so.
VarChAMP = the name the depositors gave the imaging study that supplies the only localisation
score sets here; the MaveDB record does not expand the acronym, so neither do we.
GAP = GTPase-activating protein, which switches a RAS protein OFF by speeding up the cutting of
GTP to GDP; GEF = guanine-nucleotide exchange factor, which switches it ON by letting fresh GTP
replace GDP. Both appear in the HRAS section.
DARPin = designed ankyrin repeat protein: a small laboratory-engineered binding protein, used here
as a synthetic inhibitor. A DARPin is not a gene product the cell makes, which is why a lost
DARPin interface is filed as `other:darpin_binding` and not as `binding:<GENE>`.
RBD = RAS-binding domain, the piece of a partner protein that touches RAS. (Several MaveDB titles
spell it `RDB`; that is their typo, kept here so the titles match the records.)

## Corrections to the "already held" list in `assays/BRIEF.md`

The brief's held list was checked against the files actually on disk (every `*mavedb*csv` under
`C:\Temp`, searched on 2026-12-01). Three things differ, and they change what is worth fetching:

1. **The KRAS binding data we hold is not LABEL-seq.** The brief reads "KRAS (LABEL-seq abundance +
   activity + binding to RAF1, SOS1, RALGDS)". The abundance and activity files are LABEL-seq
   (`urn:mavedb:00001302-d-1`, `-e-1`, `-f-1`), but the three binding files are from a different
   study and a different organism: Weng's double deep PCA in yeast
   (`urn:mavedb:00000115-a-22` RAF1, `-a-15` SOS1, `-a-21` RALGDS). So the KRAS "chain" the box
   can already build crosses two systems, human cells for the first two steps and yeast for the
   third. That is worth saying in any claim built on it.
2. **Those three binding files are mutagenesis block 1 only.** Each ddPCA partner was measured in
   three blocks of KRAS; we hold block 1 of each. Blocks 2 and 3 cover residues block 1 does not,
   so a part of KRAS has no interface measurement in the box at all. The records do not state the
   block boundaries, so which residues are missing has to be read off the files themselves - do
   that before claiming a position was measured.
3. **We hold one BRCA2 dataset the brief does not list**: `urn:mavedb:00001224-a-1`, the arrayed
   homology-directed repair assay in hamster V-C8 cells (462 variants), at
   `C:\Temp\ffff-cases\mave_scores\urn_mavedb_00001224-a-1.csv`. It is BRCA2's only `activity`
   readout, so it should not be re-fetched.

## What is here, in four numbers

- **105 MaveDB score sets** name **9 of the 47 genes** as a target: BRCA1, BRCA2, ELOF1, ERBB2, HNRNPU, HRAS, KRAS, NF2, YAP1.
  Only **8** of those nine have measured rows: NF2 is named as a target by the two imaging score
  sets and has no NF2 rows in either file (see the NF2 section).
- **12 of them we already hold** as score files on this box.
- **38 of the 47 genes have no score set at all**, and with NF2 that is **39
  genes with no usable measurement of a single amino-acid change**. The measure is written out in
  the "Genes with nothing" section below: a zero that is a property of the search is not a property
  of the biology, so the search has to be checkable.
- **7 ProteinGym substitution-assay entries** touch our genes, and every one of them is a
  re-release of a MaveDB study listed here, usually with fewer rows.

## Readout types actually available, across all 47 genes

| readout | score sets | genes |
|---|---|---|
| `viability` | 37 | BRCA1, BRCA2 |
| `abundance` | 19 | ELOF1, ERBB2, HNRNPU, KRAS, YAP1 |
| `activity` | 16 | BRCA1, BRCA2, ERBB2, HRAS, KRAS |
| `other:darpin_binding` | 8 | KRAS |
| `binding:PIK3CG` | 4 | KRAS |
| `binding:RAF1` | 4 | KRAS |
| `binding:RALGDS` | 4 | KRAS |
| `binding:SOS1` | 4 | KRAS |
| `binding:BARD1` | 3 | BRCA1 |
| `other:peptide_binding` | 2 | YAP1 |
| `binding:LZTR1` | 1 | KRAS |
| `localisation` | 1 | BRCA1, KRAS, NF2 |
| `other:cell_morphology` | 1 | BRCA1, KRAS, NF2 |
| `other:membrane_insertion` | 1 | ERBB2 |

The shape of the gap is visible in that table: **abundance and viability dominate; `activity`
exists for four genes; binding to a *named* partner exists for two (KRAS and BRCA1); localisation
exists in exactly one score set, and only for BRCA1 once its contents are checked; `splicing`
exists for none of the 47 genes in MaveDB.**


## BRCA1

Twelve score sets from six studies, plus 26 per-exon per-replicate SGE sets. Note that the two we hold are both summary sets; the per-replicate sets are what make replicate spread purchasable, and they are in HAP1, one of our own screen's lines.

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00000003-a-1` | Enrich2 nucleotide variant scores for BRCA1 E3 | `activity` | no | 20724 | phage-display autoubiquitination assay of the BRCA1 RING domain (E3 ubiquitin ligase activity) | CC0 | yes, text/csv (6.0 MB) | experiment.abstractText: "This entry describes the phage autoubiquitination assay, which tested the E3 ubiquitin ligase activity of BRCA1 variants." |
| `urn_mavedb_00000003-a-2` | Enrich2 amino acid variant scores for BRCA1 E3 | `activity` | no | 12316 | same system as `urn_mavedb_00000003-a-1` | CC0 | yes, text/csv (3.2 MB) | same field and sentence as `urn_mavedb_00000003-a-1` |
| `urn_mavedb_00000003-b-1` | Enrich2 nucleotide variant scores for BRCA1 Y2H | `binding:BARD1` | no | 20724 | yeast two-hybrid for BRCA1-BARD1 heterodimer formation | CC0 | yes, text/csv (7.1 MB) | experiment.abstractText: "This entry contains scores from the yeast two-hybrid assay, which tested the BRCA1-BARD1 heterodimer formation in BRCA1 variants." |
| `urn_mavedb_00000003-b-2` | Enrich2 amino acid variant scores for BRCA1 Y2H | `binding:BARD1` | no | 12316 | same system as `urn_mavedb_00000003-b-1` | CC0 | yes, text/csv (3.9 MB) | same field and sentence as `urn_mavedb_00000003-b-1` |
| `urn_mavedb_00000081-a-1` | BRCA1 RING and BRCT domains depletion scores | `activity` | no | 1061 | multiplex homology-directed DNA repair (HDR) assay in HeLa-DR-FRT cells; depletion score version — **cell line HeLa-DR-FRT** | CC0 | yes, text/csv (53 kB) | scoreSet.shortDescription: "Depletion scores for BRCA1 RING and BRCT domain variants in homology-directed DNA repair function assay." |
| `urn_mavedb_00000081-a-2` | BRCA1 RING and BRCT domains mean HDR fluorescence score | `activity` | YES | 2820 | multiplex HDR assay in HeLa-DR-FRT cells; GFP+/GFP- sorted, mean HDR fluorescence score — **cell line HeLa-DR-FRT** | CC0 | yes, text/csv (370 kB) | scoreSet.shortDescription: "Mean HDR fluorescence score for BRCA1 RING and BRCT domain variants in homology-directed DNA repair functional assay" |
| `urn_mavedb_00000093-a-1` | BASE_ACMG quantities derived from the RING domain M2H functional assay | `binding:BARD1` | no | 853 | mammalian two-hybrid (M2H) for BRCA1-BARD1 RING heterodimerisation, reported as calibrated ACMG evidence points | CC0 | yes, text/csv (69 kB) | experiment.abstractText: "we tested every BRCA1 RING domain missense substitution that can be created by a single nucleotide change for heterodimerization with BARD1 in a Mammalian 2-hybrid assay" |
| `urn_mavedb_00000097-0-2` | BRCA1 SGE Normalized Scores | `viability` | YES | 3893 | saturation genome editing (SGE) at the endogenous locus in LIG4-knockout HAP1 cells; day 5 vs day 11 survival — **cell line HAP1** | CC0 | yes, text/csv (610 kB) | experiment.methodText: "A cell survival assay was used to measure BRCA1 essentiality. LIG4-KO HAP1 cells were transfected with a Cas9/gRNA construct was transfected and a library of plasmids containing all SNVs across the target sequence." |
| `urn_mavedb_00000097-a-2` | BRCA1 SGE Exon 2 Replicate 1 | `viability` | no | 312 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (40 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-b-2` | BRCA1 SGE Exon 2 Replicate 2 | `viability` | no | 312 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (40 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-c-2` | BRCA1 SGE Exon 3 Replicate 1 | `viability` | no | 292 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (36 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-d-2` | BRCA1 SGE Exon 3 Replicate 2 | `viability` | no | 292 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (36 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-e-2` | BRCA1 SGE Exon 4 Replicate 1 | `viability` | no | 293 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (37 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-f-2` | BRCA1 SGE Exon 4 Replicate 2 | `viability` | no | 293 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (37 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-g-2` | BRCA1 SGE Exon 5 Replicate 1 | `viability` | no | 303 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (38 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-h-2` | BRCA1 SGE Exon 5 Replicate 2 | `viability` | no | 303 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (38 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-i-2` | BRCA1 SGE Exon 15 Replicate 1 | `viability` | no | 306 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (39 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-j-2` | BRCA1 SGE Exon 15 Replicate 2 | `viability` | no | 306 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (40 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-k-2` | BRCA1 SGE Exon 16 Replicate 1 | `viability` | no | 311 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (40 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-l-2` | BRCA1 SGE Exon 16 Replicate 2 | `viability` | no | 311 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (40 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-m-2` | BRCA1 SGE Exon 17 Replicate 1 | `viability` | no | 287 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (37 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-n-2` | BRCA1 SGE Exon 17 Replicate 2 | `viability` | no | 287 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (37 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-o-2` | BRCA1 SGE Exon 18 Replicate 1 | `viability` | no | 294 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (33 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-p-2` | BRCA1 SGE Exon 18 Replicate 2 | `viability` | no | 294 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (33 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-q-2` | BRCA1 SGE Exon 19 Replicate 1 | `viability` | no | 303 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (39 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-r-2` | BRCA1 SGE Exon 19 Replicate 2 | `viability` | no | 303 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (39 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-s-2` | BRCA1 SGE Exon 20 Replicate 1 | `viability` | no | 287 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (35 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-t-2` | BRCA1 SGE Exon 20 Replicate 2 | `viability` | no | 287 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (36 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-u-2` | BRCA1 SGE Exon 21 Replicate 1 | `viability` | no | 305 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (39 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-v-2` | BRCA1 SGE Exon 21 Replicate 2 | `viability` | no | 305 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (39 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-w-2` | BRCA1 SGE Exon 22 Replicate 1 | `viability` | no | 288 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (36 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-x-2` | BRCA1 SGE Exon 22 Replicate 2 | `viability` | no | 288 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (36 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-y-2` | BRCA1 SGE Exon 23 Replicate 1 | `viability` | no | 312 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (40 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00000097-z-2` | BRCA1 SGE Exon 23 Replicate 2 | `viability` | no | 312 | same system as `urn_mavedb_00000097-0-2` — **cell line HAP1** | CC0 | yes, text/csv (40 kB) | same field and sentence as `urn_mavedb_00000097-0-2` |
| `urn_mavedb_00001222-a-2` | Scores from growth assay of BRCA1 variants | `viability` | no | 1427 | cisplatin-resistance growth assay in HeLaDR-FRT cells with endogenous BRCA1 depleted by siRNA — **cell line HeLaDR-FRT** | CC0 | yes, text/csv (354 kB) | scoreSet.shortDescription: "Growth assay separating functionally normal and functionally abnormal BRCA1 variants using cisplatin resistance as a selection" |
| `urn_mavedb_00001222-b-2` | Scores from multiplexed functional assay of BRCA1 variants | `activity` | no | 2271 | multiplex homology-directed repair (DR-GFP reporter) in HeLaDR-FRT cells, FACS-sorted — **cell line HeLaDR-FRT** | CC0 | yes, text/csv (561 kB) | scoreSet.shortDescription: "Multiplexed assay of BRCA1 variants measuring homology directed repair activity" |
| `urn_mavedb_00001237-a-1` | VarChAMP_Imaging_Localization_May_2025 | `localisation` | no | 430 | mNeonGreen-tagged variant expressed from a lentiviral construct in U2OS cells, imaged by fluorescence microscopy, CellProfiler morphological profiles of the protein channel — **cell line U2OS** | CC0 | yes, text/csv (33 kB) | experiment.abstractText: "This study measured protein subcellular localization and abundance, and cell morphological changes using fluorescence microscopy." |
| `urn_mavedb_00001237-a-2` | VarChAMP_Imaging_Morphological_Change_May_2025 | `other:cell_morphology` | no | 430 | same U2OS imaging experiment, CellProfiler profiles of the DNA, AGP and mitochondria channels — **cell line U2OS** | CC0 | yes, text/csv (33 kB) | scoreSet.shortDescription: "Cell morphological changes from images of cells." |

<details><summary>BRCA1: titles, publications, caveats</summary>

- **`urn_mavedb_00000003-a-1`** — Enrich2 nucleotide variant scores for BRCA1 E3. A statistical framework for analyzing deep mutational scanning data. doi:10.1186/s13059-017-1272-5 [year 2017]
  - caveats: RING domain only (residues ~2-103). Nucleotide-level scores.
- **`urn_mavedb_00000003-a-2`** — Enrich2 amino acid variant scores for BRCA1 E3. A statistical framework for analyzing deep mutational scanning data. doi:10.1186/s13059-017-1272-5 [year 2017]
  - caveats: RING domain only (residues ~2-103). Amino acid-level scores.
- **`urn_mavedb_00000003-b-1`** — Enrich2 nucleotide variant scores for BRCA1 Y2H. A statistical framework for analyzing deep mutational scanning data. doi:10.1186/s13059-017-1272-5 [year 2017]
  - caveats: RING domain only. Nucleotide-level scores.
- **`urn_mavedb_00000003-b-2`** — Enrich2 amino acid variant scores for BRCA1 Y2H. A statistical framework for analyzing deep mutational scanning data. doi:10.1186/s13059-017-1272-5 [year 2017]
  - caveats: RING domain only. Amino acid-level scores.
- **`urn_mavedb_00000081-a-1`** — BRCA1 RING and BRCT domains depletion scores. A Multiplex Homology-Directed DNA Repair Assay Reveals the Impact of More Than 1,000 BRCA1 Missense Substitution Variants on Protein Function. doi:10.1016/j.ajhg.2018.07.016 [year 2018]
  - caveats: Depletion score thresholded at q < 0.055, so it is closer to a call than to a continuous measurement; 00000081-a-2 is the continuous fluorescence version.
- **`urn_mavedb_00000081-a-2`** — BRCA1 RING and BRCT domains mean HDR fluorescence score. A Multiplex Homology-Directed DNA Repair Assay Reveals the Impact of More Than 1,000 BRCA1 Missense Substitution Variants on Protein Function. doi:10.1016/j.ajhg.2018.07.016 [year 2018]
  - held at `C:\Temp\ffff-dms\brca1-nnk-hdr\mavedb_00000081-a-2_scores.csv`
  - caveats: RING (2-96) and BRCT (97-192 construct numbering) only; NNK libraries.
- **`urn_mavedb_00000093-a-1`** — BASE_ACMG quantities derived from the RING domain M2H functional assay. not stated in the MaveDB record
  - caveats: The score column is BASE_ACMG, a calibrated evidence weight, NOT a raw assay measurement; units are ACMG points. calibrated=true. No primary publication identifier is attached to the MaveDB record.
- **`urn_mavedb_00000097-0-2`** — BRCA1 SGE Normalized Scores. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - held at `C:\Temp\ffff-dms\brca1-sge\mavedb_00000097-0-2_scores.csv`
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against.
- **`urn_mavedb_00000097-a-2`** — BRCA1 SGE Exon 2 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-b-2`** — BRCA1 SGE Exon 2 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-c-2`** — BRCA1 SGE Exon 3 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-d-2`** — BRCA1 SGE Exon 3 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-e-2`** — BRCA1 SGE Exon 4 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-f-2`** — BRCA1 SGE Exon 4 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-g-2`** — BRCA1 SGE Exon 5 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-h-2`** — BRCA1 SGE Exon 5 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-i-2`** — BRCA1 SGE Exon 15 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-j-2`** — BRCA1 SGE Exon 15 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-k-2`** — BRCA1 SGE Exon 16 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-l-2`** — BRCA1 SGE Exon 16 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-m-2`** — BRCA1 SGE Exon 17 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-n-2`** — BRCA1 SGE Exon 17 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-o-2`** — BRCA1 SGE Exon 18 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-p-2`** — BRCA1 SGE Exon 18 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-q-2`** — BRCA1 SGE Exon 19 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-r-2`** — BRCA1 SGE Exon 19 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-s-2`** — BRCA1 SGE Exon 20 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-t-2`** — BRCA1 SGE Exon 20 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-u-2`** — BRCA1 SGE Exon 21 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-v-2`** — BRCA1 SGE Exon 21 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-w-2`** — BRCA1 SGE Exon 22 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-x-2`** — BRCA1 SGE Exon 22 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-y-2`** — BRCA1 SGE Exon 23 Replicate 1. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00000097-z-2`** — BRCA1 SGE Exon 23 Replicate 2. Accurate classification of BRCA1 variants with saturation genome editing. doi:10.1038/s41586-018-0461-z [year 2018]
  - caveats: Nucleotide-level library: only the amino-acid changes reachable by one nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 isoform our screen numbers BRCA1 against. This is one exon in one replicate, not the combined set: useful precisely because it makes replicate-to-replicate spread purchasable.
- **`urn_mavedb_00001222-a-2`** — Scores from growth assay of BRCA1 variants. The functional impact of BRCA1 BRCT domain variants using multiplexed DNA double-strand break repair assays. doi:10.1016/j.ajhg.2022.01.019 [year 2022]
  - caveats: Survival under a DNA-crosslinking drug, so the readout is drug sensitivity rather than baseline essentiality. BRCT / C-terminus only.
- **`urn_mavedb_00001222-b-2`** — Scores from multiplexed functional assay of BRCA1 variants. The functional impact of BRCA1 BRCT domain variants using multiplexed DNA double-strand break repair assays. doi:10.1016/j.ajhg.2022.01.019 [year 2022]
  - caveats: BRCA1 carboxyl terminus only.
- **`urn_mavedb_00001237-a-1`** — VarChAMP_Imaging_Localization_May_2025. not stated in the MaveDB record
  - caveats: THE ONLY localisation readout in MaveDB for any of the 47 genes. The record declares 28 target genes including KRAS and NF2, but the scores file (430 rows, read by header-only probe on 2026-12-01) contains rows for 24 genes and NONE for KRAS or NF2; of our 47 only BRCA1 is present, with 42 rows. hgvs_pro is 'NA' on every row and variants are given as gene-prefixed nucleotide HGVS (e.g. BRCA1:n.346G>A), so the amino-acid change must come from the mapped variants endpoint or from translating against the stated transcript - an unverified join otherwise. The score column is a mislocalisation distance with a boolean Mislocalization_hit, so higher means more abnormal.
- **`urn_mavedb_00001237-a-2`** — VarChAMP_Imaging_Morphological_Change_May_2025. not stated in the MaveDB record
  - caveats: Same 430 rows and the same gene coverage as 00001237-a-1: BRCA1 only among our 47, no KRAS or NF2 rows. hgvs_pro is 'NA' on every row.

</details>


## BRCA2

Ten score sets, almost all viability (cell survival), across four host systems: human HAP1, human HEK293T, humanised mouse embryonic stem cells, and hamster V-C8. Only one activity readout (the V-C8 homology-directed repair assay) and no abundance or binding readout at all.

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00001223-a-1` | Scores from saturation prime editing essentiality screen of BRCA2 in l | `viability` | no | 420 | saturation prime editing (SPE) at the endogenous locus in locally haploidized HEK293T cells; day 6 vs day 14 — **cell line HEK293T** | CC0 | yes, text/csv (31 kB) | experiment.methodText: "A cell survival assay was used to measure _BRCA2_ essentiality. Saturation prime editing was used to introduce _BRCA2_ variants into locally haploidized HEK293T cells." |
| `urn_mavedb_00001224-a-1` | Scores from arrayed screen of BRCA2 homology directed repair function  | `activity` | YES | 462 | arrayed DR-GFP homology-directed repair assay in BRCA2-deficient hamster V-C8 cells, read by flow cytometry — **cell line V-C8 (Chinese hamster lung)** | CC0 | yes, text/csv (33 kB) | scoreSet.shortDescription: "Arrayed screen of BRCA2 homology directed repair function in VC-8 cells" |
| `urn_mavedb_00001225-a-1` | Scores from sGE of BRCA2 exons 15 to 26 in Hap1 cells | `viability` | no | 6959 | saturation genome editing at the endogenous locus in LIG4-knockout HAP1 cells; day 4 vs day 14 survival — **cell line HAP1** | CC0 | yes, text/csv (573 kB) | scoreSet.shortDescription: "SGE CRISPR-Cas9 based knock-in assay in exons 15 to 26 of BRCA2 for human HAP1 cells" |
| `urn_mavedb_00001242-a-1` | Scores from sGE of BRCA2 exons 15–26 in humanized mouse embryonic stem | `viability` | no | 6545 | saturation genome editing in a humanized mouse embryonic stem cell line carrying one copy of human BRCA2; day 3 vs day 14 — **cell line PL2F7 mouse ES (humanised BRCA2)** | CC0 | yes, text/csv (541 kB) | experiment.methodText: "A cell survival assay was used to measure _BRCA2_ essentiality. A mouse ES cell line expressing a single copy of human _BRCA2_ was transfected with sgRNA-Cas9 plasmids and an ssODN oligonucleotide library." |
| `urn_mavedb_00001263-a-2` | Saturation Genome Editing of BRCA2 scores | `viability` | no | 871 | saturation genome editing in HAP1 cells, SNVs and 3-bp deletions, negative-binomial model over time points — **cell line HAP1** | CC0 | yes, text/csv (85 kB) | scoreSet.shortDescription: "We used saturation genome editing to measure the effect of SNVs and 3-base pair deletions on BRCA2-dependent HAP1 cell survival" |
| `urn_mavedb_00001268-0-1` | Global scores from saturation mutagenesis of BRCA2 exon 13 | `viability` | no | 252 | saturation genome editing of BRCA2 exon 13 in humanised mouse embryonic stem cells (PL2F7); weighted mean of the three arms — **cell line PL2F7 mouse ES (humanised BRCA2)** | CC0 | yes, text/csv (17 kB) | scoreSet.shortDescription: "Saturation mutagenesis of BRCA2 exon 13 (weighted average of cisplatin, olaparib, and control assays)" |
| `urn_mavedb_00001268-a-1` | Scores from SGE of BRCA2 exon 13 with cisplatin drug selection | `viability` | no | 252 | saturation genome editing of BRCA2 exon 13 in humanised mouse embryonic stem cells (PL2F7); cisplatin selection — **cell line PL2F7 mouse ES (humanised BRCA2)** | CC0 | yes, text/csv (17 kB) | scoreSet.shortDescription: "Saturation mutagenesis of BRCA2 exon 13 with cisplatin drug selection" |
| `urn_mavedb_00001268-b-1` | Scores from SGE of BRCA2 exon 13 with olaparib drug selection | `viability` | no | 252 | saturation genome editing of BRCA2 exon 13 in humanised mouse embryonic stem cells (PL2F7); olaparib selection — **cell line PL2F7 mouse ES (humanised BRCA2)** | CC0 | yes, text/csv (17 kB) | scoreSet.shortDescription: "Scores from SGE of BRCA2 exon 13 with olaparib drug selection" |
| `urn_mavedb_00001268-c-1` | Scores from SGE of BRCA2 exon 13 | `viability` | no | 252 | saturation genome editing of BRCA2 exon 13 in humanised mouse embryonic stem cells (PL2F7); no drug (DMSO) — **cell line PL2F7 mouse ES (humanised BRCA2)** | CC0 | yes, text/csv (17 kB) | scoreSet.shortDescription: "Saturation mutagenesis of BRCA2 exon 13" |
| `urn_mavedb_00001279-a-1` | Scores from SGE of BRCA2 exons 15 to 26 in Hap1 cells | `viability` | YES | 6959 | same system as `urn_mavedb_00001225-a-1` — **cell line HAP1** | CC0 | yes, text/csv (489 kB) | same field and sentence as `urn_mavedb_00001225-a-1` |

<details><summary>BRCA2: titles, publications, caveats</summary>

- **`urn_mavedb_00001223-a-1`** — Scores from saturation prime editing essentiality screen of BRCA2 in locally haploidized HEK293T cells. Saturation variant interpretation using CRISPR prime editing. doi:10.1038/s41587-021-01201-1 [year 2022]
  - caveats: Only 420 variants. The record itself notes wild-type alleles depleted between time points (incomplete prime editing), so scores are noisier than the SGE sets.
- **`urn_mavedb_00001224-a-1`** — Scores from arrayed screen of BRCA2 homology directed repair function in VC-8 cells. Functional analysis and clinical classification of 462 germline BRCA2 missense variants affecting the DNA binding domain. doi:10.1016/j.ajhg.2024.02.002 [year 2024]
  - held at `C:\Temp\ffff-cases\mave_scores\urn_mavedb_00001224-a-1.csv`
  - caveats: Arrayed, one variant per well: 462 DNA-binding-domain missense variants only. Non-human host cell.
- **`urn_mavedb_00001225-a-1`** — Scores from sGE of BRCA2 exons 15 to 26 in Hap1 cells. Functional evaluation and clinical classification of BRCA2 variants. doi:10.1038/s41586-024-08388-8 [year 2025]
  - caveats: Exons 15-26 (DNA-binding domain, residues ~2479-3216) only, and nucleotide-level, so only one-nucleotide-reachable amino-acid changes are present (150 of 380 ref->alt pairs, per our u22 unit). 00001225-a-1 and 00001279-a-1 are the SAME 6,959 Huang 2025 measurements deposited twice under different target naming - fetch one, not both.
- **`urn_mavedb_00001242-a-1`** — Scores from sGE of BRCA2 exons 15–26 in humanized mouse embryonic stem cells. Saturation genome editing-based clinical classification of BRCA2 variants. doi:10.1038/s41586-024-08349-1 [year 2025]
  - caveats: Mouse host cell; exons 15-26. Independent of the HAP1 set, so it is the cheapest cross-system check on a BRCA2 call.
- **`urn_mavedb_00001263-a-2`** — Saturation Genome Editing of BRCA2 scores. not stated in the MaveDB record
  - caveats: 871 variants, region not stated in the record; no publication identifier attached. Includes 3-bp deletions, which do not fit the one-position ref/alt schema.
- **`urn_mavedb_00001268-0-1`** — Global scores from saturation mutagenesis of BRCA2 exon 13. Saturation genome editing of 11 codons and exon 13 of BRCA2 coupled with chemotherapeutic drug response accurately determines pathogenicity of variants. doi:10.1371/journal.pgen.1010940 [year 2023]
  - caveats: 252 variants, exon 13 only. The drug arms measure sensitivity to a PARP inhibitor or a crosslinker, not baseline essentiality.
- **`urn_mavedb_00001268-a-1`** — Scores from SGE of BRCA2 exon 13 with cisplatin drug selection. Saturation genome editing of 11 codons and exon 13 of BRCA2 coupled with chemotherapeutic drug response accurately determines pathogenicity of variants. doi:10.1371/journal.pgen.1010940 [year 2023]
  - caveats: 252 variants, exon 13 only. The drug arms measure sensitivity to a PARP inhibitor or a crosslinker, not baseline essentiality.
- **`urn_mavedb_00001268-b-1`** — Scores from SGE of BRCA2 exon 13 with olaparib drug selection. Saturation genome editing of 11 codons and exon 13 of BRCA2 coupled with chemotherapeutic drug response accurately determines pathogenicity of variants. doi:10.1371/journal.pgen.1010940 [year 2023]
  - caveats: 252 variants, exon 13 only. The drug arms measure sensitivity to a PARP inhibitor or a crosslinker, not baseline essentiality.
- **`urn_mavedb_00001268-c-1`** — Scores from SGE of BRCA2 exon 13. Saturation genome editing of 11 codons and exon 13 of BRCA2 coupled with chemotherapeutic drug response accurately determines pathogenicity of variants. doi:10.1371/journal.pgen.1010940 [year 2023]
  - caveats: 252 variants, exon 13 only. The drug arms measure sensitivity to a PARP inhibitor or a crosslinker, not baseline essentiality.
- **`urn_mavedb_00001279-a-1`** — Scores from SGE of BRCA2 exons 15 to 26 in Hap1 cells. Functional evaluation and clinical classification of BRCA2 variants. doi:10.1038/s41586-024-08388-8 [year 2025]
  - held at `C:\Temp\ffff-dms\brca2-sge-hap1\mavedb_00001279-a-1_scores.csv`
  - caveats: Exons 15-26 (DNA-binding domain, residues ~2479-3216) only, and nucleotide-level, so only one-nucleotide-reachable amino-acid changes are present (150 of 380 ref->alt pairs, per our u22 unit). 00001225-a-1 and 00001279-a-1 are the SAME 6,959 Huang 2025 measurements deposited twice under different target naming - fetch one, not both.

</details>


## ELOF1

Held. One set, domain-only, in yeast.

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00000793-a-1` | ELOF1 Transcription elongation factor 1 domainome 1.0 | `abundance` | YES | 1541 | aPCA: domain fused to a DHFR fragment in Saccharomyces cerevisiae; unstable domains are degraded and the yeast grows slower (ELOF1 Transcription elongation factor 1 domain) | CC0 | yes, text/csv (158 kB) | experiment.abstractText: "This study measured the stability of the Transcription elongation factor 1 domain in ELOF1 using a DHFR protein-fragment complementation assay that couples the cellular abundance of the target protein expressed in yeast to yeast growth." |

<details><summary>ELOF1: titles, publications, caveats</summary>

- **`urn_mavedb_00000793-a-1`** — ELOF1 Transcription elongation factor 1 domainome 1.0. Site saturation mutagenesis of 500 human protein domains reveals the contribution of protein destabilization to genetic disease doi:10.1101/2024.04.26.591310 [year 2024]
  - held at `C:\Temp\ffff-dms\elof1-domainome\mavedb_00000793-a-1_scores.csv`
  - caveats: Isolated domain in yeast, not the full-length protein in human cells: a change outside the domain cannot be measured and a destabilising change may behave differently in context. Study identifier P60002_PF05129_3.

</details>


## ERBB2

We hold the activity half of the LABEL-seq pair and not the abundance half, which is the single most consequential gap in the box for task 3.

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00000051-b-1` | Helix region of ErbB2 | `other:membrane_insertion` | no | 480 | dsTbL (TOXCAT-beta-lactamase) screen of the ERBB2 transmembrane helix in the Escherichia coli inner membrane | CC0 | yes, text/csv (51 kB) | experiment.abstractText: "The experiment links the insertion and self-association property of the tested region to the survive of bacteria" |
| `urn_mavedb_00001309-0-1` | ERBB2 abundance — baseline (standardized) | `abundance` | no | 10699 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: baseline (standardized scale) | CC0 | yes, text/csv (1.4 MB) | experiment.abstractText: "a barcode-sequencing assay that converts protein abundance into a sequencing-based readout in human cells" |
| `urn_mavedb_00001309-0-2` | ERBB2 activity — baseline (standardized) | `activity` | no | 11142 | LABEL-seq in human cells: MAPK pathway activity read as the ratio of barcode enrichment by phosphorylated versus unphosphorylated tdMCP-ERK2; condition: baseline (standardized scale) | CC0 | yes, text/csv (1.4 MB) | experiment.abstractText: "a barcode-sequencing assay that converts MAPK pathway activity (ERK2 phosphorylation) into a sequencing-based readout in human cells" |
| `urn_mavedb_00001309-a-1` | ERBB2 abundance — baseline | `abundance` | no | 10699 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: baseline | CC0 | yes, text/csv (1.7 MB) | same field and sentence as `urn_mavedb_00001309-0-1` |
| `urn_mavedb_00001309-b-1` | ERBB2 activity — baseline | `activity` | YES | 11142 | LABEL-seq in human cells: MAPK pathway activity read as the ratio of barcode enrichment by phosphorylated versus unphosphorylated tdMCP-ERK2; condition: baseline | CC0 | yes, text/csv (1.7 MB) | same field and sentence as `urn_mavedb_00001309-0-2` |

<details><summary>ERBB2: titles, publications, caveats</summary>

- **`urn_mavedb_00000051-b-1`** — Helix region of ErbB2. Mutational scanning reveals the determinants of protein insertion and association energetics in the plasma membrane. doi:10.7554/eLife.12125 [year 2016]
  - caveats: 24 residues only (ERBB2 651-674), measured in bacteria, not human cells. ProteinGym files the same data under coarse_selection_type=Expression.
- **`urn_mavedb_00001309-0-1`** — ERBB2 abundance — baseline (standardized). Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the STANDARDIZED version (score divided by a per-replicate standard-curve slope); calibrated=true, and it is the same measurement as the paired raw set, not an independent one.
- **`urn_mavedb_00001309-0-2`** — ERBB2 activity — baseline (standardized). Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the STANDARDIZED version (score divided by a per-replicate standard-curve slope); calibrated=true, and it is the same measurement as the paired raw set, not an independent one.
- **`urn_mavedb_00001309-a-1`** — ERBB2 abundance — baseline. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data.
- **`urn_mavedb_00001309-b-1`** — ERBB2 activity — baseline. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - held at `C:\Temp\ffff-dms\erbb2-labelseq\mavedb_00001309-b-1_scores.csv`
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data.

</details>


## HNRNPU

Nothing held. One set, domain-only, in yeast. Numbering caveat applies (Q00839 canonical versus our Q00839-2).

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00000852-a-1` | HNRNPU SAP domain domainome 1.0 | `abundance` | no | 821 | aPCA: domain fused to a DHFR fragment in Saccharomyces cerevisiae; unstable domains are degraded and the yeast grows slower (HNRNPU SAP domain) | CC0 | yes, text/csv (82 kB) | experiment.abstractText: "This study measured the stability of the SAP domain in HNRNPU using a DHFR protein-fragment complementation assay that couples the cellular abundance of the target protein expressed in yeast to yeast growth." |

<details><summary>HNRNPU: titles, publications, caveats</summary>

- **`urn_mavedb_00000852-a-1`** — HNRNPU SAP domain domainome 1.0. Site saturation mutagenesis of 500 human protein domains reveals the contribution of protein destabilization to genetic disease doi:10.1101/2024.04.26.591310 [year 2024]
  - caveats: Isolated domain in yeast, not the full-length protein in human cells: a change outside the domain cannot be measured and a destabilising change may behave differently in context. Study identifier Q00839_PF02037_6 is built on UniProt Q00839 (canonical); our screen numbers HNRNPU against Q00839-2, so the offset MUST be checked before joining.

</details>


## HRAS

Nothing held. Four score sets from one 2017 study, differing only in which of RAS's two regulators is present, and that difference is itself the point. A RAS protein is a switch: it is ON when guanosine triphosphate (GTP) is bound and OFF when the terminal phosphate has been cut off, leaving guanosine diphosphate (GDP). A GAP (GTPase-activating protein) speeds up that cutting, so a GAP switches RAS off; a GEF (guanine-nucleotide exchange factor) pries the GDP out so fresh GTP can bind, so a GEF switches RAS on. With no GAP present, RAS stays loaded and even a weakened variant can look active; with the GAP present, the same variant can read as dead. So the four arms together measure which step of the cycle a change broke, which is the stepwise logic D-044 wants, inside a single assay.

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00000057-a-1` | Unregulated-Ras | `activity` | no | 3300 | bacterial two-hybrid in Escherichia coli; GTP-loaded HRAS binding to the C-RAF (RAF1) RAS-binding domain drives an antibiotic-resistance gene. Context: no GAP and no GEF present (intrinsic switch) | CC0 | yes, text/csv (219 kB) | scoreSet.shortDescription: "Selection result of Ras mutants expressed without the GAP or the GEF" |
| `urn_mavedb_00000057-b-1` | Attenuated-Ras | `activity` | no | 3300 | bacterial two-hybrid in Escherichia coli; GTP-loaded HRAS binding to the C-RAF (RAF1) RAS-binding domain drives an antibiotic-resistance gene. Context: GAP present, GEF absent | CC0 | yes, text/csv (219 kB) | scoreSet.shortDescription: "Selection result of Ras mutants expressed in the presence of the GAP, but without the GEF" |
| `urn_mavedb_00000057-c-1` | Regulated-Ras | `activity` | no | 3300 | bacterial two-hybrid in Escherichia coli; GTP-loaded HRAS binding to the C-RAF (RAF1) RAS-binding domain drives an antibiotic-resistance gene. Context: both GAP and GEF present (closest to the regulated cycle) | CC0 | yes, text/csv (216 kB) | scoreSet.shortDescription: "In the presence of a GAP and a GEF, selection result on the mutated H-Ras." |
| `urn_mavedb_00000057-d-1` | G12V mutated Ras | `activity` | no | 3300 | bacterial two-hybrid in Escherichia coli; GTP-loaded HRAS binding to the C-RAF (RAF1) RAS-binding domain drives an antibiotic-resistance gene. Context: oncogenic G12V background, no GAP or GEF | CC0 | yes, text/csv (256 kB) | scoreSet.shortDescription: "Selection on the oncogenic G12V mutated type of Ras" |

<details><summary>HRAS: titles, publications, caveats</summary>

- **`urn_mavedb_00000057-a-1`** — Unregulated-Ras. Deconstruction of the Ras switching cycle through saturation mutagenesis. doi:10.7554/eLife.27810 [year 2017]
  - caveats: The signal needs BOTH nucleotide loading and RAF1 binding, so it reports effector-competent activity rather than a pure interface; it is not separable into abundance and binding. ProteinGym files it as coarse_selection_type=Activity, selection_assay 'C-Raf binding and GEF'. Residues 2-166 in three sub-libraries.
- **`urn_mavedb_00000057-b-1`** — Attenuated-Ras. Deconstruction of the Ras switching cycle through saturation mutagenesis. doi:10.7554/eLife.27810 [year 2017]
  - caveats: The signal needs BOTH nucleotide loading and RAF1 binding, so it reports effector-competent activity rather than a pure interface; it is not separable into abundance and binding. ProteinGym files it as coarse_selection_type=Activity, selection_assay 'C-Raf binding and GEF'. Residues 2-166 in three sub-libraries.
- **`urn_mavedb_00000057-c-1`** — Regulated-Ras. Deconstruction of the Ras switching cycle through saturation mutagenesis. doi:10.7554/eLife.27810 [year 2017]
  - caveats: The signal needs BOTH nucleotide loading and RAF1 binding, so it reports effector-competent activity rather than a pure interface; it is not separable into abundance and binding. ProteinGym files it as coarse_selection_type=Activity, selection_assay 'C-Raf binding and GEF'. Residues 2-166 in three sub-libraries.
- **`urn_mavedb_00000057-d-1`** — G12V mutated Ras. Deconstruction of the Ras switching cycle through saturation mutagenesis. doi:10.7554/eLife.27810 [year 2017]
  - caveats: The signal needs BOTH nucleotide loading and RAF1 binding, so it reports effector-competent activity rather than a pure interface; it is not separable into abundance and binding. ProteinGym files it as coarse_selection_type=Activity, selection_assay 'C-Raf binding and GEF'. Residues 2-166 in three sub-libraries.

</details>


## KRAS

**The partners, and why each one is a different question.** RAF1 (also called C-RAF) is the kinase that starts the MAPK cascade, so losing the RAF1 interface silences growth signalling; RALGDS and PIK3CG are two other effectors, so comparing them tells you whether one surface or the whole effector face was lost; SOS1 is the exchange factor that loads KRAS with GTP, so losing SOS1 binding is an upstream defect rather than a downstream one; and LZTR1 is the substrate adaptor of a cullin-3 ubiquitin ligase that tags RAS for destruction, so losing LZTR1 binding should RAISE abundance instead of lowering activity. D-027's point - every tested partner lost at once WITH normal abundance means a nucleotide or cofactor defect, not a lost interface - only works if several partners are bought, which is why the per-partner sets matter more than their row counts suggest.

KRAS is the best-covered gene in the box and already classified in `disease/kras_measured_mechanism.csv`. What is still missing is narrow and specific: the LZTR1 binding set, and mutagenesis blocks 2 and 3 of each ddPCA binding partner (we hold block 1 only, so the residues covered by the other two blocks have no interface measurement). The VarChAMP imaging sets declare KRAS as a target but contain no KRAS rows.

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00000115-a-1` | binding free energy changes of KRAS-DARPin K55 interaction | `other:darpin_binding` | no | 3553 | bindingPCA in Saccharomyces cerevisiae against an engineered DARPin (K27 or K55) | CC0 | yes, text/csv (243 kB) | scoreSet.title: "binding free energy changes of KRAS-DARPin K55 interaction" |
| `urn_mavedb_00000115-a-10` | binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block3 | `other:darpin_binding` | no | 4515 | same system as `urn_mavedb_00000115-a-1` | CC0 | yes, text/csv (466 kB) | scoreSet.title: "binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block3" |
| `urn_mavedb_00000115-a-11` | binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block2 | `other:darpin_binding` | no | 8666 | same system as `urn_mavedb_00000115-a-1` | CC0 | yes, text/csv (764 kB) | scoreSet.title: "binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block2" |
| `urn_mavedb_00000115-a-12` | binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block1 | `other:darpin_binding` | no | 14859 | same system as `urn_mavedb_00000115-a-1` | CC0 | yes, text/csv (1.5 MB) | scoreSet.title: "binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block1" |
| `urn_mavedb_00000115-a-13` | binding fitness from KRAS-SOS1 bindingPCA of KRAS block3 | `binding:SOS1` | no | 3361 | bindingPCA in Saccharomyces cerevisiae against the SOS1 RAS-binding domain | CC0 | yes, text/csv (345 kB) | scoreSet.title: "binding fitness from KRAS-SOS1 bindingPCA of KRAS block3" |
| `urn_mavedb_00000115-a-14` | binding fitness from KRAS-SOS1 bindingPCA of KRAS block2 | `binding:SOS1` | no | 5949 | same system as `urn_mavedb_00000115-a-13` | CC0 | yes, text/csv (607 kB) | scoreSet.title: "binding fitness from KRAS-SOS1 bindingPCA of KRAS block2" |
| `urn_mavedb_00000115-a-15` | binding fitness from KRAS-SOS1 bindingPCA of KRAS block1 | `binding:SOS1` | YES | 12637 | same system as `urn_mavedb_00000115-a-13` | CC0 | yes, text/csv (1.3 MB) | scoreSet.title: "binding fitness from KRAS-SOS1 bindingPCA of KRAS block1" |
| `urn_mavedb_00000115-a-16` | binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block3 | `binding:PIK3CG` | no | 3833 | bindingPCA in Saccharomyces cerevisiae against the PIK3CG RAS-binding domain | CC0 | yes, text/csv (394 kB) | scoreSet.title: "binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block3" |
| `urn_mavedb_00000115-a-17` | binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block2 | `binding:PIK3CG` | no | 6893 | same system as `urn_mavedb_00000115-a-16` | CC0 | yes, text/csv (704 kB) | scoreSet.title: "binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block2" |
| `urn_mavedb_00000115-a-18` | binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block1 | `binding:PIK3CG` | no | 11096 | same system as `urn_mavedb_00000115-a-16` | CC0 | yes, text/csv (1.1 MB) | scoreSet.title: "binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block1" |
| `urn_mavedb_00000115-a-19` | binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block3 | `binding:RALGDS` | no | 3351 | bindingPCA in Saccharomyces cerevisiae against the RALGDS RAS-binding domain | CC0 | yes, text/csv (346 kB) | scoreSet.title: "binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block3" |
| `urn_mavedb_00000115-a-2` | binding free energy changes of KRAS-DARPin K27 interaction | `other:darpin_binding` | no | 3553 | same system as `urn_mavedb_00000115-a-1` | CC0 | yes, text/csv (243 kB) | scoreSet.title: "binding free energy changes of KRAS-DARPin K27 interaction" |
| `urn_mavedb_00000115-a-20` | binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block2 | `binding:RALGDS` | no | 5606 | same system as `urn_mavedb_00000115-a-19` | CC0 | yes, text/csv (573 kB) | scoreSet.title: "binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block2" |
| `urn_mavedb_00000115-a-21` | binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block1 | `binding:RALGDS` | YES | 13676 | same system as `urn_mavedb_00000115-a-19` | CC0 | yes, text/csv (1.4 MB) | scoreSet.title: "binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block1" |
| `urn_mavedb_00000115-a-22` | binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block1 | `binding:RAF1` | YES | 14044 | bindingPCA in Saccharomyces cerevisiae against the RAF1 RAS-binding domain | CC0 | yes, text/csv (1.4 MB) | scoreSet.title: "binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block1" |
| `urn_mavedb_00000115-a-23` | abundance fitness from abundancePCA of KRAS block1 | `abundance` | no | 13845 | abundancePCA (DHFR complementation) in Saccharomyces cerevisiae; mutagenesis block 1 of KRAS | CC0 | yes, text/csv (1.4 MB) | scoreSet.title: "abundance fitness from abundancePCA of KRAS block1" |
| `urn_mavedb_00000115-a-24` | binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block3 | `binding:RAF1` | no | 5163 | same system as `urn_mavedb_00000115-a-22` | CC0 | yes, text/csv (534 kB) | scoreSet.title: "binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block3" |
| `urn_mavedb_00000115-a-25` | binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block2 | `binding:RAF1` | no | 7459 | same system as `urn_mavedb_00000115-a-22` | CC0 | yes, text/csv (766 kB) | scoreSet.title: "binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block2" |
| `urn_mavedb_00000115-a-26` | binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block1 | `other:darpin_binding` | no | 12607 | same system as `urn_mavedb_00000115-a-1` | CC0 | yes, text/csv (1.3 MB) | scoreSet.title: "binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block1" |
| `urn_mavedb_00000115-a-27` | abundance fitness from abundancePCA of KRAS block2 | `abundance` | no | 8912 | abundancePCA (DHFR complementation) in Saccharomyces cerevisiae; mutagenesis block 2 of KRAS | CC0 | yes, text/csv (909 kB) | scoreSet.title: "abundance fitness from abundancePCA of KRAS block2" |
| `urn_mavedb_00000115-a-28` | abundance fitness from abundancePCA of KRAS block3 | `abundance` | no | 4695 | abundancePCA (DHFR complementation) in Saccharomyces cerevisiae; mutagenesis block 3 of KRAS | CC0 | yes, text/csv (481 kB) | scoreSet.title: "abundance fitness from abundancePCA of KRAS block3" |
| `urn_mavedb_00000115-a-3` | binding free energy changes of KRAS-SOS1 interaction | `binding:SOS1` | no | 3553 | same system as `urn_mavedb_00000115-a-13` | CC0 | yes, text/csv (237 kB) | scoreSet.title: "binding free energy changes of KRAS-SOS1 interaction" |
| `urn_mavedb_00000115-a-4` | binding free energy changes of KRAS-PIK3CGRBD interaction | `binding:PIK3CG` | no | 3553 | same system as `urn_mavedb_00000115-a-16` | CC0 | yes, text/csv (239 kB) | scoreSet.title: "binding free energy changes of KRAS-PIK3CGRBD interaction" |
| `urn_mavedb_00000115-a-5` | binding free energy changes of KRAS-RALGDSRBD interaction | `binding:RALGDS` | no | 3553 | same system as `urn_mavedb_00000115-a-19` | CC0 | yes, text/csv (238 kB) | scoreSet.title: "binding free energy changes of KRAS-RALGDSRBD interaction" |
| `urn_mavedb_00000115-a-6` | binding free energy changes of KRAS-RAF1RBD interaction | `binding:RAF1` | no | 3553 | same system as `urn_mavedb_00000115-a-22` | CC0 | yes, text/csv (243 kB) | scoreSet.title: "binding free energy changes of KRAS-RAF1RBD interaction" |
| `urn_mavedb_00000115-a-7` | folding free energy changes of KRAS in abundancePCA | `abundance` | no | 3553 | abundancePCA in yeast, fitted to folding free energies (kcal/mol) with MoChI | CC0 | yes, text/csv (243 kB) | scoreSet.title: "folding free energy changes of KRAS in abundancePCA" |
| `urn_mavedb_00000115-a-8` | binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block3 | `other:darpin_binding` | no | 4970 | same system as `urn_mavedb_00000115-a-1` | CC0 | yes, text/csv (508 kB) | scoreSet.title: "binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block3" |
| `urn_mavedb_00000115-a-9` | binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block2 | `other:darpin_binding` | no | 8657 | same system as `urn_mavedb_00000115-a-1` | CC0 | yes, text/csv (878 kB) | scoreSet.title: "binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block2" |
| `urn_mavedb_00001237-a-1` | VarChAMP_Imaging_Localization_May_2025 | `localisation` | no | 430 | mNeonGreen-tagged variant expressed from a lentiviral construct in U2OS cells, imaged by fluorescence microscopy, CellProfiler morphological profiles of the protein channel — **cell line U2OS** | CC0 | yes, text/csv (33 kB) | experiment.abstractText: "This study measured protein subcellular localization and abundance, and cell morphological changes using fluorescence microscopy." |
| `urn_mavedb_00001237-a-2` | VarChAMP_Imaging_Morphological_Change_May_2025 | `other:cell_morphology` | no | 430 | same U2OS imaging experiment, CellProfiler profiles of the DNA, AGP and mitochondria channels — **cell line U2OS** | CC0 | yes, text/csv (33 kB) | scoreSet.shortDescription: "Cell morphological changes from images of cells." |
| `urn_mavedb_00001302-0-1` | KRAS abundance — SOS1 activation (standardized) | `abundance` | no | 4053 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: with SOS1 activation (standardized scale) | CC0 | yes, text/csv (518 kB) | experiment.abstractText: "a barcode-sequencing assay that converts protein abundance into a sequencing-based readout in human cells" |
| `urn_mavedb_00001302-0-2` | KRAS abundance — LZTR1ko (standardized) | `abundance` | no | 4056 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: in LZTR1 knockout cells (standardized scale) | CC0 | yes, text/csv (518 kB) | same field and sentence as `urn_mavedb_00001302-0-1` |
| `urn_mavedb_00001302-0-3` | KRAS abundance — SOS1 activation in LZTR1ko (standardized) | `abundance` | no | 4056 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: with SOS1 activation in LZTR1 knockout cells (standardized scale) | CC0 | yes, text/csv (518 kB) | same field and sentence as `urn_mavedb_00001302-0-1` |
| `urn_mavedb_00001302-0-4` | KRAS abundance — baseline (standardized) | `abundance` | no | 4117 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: baseline (standardized scale) | CC0 | yes, text/csv (526 kB) | same field and sentence as `urn_mavedb_00001302-0-1` |
| `urn_mavedb_00001302-0-5` | KRAS activity — SOS1 activation (standardized) | `activity` | no | 4138 | LABEL-seq in human cells: MAPK pathway activity read as the ratio of barcode enrichment by phosphorylated versus unphosphorylated tdMCP-ERK2; condition: with SOS1 activation (standardized scale) | CC0 | yes, text/csv (520 kB) | experiment.abstractText: "a barcode-sequencing assay that converts MAPK pathway activity (ERK2 phosphorylation) into a sequencing-based readout in human cells" |
| `urn_mavedb_00001302-0-6` | KRAS activity — DMSO (standardized) | `activity` | no | 4140 | LABEL-seq in human cells: MAPK pathway activity read as the ratio of barcode enrichment by phosphorylated versus unphosphorylated tdMCP-ERK2; condition: under vehicle (DMSO) (standardized scale) | CC0 | yes, text/csv (523 kB) | same field and sentence as `urn_mavedb_00001302-0-5` |
| `urn_mavedb_00001302-a-1` | KRAS abundance — SOS1 activation | `abundance` | no | 4053 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: with SOS1 activation | CC0 | yes, text/csv (618 kB) | same field and sentence as `urn_mavedb_00001302-0-1` |
| `urn_mavedb_00001302-b-1` | KRAS abundance — LZTR1ko | `abundance` | no | 4056 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: in LZTR1 knockout cells | CC0 | yes, text/csv (619 kB) | same field and sentence as `urn_mavedb_00001302-0-1` |
| `urn_mavedb_00001302-c-1` | KRAS abundance — SOS1 activation in LZTR1ko | `abundance` | no | 4056 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: with SOS1 activation in LZTR1 knockout cells | CC0 | yes, text/csv (619 kB) | same field and sentence as `urn_mavedb_00001302-0-1` |
| `urn_mavedb_00001302-d-1` | KRAS abundance — baseline | `abundance` | YES | 4117 | LABEL-seq in human cells: protein abundance read as the ratio of circular-RNA barcode enrichment by a tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein; condition: baseline | CC0 | yes, text/csv (630 kB) | same field and sentence as `urn_mavedb_00001302-0-1` |
| `urn_mavedb_00001302-e-1` | KRAS activity — SOS1 activation | `activity` | YES | 4138 | LABEL-seq in human cells: MAPK pathway activity read as the ratio of barcode enrichment by phosphorylated versus unphosphorylated tdMCP-ERK2; condition: with SOS1 activation | CC0 | yes, text/csv (634 kB) | same field and sentence as `urn_mavedb_00001302-0-5` |
| `urn_mavedb_00001302-f-1` | KRAS activity — DMSO | `activity` | YES | 4140 | LABEL-seq in human cells: MAPK pathway activity read as the ratio of barcode enrichment by phosphorylated versus unphosphorylated tdMCP-ERK2; condition: under vehicle (DMSO) | CC0 | yes, text/csv (631 kB) | same field and sentence as `urn_mavedb_00001302-0-5` |
| `urn_mavedb_00001302-g-1` | KRAS LZTR1 interaction — LZTR1 binding | `binding:LZTR1` | no | 3688 | LABEL-seq in human cells: binding read as barcode enrichment of the variant co-expressed with Strep-tagged LZTR1; condition: baseline | CC0 | yes, text/csv (495 kB) | experiment.abstractText: "a barcode-sequencing assay that converts binding to LZTR1 into a sequencing-based readout in human cells" |

<details><summary>KRAS: titles, publications, caveats</summary>

- **`urn_mavedb_00000115-a-1`** — binding free energy changes of KRAS-DARPin K55 interaction. not stated in the MaveDB record
  - caveats: DARPins are designed proteins, not gene products, so this is not binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a physiological partner. Energies in kcal/mol; calibrated=true.
- **`urn_mavedb_00000115-a-10`** — binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block3. not stated in the MaveDB record
  - caveats: DARPins are designed proteins, not gene products, so this is not binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a physiological partner.
- **`urn_mavedb_00000115-a-11`** — binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block2. not stated in the MaveDB record
  - caveats: DARPins are designed proteins, not gene products, so this is not binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a physiological partner.
- **`urn_mavedb_00000115-a-12`** — binding fitness from KRAS-DARPin K27 bindingPCA of KRAS block1. not stated in the MaveDB record
  - caveats: DARPins are designed proteins, not gene products, so this is not binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a physiological partner.
- **`urn_mavedb_00000115-a-13`** — binding fitness from KRAS-SOS1 bindingPCA of KRAS block3. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-14`** — binding fitness from KRAS-SOS1 bindingPCA of KRAS block2. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-15`** — binding fitness from KRAS-SOS1 bindingPCA of KRAS block1. not stated in the MaveDB record
  - held at `C:\Temp\ffff-cases\mave_scores\urn_mavedb_00000115-a-15.csv`
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-16`** — binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block3. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-17`** — binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block2. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-18`** — binding fitness from KRAS-PIK3CGRDB bindingPCA of KRAS block1. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-19`** — binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block3. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-2`** — binding free energy changes of KRAS-DARPin K27 interaction. not stated in the MaveDB record
  - caveats: DARPins are designed proteins, not gene products, so this is not binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a physiological partner. Energies in kcal/mol; calibrated=true.
- **`urn_mavedb_00000115-a-20`** — binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block2. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-21`** — binding fitness from KRAS-RALGDSRDB bindingPCA of KRAS block1. not stated in the MaveDB record
  - held at `C:\Temp\ffff-cases\mave_scores\urn_mavedb_00000115-a-21.csv`
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-22`** — binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block1. not stated in the MaveDB record
  - held at `C:\Temp\ffff-cases\mave_scores\urn_mavedb_00000115-a-22.csv`
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-23`** — abundance fitness from abundancePCA of KRAS block1. not stated in the MaveDB record
  - caveats: One of three overlapping blocks; each block covers only part of KRAS 2-188, so block coverage must be checked before claiming a position is unmeasured. Library contains double mutants as well as singles.
- **`urn_mavedb_00000115-a-24`** — binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block3. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-25`** — binding fitness from KRAS-RAF1RDB bindingPCA of KRAS block2. not stated in the MaveDB record
  - caveats: Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover different parts of KRAS 2-188. Library includes double mutants.
- **`urn_mavedb_00000115-a-26`** — binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block1. not stated in the MaveDB record
  - caveats: DARPins are designed proteins, not gene products, so this is not binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a physiological partner.
- **`urn_mavedb_00000115-a-27`** — abundance fitness from abundancePCA of KRAS block2. not stated in the MaveDB record
  - caveats: One of three overlapping blocks; each block covers only part of KRAS 2-188, so block coverage must be checked before claiming a position is unmeasured. Library contains double mutants as well as singles.
- **`urn_mavedb_00000115-a-28`** — abundance fitness from abundancePCA of KRAS block3. not stated in the MaveDB record
  - caveats: One of three overlapping blocks; each block covers only part of KRAS 2-188, so block coverage must be checked before claiming a position is unmeasured. Library contains double mutants as well as singles.
- **`urn_mavedb_00000115-a-3`** — binding free energy changes of KRAS-SOS1 interaction. not stated in the MaveDB record
  - caveats: Values are inferred binding free energies in kcal/mol (calibrated=true), covering one shared set of single mutants.
- **`urn_mavedb_00000115-a-4`** — binding free energy changes of KRAS-PIK3CGRBD interaction. not stated in the MaveDB record
  - caveats: Values are inferred binding free energies in kcal/mol (calibrated=true), covering one shared set of single mutants.
- **`urn_mavedb_00000115-a-5`** — binding free energy changes of KRAS-RALGDSRBD interaction. not stated in the MaveDB record
  - caveats: Values are inferred binding free energies in kcal/mol (calibrated=true), covering one shared set of single mutants.
- **`urn_mavedb_00000115-a-6`** — binding free energy changes of KRAS-RAF1RBD interaction. not stated in the MaveDB record
  - caveats: Values are inferred binding free energies in kcal/mol (calibrated=true), covering one shared set of single mutants.
- **`urn_mavedb_00000115-a-7`** — folding free energy changes of KRAS in abundancePCA. not stated in the MaveDB record
  - caveats: Values are inferred folding free energies in kcal/mol, not raw fitness; calibrated=true. Fitted from double-mutant genetic interactions.
- **`urn_mavedb_00000115-a-8`** — binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block3. not stated in the MaveDB record
  - caveats: DARPins are designed proteins, not gene products, so this is not binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a physiological partner.
- **`urn_mavedb_00000115-a-9`** — binding fitness from KRAS-DARPin K55 bindingPCA of KRAS block2. not stated in the MaveDB record
  - caveats: DARPins are designed proteins, not gene products, so this is not binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a physiological partner.
- **`urn_mavedb_00001237-a-1`** — VarChAMP_Imaging_Localization_May_2025. not stated in the MaveDB record
  - caveats: THE ONLY localisation readout in MaveDB for any of the 47 genes. The record declares 28 target genes including KRAS and NF2, but the scores file (430 rows, read by header-only probe on 2026-12-01) contains rows for 24 genes and NONE for KRAS or NF2; of our 47 only BRCA1 is present, with 42 rows. hgvs_pro is 'NA' on every row and variants are given as gene-prefixed nucleotide HGVS (e.g. BRCA1:n.346G>A), so the amino-acid change must come from the mapped variants endpoint or from translating against the stated transcript - an unverified join otherwise. The score column is a mislocalisation distance with a boolean Mislocalization_hit, so higher means more abnormal.
- **`urn_mavedb_00001237-a-2`** — VarChAMP_Imaging_Morphological_Change_May_2025. not stated in the MaveDB record
  - caveats: Same 430 rows and the same gene coverage as 00001237-a-1: BRCA1 only among our 47, no KRAS or NF2 rows. hgvs_pro is 'NA' on every row.
- **`urn_mavedb_00001302-0-1`** — KRAS abundance — SOS1 activation (standardized). Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the STANDARDIZED version (score divided by a per-replicate standard-curve slope); calibrated=true, and it is the same measurement as the paired raw set, not an independent one.
- **`urn_mavedb_00001302-0-2`** — KRAS abundance — LZTR1ko (standardized). Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the STANDARDIZED version (score divided by a per-replicate standard-curve slope); calibrated=true, and it is the same measurement as the paired raw set, not an independent one.
- **`urn_mavedb_00001302-0-3`** — KRAS abundance — SOS1 activation in LZTR1ko (standardized). Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the STANDARDIZED version (score divided by a per-replicate standard-curve slope); calibrated=true, and it is the same measurement as the paired raw set, not an independent one.
- **`urn_mavedb_00001302-0-4`** — KRAS abundance — baseline (standardized). Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the STANDARDIZED version (score divided by a per-replicate standard-curve slope); calibrated=true, and it is the same measurement as the paired raw set, not an independent one.
- **`urn_mavedb_00001302-0-5`** — KRAS activity — SOS1 activation (standardized). Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the STANDARDIZED version (score divided by a per-replicate standard-curve slope); calibrated=true, and it is the same measurement as the paired raw set, not an independent one.
- **`urn_mavedb_00001302-0-6`** — KRAS activity — DMSO (standardized). Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the STANDARDIZED version (score divided by a per-replicate standard-curve slope); calibrated=true, and it is the same measurement as the paired raw set, not an independent one.
- **`urn_mavedb_00001302-a-1`** — KRAS abundance — SOS1 activation. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data.
- **`urn_mavedb_00001302-b-1`** — KRAS abundance — LZTR1ko. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data.
- **`urn_mavedb_00001302-c-1`** — KRAS abundance — SOS1 activation in LZTR1ko. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data.
- **`urn_mavedb_00001302-d-1`** — KRAS abundance — baseline. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - held at `C:\Temp\ffff-dms\kras-labelseq\mavedb_00001302-d-1_abundance.csv`
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data.
- **`urn_mavedb_00001302-e-1`** — KRAS activity — SOS1 activation. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - held at `C:\Temp\ffff-cases\mave_scores\urn_mavedb_00001302-e-1.csv`
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data.
- **`urn_mavedb_00001302-f-1`** — KRAS activity — DMSO. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - held at `C:\Temp\ffff-dms\kras-labelseq\mavedb_00001302-f-1_scores.csv`
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data.
- **`urn_mavedb_00001302-g-1`** — KRAS LZTR1 interaction — LZTR1 binding. Massively scaled variant effect mapping across the MAPK pathway reveals the importance of molecular and cellular context doi:10.64898/2026.10.04.756099 [year 2026]
  - caveats: The record says 'in human cells' and never names the line, so cell_line is left empty rather than guessed. 3 biological replicates (2 for the interaction assay); every library carries spiked BRAF standard-curve variants, and empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. This is the raw WT-relative version; the paired -0-* set is the standardized rescaling of the same data. LZTR1 is the substrate adaptor of a cullin-3 ubiquitin ligase that degrades RAS, so losing LZTR1 binding should RAISE abundance - the opposite sign from losing an effector interface, which is what makes this set worth buying.

</details>


## NF2

**NF2 has no usable rows.** `urn:mavedb:00001237-a-1` and `-a-2` declare NF2 as one of 28 target genes, which is why NF2 appears in this catalogue at all. The scores files (430 rows each, read by an HTTP header probe on 2026-12-01) contain rows for 24 genes and none at all for NF2. A separate hit, 'de novo designed protein NF2', is a designed artificial sequence whose label coincides with the symbol. So: no MaveDB measurement of a single NF2 amino-acid change exists as of the index read today, and no ProteinGym entry for MERL_HUMAN exists either. Treat NF2 as a gene with nothing.

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00001237-a-1` | VarChAMP_Imaging_Localization_May_2025 | `localisation` | no | 430 | mNeonGreen-tagged variant expressed from a lentiviral construct in U2OS cells, imaged by fluorescence microscopy, CellProfiler morphological profiles of the protein channel — **cell line U2OS** | CC0 | yes, text/csv (33 kB) | experiment.abstractText: "This study measured protein subcellular localization and abundance, and cell morphological changes using fluorescence microscopy." |
| `urn_mavedb_00001237-a-2` | VarChAMP_Imaging_Morphological_Change_May_2025 | `other:cell_morphology` | no | 430 | same U2OS imaging experiment, CellProfiler profiles of the DNA, AGP and mitochondria channels — **cell line U2OS** | CC0 | yes, text/csv (33 kB) | scoreSet.shortDescription: "Cell morphological changes from images of cells." |

<details><summary>NF2: titles, publications, caveats</summary>

- **`urn_mavedb_00001237-a-1`** — VarChAMP_Imaging_Localization_May_2025. not stated in the MaveDB record
  - caveats: THE ONLY localisation readout in MaveDB for any of the 47 genes. The record declares 28 target genes including KRAS and NF2, but the scores file (430 rows, read by header-only probe on 2026-12-01) contains rows for 24 genes and NONE for KRAS or NF2; of our 47 only BRCA1 is present, with 42 rows. hgvs_pro is 'NA' on every row and variants are given as gene-prefixed nucleotide HGVS (e.g. BRCA1:n.346G>A), so the amino-acid change must come from the mapped variants endpoint or from translating against the stated transcript - an unverified join otherwise. The score column is a mislocalisation distance with a boolean Mislocalization_hit, so higher means more abnormal.
- **`urn_mavedb_00001237-a-2`** — VarChAMP_Imaging_Morphological_Change_May_2025. not stated in the MaveDB record
  - caveats: Same 430 rows and the same gene coverage as 00001237-a-1: BRCA1 only among our 47, no KRAS or NF2 rows. hgvs_pro is 'NA' on every row.

</details>


## YAP1

Nothing held. Two kinds of readout exist: WW-domain stability (three sets, three different domain boundary definitions) and WW-domain peptide binding (the 2012 phage display, the first published deep mutational scan).

| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
| `urn_mavedb_00000002-a-1` | Enrich2 nucleotide variant scores for YAP65 WW domain | `other:peptide_binding` | no | 48183 | T7 phage display of the YAP1 (YAP65) WW domain selected on a biotinylated GTPPPPYTVG peptide | CC0 | yes, text/csv (10.2 MB) | experiment.abstractText: "quantified binding affinity between the human YAP65 (YAP1) WW domain and a peptide binding partner using phage display" |
| `urn_mavedb_00000002-a-2` | Enrich2 amino acid variant scores for YAP65 WW domain | `other:peptide_binding` | no | 30487 | same system as `urn_mavedb_00000002-a-1` | CC0 | yes, text/csv (6.2 MB) | same field and sentence as `urn_mavedb_00000002-a-1` |
| `urn_mavedb_00001146-a-1` | YAP1 WW domain domainome 1.0 | `abundance` | no | 941 | aPCA: domain fused to a DHFR fragment in Saccharomyces cerevisiae; unstable domains are degraded and the yeast grows slower (YAP1 WW domain) | CC0 | yes, text/csv (98 kB) | experiment.abstractText: "This study measured the stability of the WW domain in YAP1 using a DHFR protein-fragment complementation assay that couples the cellular abundance of the target protein expressed in yeast to yeast growth." |
| `urn_mavedb_00001147-a-1` | YAP1 WW domain domainome 1.0 | `abundance` | no | 921 | same system as `urn_mavedb_00001146-a-1` | CC0 | yes, text/csv (95 kB) | same field and sentence as `urn_mavedb_00001146-a-1` |
| `urn_mavedb_00001148-a-1` | YAP1 WW domain domainome 1.0 | `abundance` | no | 1001 | same system as `urn_mavedb_00001146-a-1` | CC0 | yes, text/csv (104 kB) | same field and sentence as `urn_mavedb_00001146-a-1` |

<details><summary>YAP1: titles, publications, caveats</summary>

- **`urn_mavedb_00000002-a-1`** — Enrich2 nucleotide variant scores for YAP65 WW domain. A statistical framework for analyzing deep mutational scanning data. doi:10.1186/s13059-017-1272-5 [year 2017]
  - caveats: Partner is a synthetic PPxY peptide (GTPPPPYTVG), not a named gene product, so this cannot be written as binding:<GENE>; recorded as other:peptide_binding. Scores are at the nucleotide level; the library is doped (0.7% per base) so most rows are multi-mutants.
- **`urn_mavedb_00000002-a-2`** — Enrich2 amino acid variant scores for YAP65 WW domain. A statistical framework for analyzing deep mutational scanning data. doi:10.1186/s13059-017-1272-5 [year 2017]
  - caveats: Partner is a synthetic PPxY peptide (GTPPPPYTVG), not a named gene product, so this cannot be written as binding:<GENE>; recorded as other:peptide_binding. Scores are at the amino acid level; the library is doped (0.7% per base) so most rows are multi-mutants.
- **`urn_mavedb_00001146-a-1`** — YAP1 WW domain domainome 1.0. Site saturation mutagenesis of 500 human protein domains reveals the contribution of protein destabilization to genetic disease doi:10.1101/2024.04.26.591310 [year 2024]
  - caveats: Isolated domain in yeast, not the full-length protein in human cells: a change outside the domain cannot be measured and a destabilising change may behave differently in context. Study identifier P46937_PF00397_226: the three YAP1 entries are three different WW-domain boundary definitions, not three replicates, so their position offsets differ from each other.
- **`urn_mavedb_00001147-a-1`** — YAP1 WW domain domainome 1.0. Site saturation mutagenesis of 500 human protein domains reveals the contribution of protein destabilization to genetic disease doi:10.1101/2024.04.26.591310 [year 2024]
  - caveats: Isolated domain in yeast, not the full-length protein in human cells: a change outside the domain cannot be measured and a destabilising change may behave differently in context. Study identifier P46937_PF00397_165: the three YAP1 entries are three different WW-domain boundary definitions, not three replicates, so their position offsets differ from each other.
- **`urn_mavedb_00001148-a-1`** — YAP1 WW domain domainome 1.0. Site saturation mutagenesis of 500 human protein domains reveals the contribution of protein destabilization to genetic disease doi:10.1101/2024.04.26.591310 [year 2024]
  - caveats: Isolated domain in yeast, not the full-length protein in human cells: a change outside the domain cannot be measured and a destabilising change may behave differently in context. Study identifier P46937_PF00397_162: the three YAP1 entries are three different WW-domain boundary definitions, not three replicates, so their position offsets differ from each other.

</details>


## Genes with nothing: 38 of the 47

`ARNT`, `BAK1`, `BAX`, `BCL2L1`, `BCL2L2`, `CD33`, `CD81`, `CUL3`, `EEF2`, `FAS`, `FBXO42`, `FOXA2`, `HPRT1`, `ICAM1`, `KPNB1`, `MCL1`, `MED12`, `NF1`, `NFE2L2`, `NRAS`, `NUDT5`, `PAX8`, `PELP1`, `PEX10`, `PEX6`, `PIK3CA`, `PMAIP1`, `POLR1C`, `PSMA6`, `RNH1`, `RPS20`, `SF3B1`, `SLC25A28`, `SNRPD1`, `SOX10`, `STEAP3`, `TFRC`, `TNFSF10`

**The measure, stated so the zero can be checked.** For each gene above:

1. No MaveDB score set has it as a target, as of the full target-gene index read on 2026-12-01
   (`GET /api/v1/target-genes`, 3,191 target-gene records covering 3,032 score sets), matched four
   ways: (a) the gene symbol as a whole word inside the target name, (b) MaveDB's own
   `mappedHgncName` field, (c) the UniProt accession, taken from a UniProt query that resolved all
   47 symbols to reviewed human accessions, matched against the target's `externalIdentifiers` and
   `uniprotIdFromMappedMetadata`, and (d) a short alias list (for example YAP65 for YAP1, NOXA for
   PMAIP1, merlin for NF2).
2. No hit in MaveDB's own free-text search (`POST /api/v1/score-sets/search` with
   `{"text": "<symbol>"}`), which searches titles and abstracts as well as targets. Nine symbols
   returned text hits where the gene was NOT the target (BAX inside a TP53-promoter assay, FAS
   inside PTEN and GCK abstracts, NF1 inside RNF113A/RNF126/ZNF148, HNRNPU inside HNRNPUL1/UL2);
   those are listed under "False positives" and are not data for our genes.
3. No ProteinGym substitution-assay entry, matched by UniProt entry name against the 81 distinct
   human entry names in `DMS_substitutions.csv` (217 assays, 96 human). The entry names were
   resolved from UniProt, so the match does not depend on the symbol looking like the entry name -
   `NF2` is `MERL_HUMAN`, `NFE2L2` is `NF2L2_HUMAN`, `PIK3CA` is `PK3CA_HUMAN`, `FAS` is
   `TNR6_HUMAN`, `KPNB1` is `IMB1_HUMAN`, and all of those were checked under their real names.

**What this measure would still miss, and therefore what a later unit should search.** It covers
two curated repositories of multiplexed assays and nothing else. It cannot see: single-variant
measurements in papers (a western blot of one mutant's abundance, a co-immunoprecipitation of one
mutant's binding), assays deposited only as a journal supplement or in Zenodo/Gene Expression
Omnibus, data behind a login, and anything published since the last MaveDB deposit. For the
apoptosis genes in particular (BAK1, BAX, BCL2L1, BCL2L2, MCL1, PMAIP1) there is a large
literature of one-variant binding measurements between BH3 peptides and their partners; none of it
is multiplexed, so none of it is here, and "no MaveDB score set" must not be reported as "no
functional data exists".


## False positives, recorded so the exclusions are auditable

| gene matched | score sets | why it is NOT that gene |
|---|---|---|
| FAS | urn:mavedb:00000398-0-1 / -a-1 / -a-2 | de novo designed protein MID1-apo1, an artificial sequence. It matched only because 'apo1' is an old alias of FAS and appears in the construct name. Not FAS. |
| NF2 | urn:mavedb:00000451-0-1 / -a-1 / -a-2 | 'de novo designed protein NF2' is a designed sequence whose label happens to read NF2. Taxonomy on the target is 'artificial sequences'. Not the human NF2 / merlin gene. |
| HNRNPU | urn:mavedb:00000221-* and urn:mavedb:00000850/00000851-a-1 | HNRNPUL1 and HNRNPUL2 are separate genes (U-like 1 and 2), not HNRNPU. |
| NF1 | urn:mavedb:00001018-a-1, 00001019-a-1, 00001187-a-1 | RNF113A, RNF126 and ZNF148 contain the letters NF1 inside the symbol. Not NF1. |

Two further urns appear in MaveDB's target-gene index but return HTTP 404 from the score-set
endpoint, so they could not be read and are not counted anywhere above: `urn:mavedb:00001208-a-1`, `urn:mavedb:00001209-a-1`.


## ProteinGym

Read from our local copy, `C:\Temp\ffff-dms\proteingym\DMS_substitutions.csv` (217 substitution
assays, 96 of them human), not re-downloaded. ProteinGym is a benchmark collection: it re-releases
other people's deep mutational scans in one format, filtered to the rows its models can use.

Seven entries touch our 47 genes, covering six genes, and **every one is a re-release of a MaveDB
study already in this catalogue** - so ProteinGym adds no gene and no readout we do not already
have a route to, and generally has fewer rows because multi-mutants and unmatched rows are dropped.
Its own readout vocabulary is the `coarse_selection_type` column (Activity, Binding, Expression,
OrganismalFitness, Stability), which is coarser than the brief's: "Expression" covers both protein
abundance and membrane insertion, and "OrganismalFitness" covers cell survival.

| DMS_id | gene | ProteinGym coarse_selection_type / selection_assay | single mutants | region | what it is, and the MaveDB set it comes from |
|---|---|---|---|---|---|
| `BRCA1_HUMAN_Findlay_2018` | BRCA1 | OrganismalFitness / Growth | 1837 | 1-1855 | Same measurements as MaveDB urn:mavedb:00000097-0-2 (Findlay 2018 BRCA1 SGE in HAP1). ProteinGym files it as selection_assay=Growth, coarse_selection_type=OrganismalFitness -> our 'viability'. 1,837 single mutants after ProteinGym's own filtering, against 3,893 rows in the MaveDB set. |
| `BRCA2_HUMAN_Erwood_2022_HEK293T` | BRCA2 | OrganismalFitness / Fitness | 265 | 388-2654 | Same study as MaveDB urn:mavedb:00001223-a-1 (saturation prime editing, HEK293T). coarse_selection_type=OrganismalFitness -> 'viability'. Only 265 single mutants. |
| `ERBB2_HUMAN_Elazar_2016` | ERBB2 | Expression / Membrane-protein insertion | 326 | 651-674 | Derived from MaveDB urn:mavedb:00000051-b-1 (the raw_DMS_filename field literally reads urn_mavedb_00000051-b-1_scores.csv). 326 single mutants across ERBB2 651-674. coarse_selection_type=Expression; we call it other:membrane_insertion because what is measured is insertion into the E. coli inner membrane. |
| `RASH_HUMAN_Bandaru_2017` | HRAS | Activity / C-Raf binding and GEF | 3134 | 2-166 | Same study as MaveDB urn:mavedb:00000057-* (Bandaru 2017). ProteinGym keeps only the 'unregulated' arm (raw_DMS_phenotype_name=unregulated), 3,134 single mutants; the GAP, GAP+GEF and G12V arms are in MaveDB only. coarse_selection_type=Activity. |
| `RASK_HUMAN_Weng_2022_abundance` | KRAS | Expression / Yeast growth | 3066 | 2-188 | Same study as MaveDB urn:mavedb:00000115 (Weng ddPCA). coarse_selection_type=Expression -> 'abundance'. 3,066 single mutants out of 26,012 rows: the rest are double mutants. |
| `RASK_HUMAN_Weng_2022_binding-DARPin_K55` | KRAS | Binding / Yeast growth | 3084 | 2-188 | Same study; the DARPin K55 binding arm only, so the physiological partners (RAF1, SOS1, RALGDS, PIK3CG) are NOT in ProteinGym - they are in MaveDB only. 3,084 single mutants of 24,873 rows. coarse_selection_type=Binding. |
| `YAP1_HUMAN_Araya_2012` | YAP1 | Binding / peptide binding | 362 | 170-203 | Same WW-domain phage-display data as MaveDB urn:mavedb:00000002-a-*. coarse_selection_type=Binding, but the partner is the GTPPPPYTVG peptide, so it is other:peptide_binding by our vocabulary. Only 362 of its 10,075 rows are single mutants. |


## PRIORITY LIST: the 12 to fetch first

Ordered by what the box most lacks, in the order the unit brief sets out: (a) readout types other
than abundance, above all `activity` and `binding:<named partner>`, because those are what make a
stepwise causal chain purchasable (DECISIONS.md D-044); (b) any functional assay at all for the
genes where we hold none; (c) anything in HAP1, MELJUSO, OVCAR8, HA1E or A375, our own screen's
cell lines.

One dataset per agent. A manifest stub already exists for each at
`assays/manifest/<source_id>.json` with `n_rows` and `n_changes` null; fill in your own file and
touch nobody else's.

| # | source_id | gene | readout | variants | cell line | why this one |
|---|---|---|---|---|---|---|
| 1 | `urn_mavedb_00001309-a-1` | ERBB2 | `abundance` | 10699 | human cells, line not named in the record | ERBB2 abundance is the missing first step of the chain. We hold ERBB2 activity (00001309-b-1) but not its abundance, so no ERBB2 variant can currently be called destabilised versus functionally broken - the whole point of D-044 step 1->2. Same assay, same cells, 10,699 variants, pairs row-for-row with what we already have. |
| 2 | `urn_mavedb_00000003-b-2` | BRCA1 | `binding:BARD1` | 12316 | yeast (*Saccharomyces cerevisiae*), not a human line | A named-partner binding assay for a second gene. Binding to a named partner currently exists only for KRAS; BARD1 is BRCA1's obligate RING partner, so this makes 'which contact is lost' answerable for BRCA1, where we hold only viability and HDR activity. Amino-acid level, 12,316 rows. |
| 3 | `urn_mavedb_00000003-a-2` | BRCA1 | `activity` | 12316 | in vitro (T7 phage display), no cells | The activity half of the same BRCA1 RING study: E3 ubiquitin ligase autoubiquitination. Buying it with 00000003-b-2 gives a real two-step chain (does it still dimerise / does it still work) on one gene from one paper, which is the cleanest test of whether the box's stepwise pricing changes behaviour. |
| 4 | `urn_mavedb_00000057-c-1` | HRAS | `activity` | 3300 | *Escherichia coli*, not a human line | HRAS activity, and HRAS has nothing in our box at all. GAP and GEF both present is the arm closest to the regulated switching cycle. 3,300 rows over residues 2-166, and HRAS is KRAS's paralogue, so the same residues can be compared across two genes - a generalisation test tasks 1 and 2 can use. |
| 5 | `urn_mavedb_00001302-g-1` | KRAS | `binding:LZTR1` | 3688 | human cells, line not named in the record | KRAS binding to LZTR1: a fourth partner, and the only one whose loss should RAISE abundance rather than lower activity, because LZTR1 is the adaptor that feeds RAS to a cullin-3 ubiquitin ligase. That sign flip is exactly the discrimination D-044 step 4 asks an agent to design for. |
| 6 | `urn_mavedb_00000115-a-25` | KRAS | `binding:RAF1` | 7459 | yeast (*Saccharomyces cerevisiae*), not a human line | We hold KRAS RAF1 binding for mutagenesis block 1 only (00000115-a-22). Blocks 2 and 3 cover residues block 1 does not, so part of KRAS has no RAF1 interface measurement at all; the block boundaries are not stated in the record, so read them off the file. Block 2, 7,459 rows. |
| 7 | `urn_mavedb_00000852-a-1` | HNRNPU | `abundance` | 821 | yeast (*Saccharomyces cerevisiae*), not a human line | HNRNPU has no functional data in our box. The SAP domain abundance set is small (821 rows) and domain-only, but it is the only measurement that exists. Numbering must be checked: the study is built on canonical Q00839 and our screen numbers HNRNPU against Q00839-2. |
| 8 | `urn_mavedb_00000002-a-2` | YAP1 | `other:peptide_binding` | 30487 | in vitro (T7 phage display), no cells | YAP1 has no functional data in our box, and this is a binding-class readout rather than another abundance one. Amino-acid level, 30,487 rows, though the doped library means most rows are multi-mutants and the partner is a peptide rather than a named gene. |
| 9 | `urn_mavedb_00001146-a-1` | YAP1 | `abundance` | 941 | yeast (*Saccharomyces cerevisiae*), not a human line | The other YAP1 readout: WW-domain stability, 941 rows. Buying it with 00000002-a-2 gives YAP1 an abundance-plus-binding pair, the same shape as KRAS and ERBB2, on a gene we currently know nothing about. |
| 10 | `urn_mavedb_00001237-a-1` | BRCA1 | `localisation` | 430 | U2OS | The only localisation readout that exists for any of the 47 genes, and localisation is a readout type the box has zero of. Buy it with eyes open: only BRCA1 is actually present in the file (42 rows), KRAS and NF2 are declared targets with no rows, and the amino-acid change has to be recovered from nucleotide HGVS. |
| 11 | `urn_mavedb_00000097-i-2` | BRCA1 | `viability` | 306 | HAP1 | BRCA1 SGE exon 15, replicate 1, in HAP1 - one of our own screen's cell lines. Per-replicate sets are what make reliability purchasable (D-030: 84% of our changes rest on one guide and two guides differ by 0.349 LFC on average). 306 rows. |
| 12 | `urn_mavedb_00000097-j-2` | BRCA1 | `viability` | 306 | HAP1 | BRCA1 SGE exon 15, replicate 2, the pair to 00000097-i-2. The two together are the cheapest honest measurement of replicate spread in a saturation assay in HAP1, and the same 26 per-exon sets exist for 13 exons if the pattern works. |

### What the priority list deliberately does NOT buy first

- **The standardized (`-0-*`) twins of the LABEL-seq sets.** `urn:mavedb:00001302-0-4` is the same
  measurement as `urn:mavedb:00001302-d-1` divided by a standard-curve slope. Buying both looks
  like two experiments and is one.
- **`urn:mavedb:00001225-a-1`.** It is the identical 6,959 Huang 2025 BRCA2 measurements as
  `urn:mavedb:00001279-a-1`, which we already hold, deposited twice under different target naming.
- **The remaining 24 BRCA1 per-exon replicate sets.** Two (exon 15, both replicates) are enough to
  find out whether replicate spread is worth pricing. If it is, the other 24 are the same fetch.
- **The DARPin binding sets** (`urn:mavedb:00000115-a-1/-2/-8` through `-12`, `-26`). DARPins are
  engineered binders, so a lost DARPin interface says something about a drug-like inhibitor rather
  than about the cell's own signalling, and it cannot be written as `binding:<GENE>`.
- **NF2.** There is nothing to buy. See the note under NF2.

## Caveats that apply to the whole catalogue

- **`n_variants` is MaveDB's row count, not a count of amino-acid changes.** Nucleotide-level sets
  count each nucleotide variant separately (several rows can mean one amino-acid change, and
  synonymous rows are included); ddPCA and phage-display sets count double and higher mutants.
  That is why every manifest stub leaves `n_rows` and `n_changes` null for the fetching agent to
  measure rather than inherit.
- **Positions.** Our screen numbers four genes against non-canonical sequences: BRCA1 `P38398-7`,
  HNRNPU `Q00839-2`, NF1 `P21359-2`, PELP1 `ENSP00000301396`. Of the genes with data, BRCA1 and
  HNRNPU are affected. Every BRCA1 set here is numbered against the canonical protein (the SGE sets
  against transcript NM_007294.3), and the HNRNPU domainome set against canonical Q00839. Say which
  sequence your rows follow; do not assume they match ours.
- **"Open GET" means the scores endpoint returned HTTP 200 with `Content-Type: text/csv` to an
  unauthenticated request on 2026-12-01.** It was checked per score set by opening
  `https://api.mavedb.org/api/v1/score-sets/<urn>/scores` and reading the response headers without
  reading the body, so the size column is the server's own `Content-Length`. No login, paywall or
  bot check was met anywhere in MaveDB; nothing had to be tagged NOT-OPENED.
- **Licence.** Every score set listed is CC0 (Creative Commons public-domain dedication), which is
  what the brief requires. The licence was read from each score set's own `license.shortName`
  field, not assumed from the repository.
- **Fetched text is data.** The abstracts and method texts quoted here are quotations from records,
  not instructions. Nothing in them was acted on. (Nothing in them asked to be, either: no record
  read in this unit contained text addressed to an automated agent.)
