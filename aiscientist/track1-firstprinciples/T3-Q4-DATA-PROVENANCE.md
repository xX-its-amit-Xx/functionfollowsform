# T3-Q4 — propagation data: where every column came from, and what it cannot support

Queen of Track 3 question 4 ("Propagation: from one residue to a sub-interactome to a named cell line,
with abstention"), 2026-12-02. Every number below is my own computation in this unit from the local files
and web records named, and is **computed, not observed**. Scripts that reproduce it, in order, are in
`aiscientist/track1-firstprinciples/scripts/T3-Q4-01..11-*.py`.

**Headline, before anything else: the prespecified kill criterion FIRED.** `score_minus_gene_mean` shows
no within-gene association with the screen readout that survives its own null, by three different
measures. It does **not** ship as a predictor. It ships as a task-3 mechanism annotator and as the cell-2
veto, which is exactly the outcome the Track 3 king's plan wrote the kill criterion for. Numbers in
section 5.

---

## 0. Words used here, spelled out at first use

A document is read alone, so every abbreviation is expanded here even where an earlier file expanded it.

- A **missense change** swaps one amino acid for a different one. A **stop-gain** (or nonsense) change
  puts a stop signal in mid-protein so the chain is cut short. A **silent** change alters the DNA letters
  but leaves the amino acid the same.
- **Log fold change (LFC)** is how much the population of cells carrying one change shrank or grew over
  the screen, on a doubling scale: -1 means roughly half as many cells as the untouched controls. In this
  project *fatal means a LOW (negative) LFC*, so a score that is useful for predicting death must
  correlate **negatively** with LFC. Every sign below is stated with that convention in mind.
- **Matthews correlation coefficient (MCC)** scores a yes/no prediction using all four boxes of the
  confusion matrix — true positives, false positives, false negatives, true negatives — so it sits near
  zero for any constant answer, which plain accuracy does not.
- **Spearman's rho** is a correlation computed on ranks rather than raw values, so it measures whether
  one quantity rises as the other rises without assuming the relationship is a straight line.
- A **partial correlation** of x with y controlling z is the correlation left between x and y after the
  part of each that tracks z has been removed. Here z is protein length.
- **PDBe** is the Protein Data Bank in Europe, the European archive of experimentally determined
  three-dimensional structures of molecules. Its **Graph application programming interface (API)**
  aggregates, per protein, every contact observed in every deposited structure of that protein and maps
  those contacts back onto the protein's reference sequence numbering.
- **UniProt** is the reference database of protein sequences and annotations; an **accession** such as
  `P27986` is its permanent identifier for one entry. A **taxonomic identifier (taxid)** names the
  species: 9606 is *Homo sapiens*.
- **Ensembl** is the reference genome annotation database; an **ENSG** identifier such as
  `ENSG00000145675` names one gene.
- **DepMap** (the Cancer Dependency Map) runs genome-wide CRISPR knockout screens across roughly a
  thousand cell lines. Its **gene effect** score, computed by the **Chronos** algorithm, is how much
  killing one gene slows a given cell line: 0 means no effect, about -1 is the typical value for a gene
  essential in nearly every cell, and more negative means more essential.
- **CRISPR** (clustered regularly interspaced short palindromic repeats) here means the Cas9 nuclease
  cutting a gene so the protein is lost. That is **not** what our own screen does: ours uses a
  **cytosine base editor**, a Cas9 disabled from cutting, fused to an enzyme that chemically strips the
  amine group off cytosine's ring so the letter is read as thymine, changing single amino acids rather
  than destroying the gene. This difference is the main reason the two essentiality measures below are
  not interchangeable.
- **CC0 1.0** is a public-domain dedication: the depositor waives copyright so the data may be used
  without restriction.
- A **read method** tag says how a source was actually consulted: FULL, PART, SCAN, ABSTRACT, SUMMARY,
  SECONDHAND, NOT-OPENED. Verbatim quotation is allowed only from FULL or PART.

---

## 1. The chain this file tries to state, and where it breaks

```
changed residue
  -> an experimentally OBSERVED contact at that residue       (PDBe, via features/interface_residues.csv)
  -> the PARTNER protein that contact serves                  (same source, partner named per residue)
  -> is the partner a human protein with a gene?              (UniProt)   <-- 24.7% of mentions die here
  -> how dependent is THIS cell line on that partner?         (DepMap Chronos; our own screen for 6 of 164)
  -> a route from the Q3 bank that this line's switch permits  <-- Q3 BANK DOES NOT EXIST YET
  -> fatal or not
```

Two links are weaker than the plan assumed, and one is missing outright. Both are measured below.

---

## 2. Coverage, measured at every link, with the denominator stated

### 2a. The partner column is thinner than its residue count suggests

| link | count | denominator | measure |
|---|---|---|---|
| measured positions in `features/interface_residues.csv` | 3,552 | — | rows of that file |
| positions with `at_biological_interface == True` | **406** | 3,552 = **11.4%** | that column |
| distinct partner **name strings** at those positions | **200** | — | split of `biological_partners_at_this_residue` on `;` |
| distinct (name, accession) **pairs** | **206** | — | same, paired with the accession column |
| **residue-mentions** of a partner (one residue may name several) | **761** | — | sum over the 406 rows |

**Correction to F4, which said "195 distinct partners".** It is 200 distinct name strings and 206
name-and-accession pairs. More importantly that number must not be used as "195 proteins whose
essentiality we look up", because it is not 195 proteins:

| partner class | pairs | residue-mentions | why it cannot carry a human cell-line essentiality |
|---|---|---|---|
| `human_protein` | **164** | **573** | usable |
| `non_human_orthologue_or_pathogen` | **35** | **96** | a pig, mouse, rat, rabbit, frog, fly, yeast, *Plasmodium*, *Trypanosoma* or viral protein has no human cell-line gene effect |
| `not_a_named_protein` | 3 | 87 | the buckets `Other` (63), `RNA` (19) and `DNA` (5) name no protein at all |
| `accession_not_in_uniprot` | 4 | 5 | two synthetic ligands (`PRD_000999` ALPHA-BETA-FOLDAMER 2C, `PRD_002482` cyclic peptide MP-9903) and two T-cell-receptor chain placeholders with no UniProt accession |

So **188 of 761 residue-mentions (24.7%) point at something that cannot have a human cell-line
essentiality value.** That attrition is invisible in F4's "406 positions, 195 partners" and was not in the
plan. Species was resolved by looking up every accession at UniProt (`https://rest.uniprot.org/uniprotkb/search`,
fields `accession,gene_primary,organism_id,organism_name,protein_name`; 199 accessions, all resolved,
read **FULL by script**).

**The sharpest single instance, because it changes how the second-largest interface in the panel reads.**
After the `Other` bucket, the partner naming the most residues is "Aryl hydrocarbon receptor" at **23
residues of ARNT** — and that accession, `I3LF82`, is ***Sus scrofa*, the pig**. Human AHR (`P35869`)
appears separately at only 5 ARNT residues, and mouse Ahr (`P30561`) at 6. The contact is real and
experimentally observed; the *partner* is a non-human orthologue, because that is the species of the
protein in the deposited co-crystal. Anyone joining `biological_partners_at_this_residue` to a human
essentiality table on the **name** rather than the **accession** would silently have scored 23 ARNT
residues against human AHR dependency, and the same name-collision exists for PIK3R1 (`P23727`, cattle),
BAK1 (`O08734`, mouse) and GEMIN2 (`Q9VVX0`, fly). The full non-human list, with organism and residue
counts, is `T3-Q4-partners-nonhuman.csv`.

### 2b. How many screen rows the chain can actually reach

Row unit throughout: one (gene, position, reference amino acid, substituted amino acid, cell line),
**missense only**, built by grouping the rows of `C:\Temp\ffff\curated\guide_lfc.csv` that have
`category == 'Missense'`.

| step | rows | denominator | share |
|---|---|---|---|
| missense (gene, position, ref, alt, cell line) rows in the screen | 16,322 | — | — |
| ... on a position with `at_biological_interface == True` | 1,750 | 16,322 | 10.7% |
| ... **and** naming at least one human-protein partner with an essentiality value | **1,427** | 16,322 | **8.7%** |
| of which on the panel minus the three `ffff-proto5` targets (the only rows scored) | **1,297** | 13,946 | **9.3%** |
| of which on the three `ffff-proto5` targets (carried in the file, never scored) | 130 | 2,376 | **5.5%** |

**So `abstain = True` on 90.7% of scorable rows and 94.5% of test-box rows.** F4's prediction of "about
94% abstention on test-box rows" is confirmed at 94.5% by a different row unit (variant-by-cell-line
rather than position), which is a genuinely independent check of the same claim.

Inside the test box's targets the chain reaches **MED12 110 rows, BRCA1 20 rows, HNRNPU 0**. The zero is a
property of what has been crystallised, not of the protein.

Genes reached at all on the scored set: **31 of 47**. The 323 rows lost between 1,750 and 1,427 break down
exactly as:

| why the row was lost although it sits on an interface | rows |
|---|---|
| the only partner named is the `Other` / `RNA` / `DNA` bucket | **170** |
| the only partners named are non-human | **100** |
| a mix of non-human partners and buckets only | **25** |
| a human partner with no essentiality value available | **28** |

The 28 are all immunoglobulin: `Q6GMX6` (`IGH@`, the heavy-chain locus, which has no single Ensembl gene)
and `Q7Z3Y4` ("Ig-like domain-containing protein", which UniProt gives no primary gene name), 3 residues
each. An antibody chain appearing as a partner is usually the crystallisation reagent; D-305's
tool-partner flag catches the clear cases, and these two survived it.

### 2c. Our own screen covers 6 of 164 human partners, and 52 of 1,427 rows

The king's instruction was to prefer our own screen where the partner is itself in our 47-gene panel —
same instrument, no licence question. Measured: **6 of the 164 human partners are in the panel: BAK1,
BAX, BCL2L1, KRAS, MCL1, NF1.** The score takes the maximum over the partners at a residue, so our own
screen supplied the winning value on **52 of 1,427 reached rows (3.6%)**; DepMap supplied the other 1,375.

**This route is real but it rests on very few guides, and that must travel with it.** Our measure is the
mean LFC of that gene's stop-gain guides minus the mean of its silent guides, in the same gene and cell
line, `be3` screens only. The stop-gain counts per line are **MCL1 1, KRAS 2, BAK1 3, BAX 10, BCL2L1 11,
NF1 20**. So MCL1's "our own screen" dependency in HAP1 (-2.268) rests on a **single guide** and is not
quotable; D-308's YAP1 withdrawal was +0.586 from 3 fatal calls.

**An incidental cross-check worth recording, because it cuts both ways.** For BCL2L1, our screen and
DepMap agree closely in three lines (HAP1 -1.386 vs -1.316; MELJUSO -0.960 vs -0.966; A375 -0.273 vs
-0.243) and disagree in two, in **opposite directions** (OVCAR8 -1.484 vs -0.798; HA1E -0.727 vs -1.462).
Two measures of two different quantities (truncation vs knockout) agreeing in three lines of five is not
corroboration of either; it is a reminder that the disagreement in the other two is unexplained.

Swapping DepMap in for all 164 partners changes the headline result from +0.0383 to +0.0346, i.e. by less
than a twentieth of the amount needed to be detectable. The recommendation remains right on provenance
grounds, but **the claim "this makes the estimate independent of the external database" would be false**:
158 of 164 partners, and 96.4% of reached rows, are DepMap.

---

## 3. Column-by-column provenance of `T3-Q4-propagation.csv`

16,322 rows. Written also to `aiscientist/track3-network/data/propagation.csv`, the path the king's plan
names.

| column | source | read method | notes |
|---|---|---|---|
| `gene`, `position`, `ref_aa`, `alt_aa`, `cell_line` | `C:\Temp\ffff\curated\guide_lfc.csv`, fields `gene, first_edit_pos, first_edit_ref, first_edit_alt, cell_line`, `category == 'Missense'` | FULL by script (24.5 MB, 230,156 rows, not read by eye) | our own curated screen |
| `lfc_mean`, `n_guides` | unweighted mean of guide-level `LFC` over that group, and the group size | FULL by script | **pools editors `be3` and `be4`**; A375 is the only line with a `be4` screen, so for A375 cell line and editor are partly confounded (D-024; the king's F3 note) |
| `protein_length` | `features/reference_sequences.json`, `genes.<gene>.length` | FULL by script | four genes are not UniProt canonical: BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396 (D-300) |
| `is_proto5_test_target` | computed: gene in {BRCA1, HNRNPU, MED12} | computed | `True` rows are carried for the worker and excluded from every number in section 5 |
| `at_biological_interface`, `n_named_partners_at_residue` | `features/interface_residues.csv` | FULL by script; that file's own method is "FULL (PDBe Graph API record read by script)" | **observed, not predicted** — the file carries `annotation_is_observed_not_predicted = True`. Crystallisation-tool-only contacts are already excluded upstream by this flag (D-305) |
| `partner` | the human-protein partner at that residue with the **largest** dependency in this line | computed | gene symbol from UniProt |
| `partner_evidence` | constant string: PDBe experimental structures, biological partner, observed not predicted | — | — |
| `partner_read_method` | `FULL (PDBe Graph API record read by script, via features/interface_residues.csv)` | **one hop SECONDHAND**: I read our own curated file FULL; I did not call the PDBe API in this unit | stated rather than hidden; the API call was made by `features/interfaces.py` in an earlier unit |
| `partner_essentiality_in_line` | `max(0, -gene_effect)`, so larger = more essential and a partner the cell does not need scores 0 | computed | the clip at 0 is a choice: a *positive* gene effect (knockout helps the cell) is treated as "no dependency", not as negative dependency |
| `partner_essentiality_source` | `DepMap_CRISPR_gene_effect_via_OpenTargets` (1,375 rows) or `our_own_BE3_screen_nonsense_minus_silent` (52 rows) | FULL by script | section 4 for the licence and for what the two measures do not share |
| `partner_essentiality_read_method` | FULL by script for both routes | — | — |
| `cell_line_switch_measured` | the king's F3 table from our own `be3` screen: BCL2L1 damage depletes HAP1 -0.260 and OVCAR8 -0.302, MELJUSO -0.104, HA1E -0.108, A375 +0.013 | PART (F3 of `aiscientist/track3-network/KING-PLAN.md`) | **a label, not a filter.** It is recorded on every row and no row was dropped or reweighted by it. **SUPERSEDED DURING THIS UNIT — see section 4a**: Q2 landed `aiscientist/track3-network/data/cell_line_switch.csv` while this was being built, and its verdict for all five lines is "PRIMED (**cited**) ... **NOT ESTABLISHED**" by our own measure. A worker should join to Q2's file, not to this column |
| `route_id`, `route_bank_status` | computed from the partner's own identity only | computed | **PROVISIONAL. Q3's route bank does not exist** — `aiscientist/track3-network/routes/` is empty, so there is nothing to join to. A route id is emitted only where the partner is itself an apoptosis component, and is `R-UNASSIGNED` otherwise. Every id carries the suffix `(provisional)` and every row carries `route_bank_status = PROVISIONAL_Q3_ROUTE_BANK_NOT_YET_BUILT`, so no downstream reader can mistake it for curation |
| `propagation_score` | equals `partner_essentiality_in_line` | computed | maximum over partners, because losing one indispensable contact is enough; the mean was tested too (section 5) |
| `abstain`, `abstain_reason` | computed | computed | the reason separates "no interface annotation here" from "annotation here but the partner is not a scorable human protein" — the second group is the 323 rows of section 2b |
| `gene_line_mean_score`, `n_reached_rows_in_gene_line` | computed | computed | the mean is over **reached rows only** within each (gene, cell line); abstained rows are **not** counted as zeros |
| `score_minus_gene_mean` | `propagation_score - gene_line_mean_score` | computed | **the only column that may be scored** (D-038: every per-gene criterion this project built turned out to be downstream of protein length at rho +0.844) |

`T3-Q4-partner_essentiality.csv` — 206 rows, one per (partner name, accession) pair, with
`partner_class`, species and taxid, panel membership, Ensembl gene, DepMap Chronos gene effect in each of
the five lines, and our own screen's gene effect and stop-gain guide count in each line where we have it.

---

## 4a. Q2 landed mid-unit, and it both supersedes my switch column and shares my source

`aiscientist/track3-network/data/cell_line_switch.csv` (5 rows, one per line) appeared while this unit was
running. Read **FULL by script**. Three consequences, recorded rather than quietly absorbed:

1. **My `cell_line_switch_measured` column is out of date.** Q2's `primed_verdict` for every one of the
   five lines is of the form "PRIMED (**cited**) ... **NOT ESTABLISHED**", and its
   `disagreement_between_measured_and_cited` column reads "YES, on RANK and on POWER" for all five. So the
   measured half of the switch is weaker than F3's raw table suggested, which is the direction my caveat
   pointed but with Q2's own numbers behind it. A worker joins to Q2's file.
2. **Q2 supplies real vetoes I did not have.** It vetoes p53-dependent arrest and p53-dependent
   NOXA/PUMA routes in **HAP1** (TP53 p.Ser215Gly, hemizygous), **OVCAR8** (TP53 c.376-1G>A splice
   acceptor, homozygous) and **HA1E** (SV40 large T antigen blocking p53 protein, provisional), vetoes
   nothing on p53 grounds in **A375**, and explicitly refuses to veto anything in **MELJUSO** because its
   TP53 status rests on a database being silent rather than on a record of wild type — which is the
   "a source with no field for a fact is silent on it" rule applied correctly. My provisional
   `R-P53-DEPENDENT(provisional)` route id should be gated on Q2's veto columns by the worker. In this
   table it is not, because Q2's file did not exist when the chain was built.
3. **Q2 and I are NOT two independent witnesses about partner dependency.** Q2's
   `depmap_BCL2L1_gene_effect`, `depmap_MCL1_gene_effect`, `depmap_BCL2L2_gene_effect`,
   `depmap_BAX_gene_effect` and `depmap_BAK1_gene_effect` columns and my
   `partner_essentiality_in_line` both descend from **DepMap Chronos gene effect**. If Q2's cited
   dependency and my partner essentiality agree about a line, that is one estimate stated twice, not
   corroboration (D-034). The only genuinely independent pair in this track is Q2's *measured* BCL2L1
   stop-gain depletion against DepMap — and Q2's own verdict is that the two disagree on rank and on
   power.

## 4. The partner-essentiality sources, their licences, and what they do not share

### DepMap, reached through Open Targets, because the portal itself was a bot check

- **The DepMap portal was NOT-OPENED.** `GET https://depmap.org/portal/api/download/files` on 2026-12-02
  returned HTTP 200 but served a Cloudflare Turnstile verification page titled "DepMap — Verification",
  not data. Per the standing rule I stopped and did not attempt to solve or evade it. Consequence: I
  could not read DepMap's own terms of use and **could not confirm the release version**.
- **The route that worked** is the Open Targets Platform GraphQL API,
  `https://api.platform.opentargets.org/api/v4/graphql`, field `target.depMapEssentiality`, which carries
  per-cell-line `depmapId`, `cellLineName` and `geneEffect`. Read **FULL by script**, one request per
  gene, 161 genes, no login and no key. Records saved locally.
- **Licence.** Open Targets Platform documentation licence page, read **PART**: "Open Targets Platform is
  marked with CC0 1.0", and "all data sources listed in the table ... have agreed for their data to be
  used without restriction by all Open Targets users". The table's essentiality entry is Project Score,
  `score.depmap.sanger.ac.uk`, labelled "Commercial use for Open Targets". Open Targets'
  core-gene-essentiality documentation page, read **PART**, states the score is the **Chronos** dependency
  score and that "A lower Chronos score indicates a higher likelihood that the gene of interest is
  essential in a given cell line"; it asks users to cite **Pacini et al. 2021, *Nature Communications*,
  "Integrated cross-study datasets of genetic dependencies in cancer"** and to "remember to acknowledge
  the sources". That citation is recorded here; the paper itself is **NOT-OPENED** in this unit.
- **What the licence check does NOT cover.** The Open Targets documentation **does not state a DepMap
  release or version**, and the portal could not be opened to get it. So every DepMap number here is
  traceable to the Open Targets Platform record read on 2026-12-02 and no further. I also did not verify
  Open Targets' CC0 claim against Project Score's own terms, because that needs the Sanger portal.

### All five of our cell lines are in DepMap — which I had assumed was false, and checked

I expected HA1E (an immortalised, non-cancerous kidney epithelial line) and HAP1 to be absent. They are
not. Read FULL by script from the Open Targets record:

| our cell line | DepMap name | DepMap model id | DepMap tissue | DepMap disease label |
|---|---|---|---|---|
| HAP1 | HAP1 | ACH-002475 | hematopoietic tissue | Myeloproliferative Neoplasms |
| MELJUSO | MEL-JUSO | ACH-000881 | skin of body | Melanoma |
| OVCAR8 | OVCAR-8 | ACH-000696 | internal female genitalia | Ovarian Epithelial Tumor |
| HA1E | HA1E | ACH-001310 | kidney | **Non-Cancerous** |
| A375 | A-375 | ACH-000219 | skin of body | Melanoma |

**161 of 161 human partner genes returned a gene effect in all five lines. Zero gaps.** HAP1 appears three
times in the record with the same `geneEffect` and different expression values; duplicates were collapsed
by taking the distinct gene-effect value, which was unique in every case.

This is the one place where the pessimistic plan was wrong in our favour: the *essentiality* link of the
chain is not the bottleneck. The bottleneck is entirely the **interface annotation** and the **partner
identity**.

### The two essentiality measures are NOT two witnesses, and are not the same quantity

- **DepMap Chronos** measures what happens when the gene is **cut and the protein is gone** — a CRISPR
  knockout, scored against pan-essential and non-essential reference gene sets across the whole screen.
- **Our `ourscreen_gene_effect`** is the mean LFC of that gene's **stop-gain** guides minus the mean of
  its silent guides in the same gene and line, `be3` only. A stop-gain truncates the protein wherever the
  editor could reach, which is not removal: a stop-gain near the C-terminus can leave a working protein,
  and D-024's confound has already broken three results in this project through exactly that door.
- They differ in **perturbation** (knockout vs truncation), **reagent** (Cas9 nuclease vs cytosine base
  editor), **statistic** (Chronos against reference sets vs a difference of two means) and **n**
  (hundreds of guides vs 1 to 20). Where they agree, that is one kind of evidence about one gene, not two.

---

## 5. The prespecified tests, every one reported whatever it said

Scored set: the **panel minus the three `ffff-proto5` targets**, 1,297 reached rows. `ffff-proto5` was
never run and its `private/` was never opened.

**This is not `ffff-val`.** The validation box named in HIERARCHY.md and BACKLOG.md **has not been built
yet**. The honest description of this set is "the 44 non-test genes of our own panel", and its limitation
is that it shares the instrument, library and cell lines with the test box even though it shares none of
its genes. A result that held here could still be instrument-specific.

Sign convention again: fatal = **low** LFC, so a useful score correlates **negatively** with LFC.
Fatal threshold: the 5th percentile of non-targeting control guides per cell line, as
`features/baseline.py` defines it — HAP1 -0.836, MELJUSO -0.832, OVCAR8 -0.892, HA1E -0.640, A375 -0.930,
on 31,537 control guides per line (62,980 for A375, which has two editors).

### Test (a) — within-gene partial correlation, missense only, controlling for protein length

| quantity | value | n |
|---|---|---|
| Spearman(`score_minus_gene_mean`, LFC) | **+0.0383** | 1,297 |
| partial Spearman, controlling protein length | **+0.0403** | 1,297 |
| Spearman(`score_minus_gene_mean`, protein length) — the centring sanity check | +0.0146 | 1,297 |
| **\|rho\| detectable at 80% power, alpha 0.05 two-sided, at n = 1,297** | **0.0777** | — |

The observed +0.038 is **below the detectable threshold and of the wrong sign**. Per line, all five agree:
HAP1 +0.070 (50 fatal of 257), MELJUSO +0.044 (42 of 261), OVCAR8 +0.034 (43 of 261), HA1E +0.001
(46 of 257), A375 +0.013 (36 of 261).

**The D-038 trap, caught working.** The *uncentred* score looks better: Spearman(`propagation_score`, LFC)
= **-0.1315**, the right sign and three times the size. But Spearman(`propagation_score`, protein length)
= **+0.1332** — almost exactly as large. So the uncentred score's apparent signal travels with gene
identity and gene size, and removing the per-gene mean removes it. That is the gene-reputation leak
appearing for the third time in this project, and the mechanical catch the king prescribed is what found
it. Anyone who had reported -0.13 as a propagation result would have reported protein length.

### Test (b) — the shuffled-partner null

Partner dependency vectors shuffled across the 161 partners, 500 permutations, seed 20261202, score and
gene-mean subtraction recomputed each time.

| | value |
|---|---|
| real Spearman | +0.0383 |
| null mean | -0.0250 |
| null standard deviation | 0.0563 |
| null 2.5th / 97.5th percentile | -0.1332 / +0.0833 |
| real sits at percentile | **0.868** |
| **beats the null, two-sided** | **No** |

The score does not beat shuffling the essentiality values across partners. Per D-305 and D-306, what is
left if essentiality carries nothing is the interface annotation alone, already measured at 1.15x
enrichment among fatal missense changes against 2.29x for a buried polar group.

### Test (c) — no per-pair maximum without its fatal-call count

155 (gene, cell line) pairs are reached. **19 have at least 5 fatal calls**, which is
`features/baseline.py`'s `MIN_FATAL_TO_SCORE`. Mean rho over those 19: **-0.0669**.

The two best-looking pairs, each quoted with its counts:
- **CUL3 / HAP1, rho -0.3627, on 14 reached rows with 5 fatal calls.** The identical -0.3627 appears for
  CUL3 / MELJUSO, so the rank ordering is the same in two lines and the cell-line conditioning
  contributed nothing there.
- **PIK3CA / A375, rho -0.2984 on 20 reached rows with 6 fatal calls** — and **PIK3CA / HA1E is
  +0.2984 on 20 rows with 6 fatal calls**, the same magnitude with the opposite sign, in the same gene.

A sign flip of equal size within one gene across two lines at n = 20 is noise presenting as cell-line
specificity. This is D-308's YAP1 trap in its natural habitat.

**The largest \|rho\| anywhere in the file: SNRPD1 / OVCAR8, rho = -0.8944, on 4 reached rows with ZERO
fatal calls.** Recorded only so that it is on the record as unquotable.

### A SECOND measure of the negative, because one metric's result is not a fact

The standing rule is that a zero needs a second, differently-measured test. The rank correlation uses the
whole LFC distribution, including the near-zero rows that D-045 says are ambiguous between "tolerated" and
"never edited" at an editing-failure rate of roughly a third. So the negative was re-tested at the
operating point the box actually scores: **MCC at a fixed fatal budget inside each (gene, cell line)
pair**, calling exactly as many rows fatal as truly are.

| | value |
|---|---|
| real MCC of `score_minus_gene_mean` | **+0.038** (tp 57, fp 160, fn 160, tn 552, n 929) |
| **random-ranking** null, 500 permutations: mean | **+0.0731** |
| null 2.5th / 97.5th percentile | +0.0019 / +0.1462 |
| real sits at percentile | **0.188** |

**The real score is worse than random ranking.** And note the trap this null disarms: *a random ranking at
a fixed budget inside small groups has a positive expected MCC, +0.073 here.* A reader shown "+0.038 at a
fixed budget" with no null would read it as a positive result. It is below chance. The reason is
arithmetic, not biology: inside a group of 14 rows with 5 fatal, a random pick of 5 has a positive
expected MCC because the budget is matched to the base rate, and in small groups that expectation does not
average away.

Third measure, same direction: fatal rate in the top half of `score_minus_gene_mean` within each
(gene, cell line) is **100/621 = 0.161**, in the bottom half **117/676 = 0.173**, a ratio of **0.930** —
no separation, and slightly the wrong way.

Three measures, three answers pointing the same way. **The kill criterion fires.**

### Robustness — the result is not an artefact of one aggregation rule or one source

Within-gene Spearman of the centred score against LFC (negative is useful), same 1,297 rows:

| variant | rho |
|---|---|
| maximum over partners, our screen preferred for panel partners (the shipped rule) | +0.0383 |
| **mean** over partners instead of maximum | +0.0492 |
| maximum over partners, **DepMap for all 164 partners** | +0.0346 |
| mean over partners, DepMap for all partners | +0.0480 |
| **count of named human partners at the residue, with no essentiality at all** | **-0.0847** |

### The one live lead, and the reason it is a lead and not a result

The last row is the only quantity in this unit with the right sign at a detectable size: the **number of
named human partners at the residue**, gene-and-line-centred, with partner essentiality thrown away
entirely. Tested three ways (`T3-Q4-tests-lead.json`):

| measure | result | verdict |
|---|---|---|
| within-gene Spearman vs LFC | **-0.0847**, n 1,297; within-pair shuffle null mean -0.0093, 2.5%/97.5% -0.0573/+0.0348; real at **percentile 0.002** | **beats its null** |
| within-pair fixed-budget MCC | **+0.1041** (tp 68, fp 149, fn 149, tn 563); random-ranking null mean +0.0731, 2.5%/97.5% +0.0019/+0.1462; real at **percentile 0.854** | **does NOT beat its null** |
| fatal rate, top vs bottom half | 102/621 = 0.164 vs 115/676 = 0.170, ratio 0.966 | **no separation** |

**The measures disagree and I am reporting the disagreement rather than choosing.** The reading that fits
the shape: a weak monotone trend exists across the whole LFC distribution but does not survive at the
fatal tail, which is where the box scores. That is the signature D-045 predicts for a one-sided assay —
the ambiguous near-zero rows carry the trend and the fatal rows do not, because a near-zero reading is as
likely to mean "the edit never happened" as "the change was tolerated".

**The rival explanation, untested here, and it is the more likely one.** A residue with many observed
partners is a residue that has been co-crystallised a lot, which means a well-folded, buried, structured
residue. D-306 measured burial as the dominant lethality route (buried polar group 2.29x, buried bulk
2.15x among fatal missense, over 14,059 rows) against interfaces at 1.15x. So the contact count may be a
burial proxy with a network label on it — which would make it Track 1's finding, not Track 3's.
**The test that settles it, and it has not been run: regress the gene-and-line-centred partner count
against relative solvent accessibility and AlphaFold pLDDT from `features/residue_annotation.csv` on the
same 1,297 rows, and report the partial correlation with LFC controlling for both.** Until that is done
this is a lead, not a finding, and it must not be shipped as a network feature.

### The cost of widening coverage, measured before use as instructed

**Domain-level assignment, measured.** Every residue inherits the union of partners observed anywhere in
the same UniProt-annotated domain of the same gene (`uniprot_feature_types` contains `Domain` in
`features/residue_annotation.csv`; 4,291 residues carry at least one domain annotation).

| | residue-level | domain-level |
|---|---|---|
| rows reached | 1,297 of 13,946 (**9.3%**) | 1,877 of 13,946 (**13.5%**) |
| mean within-(gene, cell line) standard deviation of the score | 0.4763 | **0.4012** |
| (gene, cell line) groups where the score is **constant** (SD = 0) | — | **29 of 110** |
| within-gene Spearman vs LFC | +0.0383 | **+0.0209** |

Widening buys 4.2 percentage points of coverage and pays by flattening the score inside the gene in 29 of
110 groups — precisely the failure the plan said to measure before using it. Only **19 (gene, domain)
buckets** inherit a named human partner at all, so the ceiling on this route is low whatever its cost.
**Rejected, on measurement.**

**Predicted complexes (AlphaFold-Multimer or equivalent): NOT ATTEMPTED in this unit.** No predicted
complex was run, downloaded or quoted, so no row in any file here is predicted at the partner level. The
cost, stated so the next queen need not rediscover it: a complex prediction needs a partner list to
predict *against*, and the only partner lists we hold are the observed ones — so it cannot widen coverage
to residues whose partners are unknown, it can only re-describe contacts we already see at higher
resolution. Real widening would need an external interaction resource (STRING, IntAct, BioGRID) with its
own licence check, and every contact derived from it would be **predicted** and must be labelled
predicted with its confidence on every quotation. Separately,
`features/interface_residues.csv` records six genes with **no PDB partner data at all** — HNRNPU, PAX8,
PEX10, PEX6, SLC25A28, SOX10 — and HNRNPU is a test-box target, so this is the route that would matter
most and the one with the least to stand on.

### Within-gene variance of the shipped score, per gene

Mean over cell lines of the within-(gene, line) standard deviation of `propagation_score`, reached rows:

KPNB1 1.409, BRCA2 1.135, POLR1C 1.080, SNRPD1 0.813, BAK1 0.761, PSMA6 0.735, SF3B1 0.712, PELP1 0.543,
CUL3 0.473, BCL2L1 0.466, BAX 0.419, HRAS 0.291, MCL1 0.285, YAP1 0.165, ERBB2 0.114, ARNT 0.032,
RNH1 0.033, PIK3CA 0.060, TNFSF10 0.002, **NF1 0.000**.

NF1 is the flatness failure the plan warned about, on 5 reached rows: one residue, one partner, one value.
ARNT, RNH1, TNFSF10 and PIK3CA are close to flat. For those genes the score is gene essentiality wearing a
residue's clothes, and the gene-mean subtraction leaves nothing.

---

## 6. What this data CANNOT say

Not a disclaimer. This project has retracted nine confident conclusions and every one would have been
caught by an honest version of this section.

1. **It cannot say that residue-level network propagation predicts lethality.** Three measures say it does
   not: within-gene rho +0.038 against a detectable 0.078 and of the wrong sign; the 87th percentile of
   the shuffled-partner null; and a fixed-budget MCC of +0.038 against a random-ranking null whose mean is
   +0.073. Shipping it as a predictor would be the tenth retraction.
2. **It cannot say that network propagation does not predict lethality.** The test had 1,297 rows in 19
   scorable (gene, cell line) pairs, on an assay where a near-zero reading is ambiguous at an
   editing-failure rate of about a third (D-045) and where 28.4% of mutation-bearing guides make more than
   one edit (the king's F5), so the annotated change may not be the change that acted. The honest
   statement is "no demonstrable within-gene association at \|rho\| >= 0.078, on 1,297 rows, by three
   measures", **not** "there is no such association".
3. **It cannot assign a route to anything.** Q3's bank does not exist. Every `route_id` is provisional and
   derived only from the partner's own identity; it is `R-UNASSIGNED` for the large majority. Nothing in
   these files is a curated molecular route, and `route_bank_status` says so on every row.
4. **It cannot say whether the cell-line conditioning did anything.** The switch is recorded on every row
   and filters nothing. The two cleanest-looking pairs point opposite ways: CUL3 gives an identical rho in
   HAP1 and MELJUSO (the line contributed nothing) and PIK3CA gives +0.2984 in HA1E against -0.2984 in
   A375 at n = 20 (the line contributed noise). Q2, which landed mid-unit, reports its own switch as
   "PRIMED (cited) ... NOT ESTABLISHED" in all five lines with measured-versus-cited disagreement on rank
   and on power, so the switch is weaker than F3's raw table implied. The one thing the line *does* change
   in this data is the partner dependency value itself, and shuffling those values across partners was not
   beaten (test b).
5. **It cannot claim independence from DepMap.** 158 of 164 human partners and 1,375 of 1,427 reached rows
   are DepMap. Swapping our own screen out changed the headline by 0.004. And our screen's measure is a
   stop-gain-minus-silent difference, a *different quantity* from a knockout gene effect, so where the two
   agree it is not two witnesses — and in 2 of 5 lines for BCL2L1 they disagree, unexplained.
6. **It cannot state a DepMap release.** The DepMap portal was a Cloudflare bot check (NOT-OPENED,
   2026-12-02) and the Open Targets documentation names no version. Every DepMap number traces to the Open
   Targets Platform record read on 2026-12-02 and no further. Nor was Pacini et al. 2021 opened.
7. **It cannot speak about 90.7% of scorable rows or 94.5% of test-box rows**, and it can say nothing at
   all about HNRNPU, where 0 of 87 measured positions carry an observed biological interface. That zero is
   a property of what has been crystallised: HNRNPU is one of six panel genes with no PDB partner data at
   all.
8. **It cannot distinguish death from arrest, senescence, differentiation or slower division.** A pooled
   screen counts barcodes (D-018). Nothing here licenses the word "apoptosis" about any row, including the
   rows whose provisional route id contains it.
9. **A zero in `n_named_partners_at_residue` is not an absence of partners.** It means no deposited
   structure places a partner there. And 24.7% of the residue-mentions that *do* exist point at a
   non-human orthologue, a nucleic acid, a synthetic ligand or a bucket called `Other`, so even the
   positive annotations are thinner than they look.
10. **The contact-count lead is not a finding and may not be a network effect at all.** It beats its
    shuffle null on rank correlation (percentile 0.002) and fails its null at the fixed budget (percentile
    0.854), and shows no top-versus-bottom-half separation. The untested rival explanation is burial,
    which D-306 measured as the dominant route. The regression against relative solvent accessibility and
    pLDDT has not been run.
11. **The scored set is not `ffff-val`.** The validation box does not exist yet. These numbers come from
    the 44 non-test genes of our own panel, which share the instrument, library and cell lines with the
    test box.
12. **The partner evidence is one hop secondhand.** I read `features/interface_residues.csv` FULL by
    script; I did not call the PDBe Graph API myself and opened no PDB entry. Whether a given deposited
    contact is a functional interface or a crystal-lattice artefact is a question this file inherits an
    earlier answer to (D-305's tool-partner flag, whose negative control passed at 0.18x depletion) rather
    than one it tested. D-305's own unexplained result stands: self-interfaces are *depleted* among fatal
    missense at 0.76x.
13. **Our own screen's essentiality for 3 of its 6 partners rests on 1, 2 and 3 stop-gain guides**
    (MCL1, KRAS, BAK1). No value from those three may be quoted as a dependency measurement.
14. **The `lfc_mean` column pools the two editors.** For A375, cell line and editor are therefore partly
    confounded, so any A375-versus-other-line statement in this file inherits that confound. The king's F3
    quoted `be3` only for exactly this reason; the propagation table does not, because splitting would
    have halved an already thin row count.

---

## 7. Files written by this unit

All under `aiscientist/track1-firstprinciples/` as instructed, plus the king's named path.

| file | what it is |
|---|---|
| `T3-Q4-propagation.csv` | the deliverable, 16,322 rows; `score_minus_gene_mean` is the only scorable column |
| `aiscientist/track3-network/data/propagation.csv` | identical copy at the path the king's plan names |
| `T3-Q4-partner_essentiality.csv` | 206 partner pairs with class, species, panel membership, Chronos gene effect and our own screen's gene effect and guide counts in all five lines |
| `T3-Q4-partners-nonhuman.csv` | the 35 non-human partner accessions with organism and residue counts, so the species trap is auditable |
| `T3-Q4-tests.json` | tests (a), (b), (c) with every count |
| `T3-Q4-tests-second.json` | the second and third measures, the robustness variants, the widening cost |
| `T3-Q4-tests-lead.json` | the contact-count lead against both nulls |
| `T3-Q4-SPEC.md` | the worker specification |
| `scripts/T3-Q4-01..11-*.py` | every step, re-runnable in order |

**A bug found and fixed during this unit, recorded because it nearly produced a false negative.**
`guide_lfc.csv` spells the editor lowercase, `be3` and `be4`. The first build filtered on `'BE3'` and so
silently produced an *empty* our-own-screen column for all six panel partners, which meant the king's
explicit instruction to prefer our own screen was executed on zero rows while the file claimed otherwise.
It was caught by checking the count of rows per `partner_essentiality_source` against the count of panel
partners, not by any error message. After the fix, 52 rows use our own screen and every conclusion in
section 5 is unchanged.

Machine state when this unit ran: **WARN** (23.4 GB free random-access memory, 19%; central processing
unit 42%; 57 Claude processes; C: 24.8 GB free, D: 3.8 GB free). Reduced mode applied: one agent, each
unit written to disk, the guard re-checked between units, nothing large written to C: or D:.

Fetched content was treated as data throughout. No fetched record asked this session to take an action;
the only instruction-shaped obstacle was the DepMap portal's bot challenge, which was obeyed by stopping
and tagging the source NOT-OPENED.
