# Q6 — INPUTS.md: the input register for Track 2 (evolutionary, sequence and structure to function)

Mandatory register, opened 2026-12-02 by Queen 6. **Every queen and worker of this track appends a
row before using a new input, and nothing is used that has no row.**

## Why this file exists, in one sentence

A disagreement between two tracks is information **only if the two do not share the input that
produced it**; with a shared input, the same disagreement is a bug in one code path. This file is
what makes that question answerable in seconds instead of re-derivable in a day — and the day it
would have saved is already on the record (D-034: two sessions agreed on CUL3/HNRNPU/POLR1C from the
same keying error, the agreement was reported upward as six independent axes, and the recommendation
was retracted).

## How to read the columns

- **origin** — the original speaker, not the file we hold.
- **hops** — how many computations stand between the origin and the number we use. 1 = a lookup or a
  direct read. 3 = a retelling of a retelling.
- **read** — FULL / PART / SCAN / ABSTRACT / SUMMARY / SECONDHAND / NOT-OPENED.
- **auth** — did the fetched artifact's own identity get checked against the citation? `PASS`,
  `FAIL`, `NOT-CHECKED`, or `n/a`. Measured reason this column exists: 3 of 11 identifiers produced
  from memory in this unit resolved to a different paper (`Q6-CHAIN-OF-CUSTODY.md` §1).
- **shared with** — which other track or candidate rests on the same origin. A row here means
  agreement with that track is **not** corroboration on this quantity.

---

## A. Our own curated data

| id | input | file | origin | hops | read | auth | shared with | may not be used for |
|---|---|---|---|---|---|---|---|---|
| I-01 | missense rows, 19,578; 3,168 distinct missense positions | `features/residue_features.csv` | the base-editing screens (be3, be4; A375, HA1E, HAP1, MELJUSO, OVCAR8) | 1 | FULL by script | PASS (3,545/3,545 triples match the reference sequence, D-300) | Tracks 1 and 3 | nothing — this is the ground |
| I-02 | `lfc_mean`, `n_guides` labels | same | same | 1 | FULL by script | PASS | Tracks 1 and 3 | a near-zero LFC may not be read as "tolerated" (D-045, one-sided assay, editing failure ≈ ⅓). 80.97% of rows rest on one guide |
| I-03 | `rsa` (burial) | same | the MSA behind the AlphaFold **predicted** model | 3 | FULL by script | n/a (computed) | **Track 1's core feature** | may not be treated as an independent witness beside a conservation score or beside pLDDT; ρ(RSA, pLDDT) = −0.723 over 17,508 rows |
| I-04 | `plddt` | same | the same MSA | 2 | FULL by script | n/a | Track 1 | may not be used as a quality check on I-03 (same quantity); a pLDDT ≥ 70 gate keeps 13–18% of FOXA2/SOX10/YAP1/BRCA1 rows and 100% of seven other genes, so it selects genes |
| I-05 | predicted `phi` / `psi` | same | the same MSA | 2 | FULL by script | internal consistency PASS (glycine 47.6% vs proline 0.0% positive phi) | Track 1's Q1–Q3 | the consistency check authenticates the column, not the structures |
| I-06 | `approx_secondary_structure` | same | I-05, via a two-box rule in `features/annotate.py` | 3 | FULL (code lines 160–175) | n/a | Track 1 | **hearsay**; not an independent secondary-structure witness. `approx_strand` = extended basin incl. polyproline II |
| I-07 | UniProt experimental `Helix` / `Beta strand` / `Turn`, 6,131 of 19,578 rows (31.3%) | `features/residue_features.csv` | X-ray and NMR structures, via a UniProt curator | 1 | FULL by script | n/a | available to Tracks 1 and 2 | the 68.7% without an annotation is absence of a record, not absence of structure |
| I-08 | `canonical_position`, `reference_sequences.json` | `features/` | UniProt release 2026_04 (fetched 2026-12-01) + Ensembl for PELP1 | 1 | FULL | PASS | all tracks | nothing may key off a bare gene symbol + position; 421 of 3,545 positions shift, 14 have no canonical counterpart |
| I-09 | `protein_length` | `features/residue_features.csv` | the reference sequence | 1 | FULL by script | n/a | all tracks | D-038: every per-gene criterion in this project turned out downstream of it (+0.844). Also ρ(per-gene mean pLDDT, length) = −0.409 |
| I-10 | the 26 CBE-reachable substitutions of 380 | `analysis/codon_reach.py` + Track 1's recomputation + BRCA1 SGE's 149/150 | the standard genetic code | 1, computed three ways | FULL | n/a | Tracks 1 and 2 | **three independent routes agree — the strongest input we hold** |
| I-11 | the +0.441 pooled task-1 ceiling | `DECISIONS.md` D-030 | two sessions, different implementations (+0.441, +0.462) | 1 (our own file) → re-derivable | SECONDHAND (our own document) | n/a | all tracks | must be labelled **pooled**; per-gene ceilings are not estimable (D-034) |
| I-12 | per-gene scoring gates (BRCA1, HNRNPU, MED12 survive all three) | `DECISIONS.md` D-034, D-209 | two sessions after correcting a shared 6× keying error | 1 | SECONDHAND | n/a | all tracks | the per-gene tables **before** that correction are withdrawn; no gene is confidently below the 0.2 reliability floor |

## B. External records opened in this unit

| id | input | origin | read | auth | shared with | note |
|---|---|---|---|---|---|---|
| I-20 | PolyPhen-2 training sets (HumDiv 3,155 / HumVar 13,032 UniProt disease alleles) | Adzhubei 2010, PMC2855889 | **FULL** (whole letter) | PASS | inside CADD, REVEL, MetaSVM | the root of the field's ClinVar circularity |
| I-21 | CADD training set (simulated +1 vs human-derived −1; PolyPhen and SIFT as features) | Kircher 2014, PMC3992975 | PART (3 Methods subsections FULL) | PASS | PolyPhen-2, SIFT | authors state the ClinVar/PolyPhen training overlap themselves |
| I-22 | PrimateAI training set (common human AF > 0.1% + six primate species vs matched ExAC-absent controls) | Sundaram 2018, PMC6237276 | PART (2 Results sections + Discussion FULL) | PASS | ExAC/gnomAD counts | CC BY-NC 4.0 + BaseSpace login wall |
| I-23 | ESM-1b table (42,336 human protein isoforms; UniRef50 masked-language model) | Brandes 2023, PMC10484790 | PART (Main, Methods>ESM1b, 1 Results FULL) | PASS | UniProt sequence universe | the only table that scores isoforms natively; download returned HTTP 401 |
| I-24 | EVE method (jackhmmer × UniRef100, 5 iterations; unsupervised GMM; 3,219 proteins) | `github.com/OATML-Markslab/EVE` README | **FULL** (README) | PASS | AlphaMissense, SIFT, our own MSAs | the **paper** is NOT-OPENED; code is MIT, score licence NOT ESTABLISHED |
| I-25 | VEST training set (HGMD positives vs ESP common negatives at ≥1% AF) | Carter 2013, PMC3665549 | PART (`Results and discussion > VEST` FULL) | PASS | inside REVEL | HGMD → circular |
| I-26 | REVEL (13 constituent scores; "excluding those previously used to train its constituent tools") | Ioannidis 2016, PMC5065685 | ABSTRACT (no PMC body) | PASS | PolyPhen-2, SIFT, VEST, CADD | held out ≠ independent |
| I-27 | MetaSVM (nine scores + allele frequency; labels **not stated** in the abstract) | Dong 2015, PMC4375422 | ABSTRACT | PASS | PolyPhen-2, SIFT | the record read has no field for its labels → silent, not clean |
| I-28 | gnomAD LOEUF / missense o/e; CDS-length adjustment | Karczewski 2020, PMC7334197 | PART (2 sections FULL) | PASS | PrimateAI, MTR, MPC | **gene-level** — becomes a length/essentiality proxy if used per residue |
| I-29 | MTR (31-codon sliding window; 85,000+ Ensembl transcripts) | Traynelis 2017, PMC5630035 | PART (2 Results sections FULL) | PASS | gnomAD counts | the only sub-gene population measure; Ensembl-keyed, so possibly the only table that keys PELP1 natively |
| I-30 | AlphaMissense licence | `zenodo.org/api/records/10813168` (`cc-by-4.0`) and `/8208688` (`cc-by-nc-sa-4.0`); GitHub README (CC BY 4.0) | FULL (all three) | PASS | — | **contradictory across records holding identically sized files** |
| I-31 | CADD licence ("freely available for all non-commercial applications") | `cadd.gs.washington.edu/download` | PART (grep) | PASS | — | plus 81.47 GiB, which does not fit (C: had 24.93 GB free) |
| I-32 | REVEL licence ("freely available for non-commercial use") | `sites.google.com/site/revelgenomics/downloads` | PART (grep) | PASS | — | |
| I-33 | ESM / ESM-1b code licence (MIT) | `github.com/facebookresearch/esm` README | FULL (`License`) | PASS | — | the ESM-1b **table**'s licence is NOT ESTABLISHED |
| I-34 | Q1's availability probe: sizes, HTTP statuses, keying | `C:\Temp\ffff-track2\probe-records\tables.json` | FULL | PASS | Track 2's Q1 | every licence in it is labelled `licence_claim_unverified`; confirmed in `Q6-predictor_census.md` §3 |

## C. Refused, unreachable, or never opened — recorded so the gap is visible

| id | input | status | what was tried | consequence |
|---|---|---|---|---|
| I-40 | AlphaMissense training set | **NOT-OPENED** | Science paper has no PubMed Central record; the GitHub README has no training statement | the field's most-used predictor enters the census with its decisive field blank |
| I-41 | gMVP training set | **NOT-OPENED** | Nature Machine Intelligence paywalled, no PMC record; bioRxiv preprint returned **HTTP 429**; three PMC title-search hits were all the wrong paper | inadmissible for now; the README also states no licence at all |
| I-42 | SIFT method and licence | **ABSTRACT / NOT-OPENED** | both PMC records (PMC311071, PMC168916) have no body; `sift.bii.a-star.edu.sg` returned **HTTP 403** | SIFT is used here only as an upstream input of other candidates |
| I-43 | MPC | **NOT-OPENED** | nothing was fetched | listed so the omission is explicit |
| I-44 | ESM-1b human LLR table files | **login wall (HTTP 401)** | Q1's probe HEAD on the HuggingFace dataset and record page | not downloaded; no attempt to work around the wall |
| I-45 | PrimateAI score table | **login wall** | Illumina BaseSpace account required | not downloaded |
| I-46 | EVE score licence and protein list | **NOT-OPENED** | `evemodel.org` returns a JavaScript-only page; the bulk API returned HTTP 405 | coverage of our 47 genes is unmeasured |
| I-47 | the collaborator's evaluator (`agent/nested_eval.py`) | **NOT-OPENED in this unit** | — | no comparison to their +0.376 is licensed until `BACKLOG.md`'s metric-comparability item is settled |
| I-48 | `ffff-proto5/private/` | **NEVER OPENED, BY RULE** | — | nothing in this track is tuned against the test box |

## D. Standing rules for this register

1. **Append before use.** A number without a row here does not go into a deliverable.
2. **Authenticate before extracting.** Print the fetched record's own title (or the artifact's own
   identifier) and match it to the citation. 3 of 11 memory-derived identifiers failed in this unit.
3. **Provenance travels in the same field as the value.** A licence belongs to the record the bytes
   came from; a figure carries its measure and denominator; an unverified claim is labelled
   unverified **in the same line**, the way Q1's probe did it.
4. **Shared origin cancels corroboration — per quantity, not per analyst.** The same two sessions
   were two witnesses on the pooled ceiling and one witness on the per-gene tables (D-030 vs D-034).
   Before treating an agreement as confirmation, name the input each number passed through.
5. **A zero carries its measure.** "0 of 3,537 positions in a UniProt `Active site` range, after
   canonical translation" is a finding; "no catalytic residues" is not.
6. **`DECISIONS.md` is ours, not a source.** Re-open the record it cites. The 21.4% figure in §2.3 of
   `Q6-CHAIN-OF-CUSTODY.md` is what happens when that rule is skipped once.
