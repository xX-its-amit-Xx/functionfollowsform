# T3-Q5 provenance — where every column came from, and what the data cannot support

Companion to `T3-Q5-perturbseq_register.csv` (14 rows) and `T3-Q5-queries.csv` (47 rows).
Run date **2026-12-02**. Abbreviations are expanded in `T3-Q5-PERTURBSEQ.md`.

## How the files were produced

Four scripts ran against public application-programming interfaces; nothing was downloaded to disk
beyond the JavaScript Object Notation (JSON) responses, and no large file was written (C: was at
24.8 GB free, so the resource guard's disk warning was respected). The resource guard read **WARN**
at the start and **WARN** again mid-run (random-access memory 25.7 GB free, central processing unit
52%); this unit is network-bound with no heavy local compute, so reduced mode was satisfied, and the
guard was re-checked between units as the rule requires.

| script (scratchpad) | what it did | output |
|---|---|---|
| `run_queries.py` | 33 queries: PubMed, Europe PMC, Gene Expression Omnibus (GEO) by cell line and by method | `counts.json` |
| `verify.py` | fetched **every** record returned by 10 of those queries and re-tested the terms against each record's own text | `verified.json` |
| `stage3.py` | first attempt at canonical accessions and ArrayExpress — **produced two measure artefacts, kept for the audit trail** | `stage3.json` |
| `stage4.py` | fixed both: `elink` publication→dataset links, and quoted ArrayExpress queries | `stage4.json` |
| `build_outputs.py` | emitted the two deliverable comma-separated-value files | the CSVs |

All Python ran with `python -P` from a directory separate from any fetched data, per the standing
rule. `T3-Q5-queries.csv` is **generated from the saved JSON, not retyped**, so the counts in the
deliverable cannot drift from what the databases actually returned. Scratch path:
`C:\tb\tmp\1\claude\77f80b9e1769fc35\121a7e04-5730-4448-9dd9-eafd84d153f4\scratchpad\t3q5\`
(session scratch — treat as ephemeral; re-run the scripts rather than trusting the JSON to persist).

## Column by column — `T3-Q5-perturbseq_register.csv`

| column | source | read method | reliability |
|---|---|---|---|
| `dataset_id` | my label, usually the accession | — | computed, not a database identifier |
| `consortium_or_author` | `!Series_contributor` and `!Series_contact_institute` of the GEO record, or the PubMed author list | FULL / PART | high for the 9 GEO rows |
| `accession` | the GEO series record itself, or the Zenodo record, or the Europe PMC record | FULL | high. **Not cited from memory** — the canonical accessions (GSE90546, GSE90063, GSE161824) were each confirmed this run by NCBI `elink` from their PMID |
| `publication` | PubMed metadata for the PMID named in `!Series_pubmed_id` | FULL (metadata), ABSTRACT (text) | high for identifiers; the *content* claims rest on abstracts |
| `read_method` | my record of what I opened | — | this column is the honest one; trust the row only as far as it says |
| `perturbation_type` | `!Series_summary` + `!Series_overall_design` verbatim | FULL for 9 rows, ABSTRACT/SUMMARY for 5 | high where FULL |
| `cell_lines` | `!Series_overall_design` / `!Series_summary` | FULL where stated | **medium overall.** Series-level text often omits the line; sample-level metadata was not systematically read |
| `n_perturbations` | the record where it states a number; otherwise the GEO sample count, which is **not** the same thing | FULL | **low as a perturbation count.** "106 GEO samples" is a count of deposited files, not of perturbations. Stated as such in every cell |
| `single_cell_readout` | `!Series_type` + design text | FULL | high |
| `licence_redistribution` | three verified, from two independent reads: scPerturb CC-BY-4.0 **and** the Replogle 2022 files it carries (both from the same Zenodo record, so **one** verification) plus SELECT-seq CC BY (Europe PMC) | FULL for those three, **not read** for the remaining 11 | **lowest-confidence column in the file.** GEO attaches no explicit licence to a series; I recorded that rather than inventing permission |
| `endogenous_single_aa_change` | my reading of the perturbation description against the endogenous/exogenous distinction | — | **computed judgement, not an observed field.** No repository has such a field; see "silence" note below |
| `our_line_overlap` | intersection of `cell_lines` with the five | — | computed. "UNKNOWN" where the source is silent, never "NO" |
| `can_grade` / `cannot_grade` | my analysis, built on D-018 and D-306 | — | **reasoning, not a cited claim.** Flagged so a reader does not mistake it for a finding |
| `notes` | mixed | — | includes the measure artefacts |

## Column by column — `T3-Q5-queries.csv`

`measure` (A literature-keyword / B repository-by-cell-line / C repository-by-method /
D publication-to-dataset-link), `database`, `query_id`, `query_string_verbatim` (**exactly as sent**,
so the survey is reproducible), `raw_records_returned` (what the engine said),
`verified_after_inspection` (how many survived re-testing the terms against each record's own text;
blank where records were not fetched one by one), `run_date`, `note`.

**The `note` column is load-bearing.** Four endpoints returned counts that do not mean what they
appear to. Quoting a `raw_records_returned` value without its note will produce a false claim. See
"Measure artefacts" in `T3-Q5-PERTURBSEQ.md`.

## Three rules this unit had to apply to itself

**"State the measure with every number, above all a zero."** The headline is written as
"0 … by 47 queries across 6 databases on 2026-12-02", never as "no such dataset exists". The zero is
decomposed into six sub-claims of differing strength, because the aggregate zero hid the finding that
the method exists and only the cell type is wrong.

**"A source that has no field for a fact is silent on it, not evidence."** No repository has a field
for "is this perturbation an endogenous single-amino-acid change". That column is therefore my
inference from the design text in every row, and where the text does not settle it, the cell says
**NOT CONFIRMED** (GSE215253, SELECT-seq) rather than NO. MIX-seq's cell-line composition is
**UNKNOWN**, not NO, because its abstract has no list to be absent from.

**"Before trusting a group difference, list what else differs."** Not a group comparison, but the
analogous trap applies: the three in-line datasets differ from our screen in perturbation type
(regulatory-element knockdown, compound, overexpression), in variant class (non-coding, chemical,
activating hotspot), in time scale (5 days, 24 hours, versus our screen's selection window) and in
readout. Any transcriptional signature borrowed from them carries all four differences.

## What this data cannot support

1. **Not a claim of non-existence.** 47 strings, 6 endpoints, one date. The thinnest point is
   cell-line synonyms: three MELJUSO spellings and **one** HA1E spelling were tried, and a
   demonstrated typo ("H1AE" in GSE306429's own summary) defeated the keyword measure once already.
2. **Not a usability assessment.** No data file was downloaded, no matrix opened, no cell count, batch
   structure or quality metric checked. "GSE285461 could serve as a HAP1 reference panel" is a claim
   about its metadata.
3. **Not a licence clearance.** 11 of 14 rows have unread licence terms, and the 3 that are verified
   rest on only 2 independent reads. Do not redistribute on the strength of this file.
4. **Not a perturbation inventory.** `n_perturbations` is mostly a GEO sample count, which counts
   deposited files.
5. **Not a resolution of GSE215253's coding content** — the one fact that could change the answer.
   Blocked on a full-text read; the human-readable route hit a bot check and was not evaded.
6. **Not stable.** Zhao 2025 postdates u6's searches and is exactly why u6's negative went stale.
   Re-run the scripts; do not re-read this file as current.
7. **Not a substitute for the primary record.** Per the standing rule that our own reports are not
   sources: every number here traces to a GEO series record, a Zenodo record, a Europe PMC record or
   PubMed metadata, and a reader reusing a figure should open that record, not cite this file.

## Source list with read methods

| source | identifier | read |
|---|---|---|
| GEO series GSE215253 | PMID 37137305, doi:10.1016/j.cell.2023.03.035 | record **FULL**, paper ABSTRACT |
| GEO series GSE171452 | PMID 37141313, doi:10.1126/science.adh7699 | record **FULL**, paper ABSTRACT |
| GEO series GSE285461 (+6 siblings) | PMID 40882622 | record **FULL**, paper NOT-OPENED |
| GEO series GSE306429 (+2 siblings) | PMID 41129612, doi:10.1126/science.adi8577 | record **FULL**, paper NOT-OPENED |
| GEO series GSE223492 (+8 siblings) | PMID 36841849 | record **FULL**, paper NOT-OPENED |
| GEO series GSE161824 | PMID 35058622, doi:10.1038/s41587-021-01160-7 | record PART, paper ABSTRACT (u6) |
| GEO series GSE90546 / GSE90063 | PMID 27984733 / 27984732 | records PART, papers ABSTRACT (u6) |
| GEO series GSE285106 | — | PART — opened only to **prove** the hyphen-splitting artefact |
| scPerturb | Zenodo 7041849, 7058382 | Zenodo API **FULL** (title, licence, 38 file names); per-dataset cell-line table **NOT-OPENED** |
| Replogle 2022 | PMID 35688146, doi:10.1016/j.cell.2022.05.013 | paper PART (u6); GEO link verified absent this run |
| MIX-seq | PMID 32855387, doi:10.1038/s41467-020-17440-w | ABSTRACT; cell-line manifest **NOT-OPENED** |
| SELECT-seq preprint | PPR1272374, doi:10.64898/2026.07.07.736965 | Europe PMC record ABSTRACT |
| JUMP Cell Painting | cpg0016-jump | **SUMMARY only** (web search text); primary record NOT-OPENED |
| Human Cell Atlas perturbation efforts | — | **SUMMARY only**; search-level negative |
| NCBI GEO human-readable pages | — | **NOT-OPENED** — browser verification check, not evaded |

Prior internal units (`research/u6-perturbseq.json`, `DECISIONS.md` D-018, D-045, D-015, D-020,
D-300, D-306) were read as **project context**, and per the standing rule that our own reports are
not sources, every externally checkable number above was re-derived from the primary record this run.
Where a figure is carried over from u6 — Replogle's 11,258 perturbations and 85.5%/91.6% knockdown
medians — it is labelled as u6's PART read of the paper and **not** re-verified here.
