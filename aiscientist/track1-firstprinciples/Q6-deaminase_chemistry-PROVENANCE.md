# Q6 — Provenance for `Q6-deaminase_preference.csv`

Where every column came from, how each source was read, and what the file cannot support.
Companion to `Q6-deaminase_chemistry.md`. Written 2026-12-02 by Track 1 Queen Q6.

## The file

`Q6-deaminase_preference.csv` — 25 rows, one per sourced claim, 14 columns. It is a **curated claim
table, not a measurement table**: each row is a statement taken from a primary record, carrying its own
citation, read method and the section it was read from. There are no computed values in it. Nothing in it
was derived from our screen data; Q6 did not open `guide_lfc.csv` or any guide table (Track 1 is forbidden
to, by the agenda's division of labour).

## Columns

| column | where it came from | notes |
|---|---|---|
| `claim_id` | assigned by me, `P01`–`P25` | stable identifiers so the spec and the register can point at single rows |
| `scope` | my summary of the record's own Methods | names the **enzyme and the system**: free enzyme, tethered in a base editor, in vitro or in cells, and which species. This is the column that stops A3A results being read as APOBEC1 results. |
| `claim` | my one-line paraphrase | the verbatim wording, where it exists, is in `note` or in `Q6-deaminase_chemistry.md` §3 |
| `measure` | the record's own Methods or figure legend | **required by the house rule.** States what was counted: percent of total sequencing reads, relative deamination yield, fraction of variance explained on held-out sequences, number of database entries. A value in this file without its measure is unusable. |
| `value_type` | assigned by me | one of `ordinal`, `quantitative`, `qualitative`, `structural`. `ordinal` means an order with no magnitudes — which is the honest type for the headline preference. |
| `value` | the record's running text, figure legend, or database field | **never from a figure image.** No figure panel in any of these papers was opened. |
| `sample_size` | the record's Methods or legend | replicate counts and substrate or site counts as the authors state them |
| `primary_source` | PubMed metadata (authors, journal, volume, pages, year) | retrieved through the PubMed MCP tool |
| `doi` | PubMed `identifiers.doi` | MacGinnitie 1995 has no DOI assigned in the record; its PubMed identifier 7782343 is given instead |
| `read_method` | **my own record of what I actually did** | `FULL` = whole article text read; `PART` = substantial sections read (which sections are named in `section`); `ABSTRACT` = abstract only; `SECONDHAND` = the claim was read inside another paper that cited it; `NOT-OPENED` = the attempt failed and is logged |
| `section` | named explicitly per row | required so a verbatim quote can be checked |
| `mechanism_or_frequency` | assigned by me, and this is the judgement Q6 was asked for | `MECHANISM` = the record states a physical reason. `frequency` = the record reports only a rate or an ordering. `NEGATIVE` = the record establishes an absence, with its measure. |
| `applies_to_our_box` | my judgement from `scope` plus `DECISIONS.md` | `both` = applies to `be3` and `be4`, which share rAPOBEC1; `both, SEPARATELY` = applies to each but the two must not be pooled; `NEITHER` = a different deaminase, listed only so it is not imported by mistake |
| `note` | mixed: verbatim quotes, and my caveats | verbatim quotes are marked with quotation marks inside the field; everything unquoted is mine |

## How each source was read, and what failed

| source | how reached | read | what was and was not available |
|---|---|---|---|
| Komor 2016, *Nature* 533:420-424, doi 10.1038/nature17946 | PubMed Central PMC4873371 via the PubMed tool | **FULL** | complete running text, Methods, all Extended Data figure legends, main figure legends. **Figure images not opened**, so Fig. 2a/2b magnitudes are unavailable. |
| Komor 2017, *Science Advances* 3:eaao4774, doi 10.1126/sciadv.aao4774 | PubMed Central PMC5576876 | **FULL** | complete running text, all figure legends, Methods. Supplementary figures S1–S7 and tables S1–S6 not opened. |
| Gehrke 2018, *Nature Biotechnology* 36:977-982, doi 10.1038/nbt.4199 | PubMed Central PMC6181770 | **FULL** | complete running text, Online Methods, figure legends. Supplementary figures not opened. |
| Shi 2017, *Nature Structural & Molecular Biology* 24:131-139, doi 10.1038/nsmb.3344 | PubMed Central PMC5296220 | **PART** | Introduction, Results, Discussion and figure legends read by targeted sentence extraction over the retrieved full text. Methods read only in part. Figure images not opened. |
| Arbab 2020, *Cell* 182:463-480, doi 10.1016/j.cell.2020.05.037 | PubMed Central PMC7384975 | **PART** | Results, STAR Methods and supplemental discussion read by targeted sentence extraction over the retrieved full text (150 KB; too large to read whole). Figure images and heat maps not opened, so **no per-motif numeric rates were obtained.** |
| Wolfe 2020, *NAR Cancer* 2:zcaa027, doi 10.1093/narcan/zcaa027 | PubMed Central PMC7556403 | **PART** | Introduction, Materials and Methods, Results, Discussion and figure legends read by targeted sentence extraction, plus an exhaustive string search for any 5′-preference statement (result: none). |
| MacGinnitie 1995, *JBC* 270:14768-14775, PMID 7782343 | PubMed metadata | **ABSTRACT** | full text not attempted (1995 JBC; the publisher route for the other JBC paper already returned 403) |
| Harris 2002, *Molecular Cell* 10:1247-1253, doi 10.1016/s1097-2765(02)00742-6 | PubMed metadata; full text attempted at cell.com | **ABSTRACT**; full text **NOT-OPENED** | `https://www.cell.com/molecular-cell/fulltext/S1097-2765(02)00742-6` returned **HTTP 403 Forbidden**. Not retried, not circumvented. |
| Petersen-Mahrt & Neuberger 2003, *JBC* 278:19583-19586, doi 10.1074/jbc.C300114200 | PubMed metadata; full text attempted via DOI → Elsevier | **ABSTRACT**; full text **NOT-OPENED** | the DOI redirected to `linkinghub.elsevier.com`; `https://www.sciencedirect.com/science/article/pii/S0021925820799710` returned **HTTP 403 Forbidden**. Not retried, not circumvented. |
| RCSB Protein Data Bank | Search API v2 and Data API, `search.rcsb.org` and `data.rcsb.org`, queried 2026-12-02 | **FULL** | two independent queries plus the per-entry core record for all 9 returned identifiers |
| UniProt | REST API `rest.uniprot.org`, queried 2026-12-02 | **FULL** | entry P38483 feature table, fields `ft_act_site` and `ft_binding`, including the evidence codes |

**Consequence of the two 403s, stated plainly.** The two papers that *first established* APOBEC1's
single-stranded-DNA target preference are the two I could not open. Everything in this file about the free
enzyme's preference (`P04`) is therefore either an abstract or a sentence read inside Komor 2016, which
cites them. That is the weakest link in the chain, and it is the link closest to the question Track 3
asked. It is marked `SECONDHAND` and `NOT-OPENED` in the row. If this hand-off ever needs to carry a
number rather than an order, **those two papers are what must be obtained**, through a library route, not
by retrying the publisher.

## What this data cannot support

- **No magnitudes.** The file contains no numeric per-5′-base rate for rAPOBEC1, because no primary record
  states one in text. `value_type` is `ordinal` for the headline rows precisely so that this is visible in
  the data rather than only in prose.
- **No row-level prediction.** Nothing in this file maps to a position in one of our 47 genes. It is 25
  claims about an enzyme, not 19,578 predictions about variants.
- **No independent corroboration structure.** Five of the frequency rows come from two laboratory lineages
  (Komor 2016 + Komor 2017; Harris 2002 + Petersen-Mahrt 2003). Rows sharing a lineage are **one estimate**
  (D-034). The `primary_source` column is the field to check before counting agreements.
- **No species transfer for magnitudes.** `P22` records that human APOBEC1 is a far weaker DNA mutator
  than rat. Rows scoped to human A3A, human A3B or human APOBEC1 may support the *direction* of an effect
  in rAPOBEC1 and must not be used for its *size*.
- **No claim that an absence is a refutation.** `P20` and `P21` are absences with their measures attached.
  `P21` in particular means the APOBEC1 structure paper has **no field for** the 5′-preference question.
  That is silence.
- **No validation path inside this box.** There is no editing-efficiency readout in the source dataset, so
  nothing in this file can be tested against our data without going through the lethality label, which is
  the leakage channel. See `Q6-deaminase_chemistry.md` §6 item 5.
