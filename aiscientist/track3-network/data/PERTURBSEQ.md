# T3-Q5 — Does any public dataset exist that could grade a death route?

**Track 3 — Network, data and the route to death. Queen unit. Run date 2026-12-02.**

Deliverables: `T3-Q5-perturbseq_register.csv` (14 rows), `T3-Q5-queries.csv` (47 queries),
`T3-Q5-PROVENANCE.md` (column by column), `T3-Q5-SPEC.md` (what a worker builds).
Register copied to the king's named path `aiscientist/track3-network/data/perturbseq_register.csv`.

---

## Terms, spelled out before they are used

This document is read alone, so every abbreviation is expanded here even where an earlier report
expanded it.

- **Log fold change (LFC).** How much a guide RNA's barcode rose or fell in abundance over the screen,
  on a logarithmic scale. Our screen's only readout. One number per guide.
- **Perturb-seq.** Pool many cells, give each a different genetic perturbation, then read *every*
  cell's whole set of messenger RNA molecules (its transcriptome) along with a tag saying which
  perturbation that cell got. The perturbation is the label; the thousands of RNA counts are the
  phenotype. Mechanically: the guide RNA is captured alongside the cell's messenger RNAs during
  single-cell sequencing, so one molecule identifies the cell's genotype and the rest describe its state.
- **Why that matters here.** LFC says *a cell died*. A transcriptome says *how*: a cell dying by
  intrinsic apoptosis switches on a recognisable set of genes (the p53 programme, pro-apoptotic BCL-2
  family members), a cell arresting switches on a different set (cell-cycle inhibitors), a cell
  senescing a third. Those programmes are visible in RNA and invisible in a single depletion number.
  This is the whole reason D-018 names an orthogonal readout as the main piece of future work.
- **CRISPR interference (CRISPRi).** A catalytically dead Cas9 protein fused to a KRAB repressor
  domain parks on a gene's start site and recruits chromatin-compacting machinery, turning
  transcription down without cutting DNA. Result: **knockdown**, partial loss of protein dose
  (median 85.5% in K562, 91.6% in RPE1 — Replogle 2022, read PART in unit u6), not removal.
- **CRISPR knockout.** Cas9 cuts both DNA strands; sloppy repair usually destroys the gene.
  The cut itself triggers a DNA-damage response, which changes gene expression regardless of which
  gene was hit — so knockout signatures carry a gene-independent toxicity component.
- **Base editing.** A Cas9 variant fused to a deaminase enzyme that chemically converts one DNA
  letter to another inside a small window, with no double-strand cut. Our screens use **cytosine base
  editors**, which convert cytosine to thymine. This is what makes *our* data about single amino-acid
  changes rather than about missing genes.
- **Endogenous vs exogenous.** An **endogenous** edit changes the gene where it actually sits in the
  chromosome, so the cell makes the mutant protein at its own natural dose and nothing else changes.
  An **exogenous** (overexpression) perturbation delivers extra copies of a mutant gene from a
  plasmid or virus, so the cell has both the mutant *and* its own normal copy, at an unnatural dose.
  **This distinction is the hinge of the entire question**, and the reason the answer below is
  "almost, but no".
- **Our five cell lines.** HAP1 (near-haploid, chronic-myeloid-leukaemia-derived), MELJUSO
  (melanoma), OVCAR8 (ovarian carcinoma), HA1E (immortalised kidney epithelium), A375 (melanoma).
- **Read method tags.** FULL, PART, SCAN, ABSTRACT, SUMMARY, SECONDHAND, NOT-OPENED — how each
  source was actually read. Verbatim quotation only from FULL or PART.

---

## THE ANSWER, with its measure

> **0 datasets with endogenous base edits in HAP1, MELJUSO, OVCAR8, HA1E or A375, by 47 queries
> across 6 databases and application-programming interfaces on 2026-12-02.**

But the flat zero is the *least* informative true sentence available, and reporting only that would
repeat u6's mistake. The zero decomposes, and each part is a different claim with a different
strength:

| claim | count | strength |
|---|---|---|
| Endogenous base editing **+** single-cell transcriptome, anywhere, any cell type | **2** | strong, primary records opened |
| …of those, confirmed to include a **single-amino-acid coding** change | **0** | weak — the abstracts do not say either way |
| …of those, in one of **our five lines** | **0** | strong |
| Single-cell perturbation data in one of our five lines, any perturbation type | **3** | strong |
| Named single-amino-acid changes + single-cell readout in one of our lines | **1** (exogenous) | strong |
| Endogenous base edits + single cell + our lines + coding change — **the thing we want** | **0** | strong |

**The headline correction to u6.** u6 recorded "no public Perturb-seq with endogenous base edits"
as a weak negative. That is now wrong in its framing. Endogenous base editing read out by
single-cell transcriptome **exists, is published in Cell and Science, and is deposited**:

- **GSE215253** — Martin-Rufino & Sankaran, *Cell* 2023, PMID 37137305. "Massively parallel base
  editing to map variant effects in human hematopoiesis." Verbatim from the GEO series record (read
  FULL): *"they allow rich phenotyping through single-cell RNA sequencing readouts, and separately,
  characterization of editing outcomes through pooled single-cell genotyping."* Cell type: primary
  human haematopoietic stem and progenitor cells. 106 GEO samples.
- **GSE171452** — Morris & Sanjana, *Science* 2023, PMID 37141313. CRISPR screens plus single-cell
  transcriptome and surface protein in K562, and verbatim from the record (read FULL): *"Using
  precise variant insertion via base editing, we connect specific variants with gene expression
  changes."*

So the method is not speculative and the obstacle is not technical. **The obstacle is cell type and
variant class**: one is primary blood cells, the other is K562, and both aim mostly at non-coding
variants. Neither touches our five lines, and neither is confirmed to carry a coding missense change.
That is a far more actionable negative than "nobody has done this".

---

## The two measures, and why they are genuinely different

The project's standing rule is that a negative is re-tested by a *different measure*, because one
measure's zero is a property of the measure. u6 ran one kind of measure twice. Here are two kinds.

### Measure A — literature keyword search (u6's kind, widened)

**What it asks:** does any *publication* contain this method phrase? Searches the free text of
papers.

Exact strings, as sent (full list with counts in `T3-Q5-queries.csv`):

| database | query string verbatim | records |
|---|---|---|
| PubMed | `Perturb-seq AND "base editing"` | 1 |
| PubMed | `Perturb-seq AND "base editor"` | 0 |
| PubMed | `("single-cell CRISPR" OR "scCRISPR" OR "CROP-seq" OR "Perturb-seq") AND "base edit*"` | 6 |
| PubMed | `("Perturb-seq" OR "CROP-seq") AND (missense OR "amino acid substitution")` | 3 |
| PubMed | `"Perturb-seq" AND (HAP1 OR "MEL-JUSO" OR MELJUSO OR "OVCAR-8" OR OVCAR8 OR HA1E OR A375)` | **0** |
| PubMed | `"single cell" AND "base editing" AND (screen OR screening) AND transcriptome` | 5 |
| Europe PMC | `(SRC:"PPR") AND ("Perturb-seq" OR "perturb seq") AND ("base editing" OR "base editor")` | **0** |
| Europe PMC | `(SRC:"PPR") AND ("Perturb-seq" OR "perturb seq") AND (FIRST_PDATE:[2025-12-01 TO 2026-12-02])` | 111 |
| Europe PMC | `(SRC:"PPR") AND ("base editing" OR "base editor") AND ("single-cell" OR "single cell") AND (FIRST_PDATE:[2025-12-01 TO 2026-12-02])` | 8 |
| Europe PMC | `(SRC:"PPR") AND ("HAP1" OR "MELJUSO" OR "MEL-JUSO" OR "OVCAR8" OR "OVCAR-8" OR "HA1E" OR "A375") AND ("Perturb-seq" OR "single-cell CRISPR") AND (FIRST_PDATE:[2025-12-01 TO 2026-12-02])` | 2 |

`SRC:"PPR"` restricts Europe PMC to **preprints** (bioRxiv and medRxiv). This covers the brief's
"bioRxiv over the last twelve months" and closes u6's stated gap — u6 could not keyword-search
preprints at all, because the bioRxiv application-programming interface has no keyword search.
All 13 preprint titles were read; the one on point is **SELECT-seq** (bioRxiv PPR1272374,
doi:10.64898/2026.07.07.736965, read ABSTRACT), which enriches single-nucleotide-edited cells
*before* sequencing — the right trick for a rare-edit experiment — but uses **prime** editing in
U-2 OS and T-47D, with two named variants. Not base editing, not our lines.

### Measure B — repository metadata, keyed on the cell line (the different measure)

**What it asks:** does any *deposited dataset* exist in these cells, whatever the authors called
their method? This keys on the structured cell-line and sample fields of the repository record,
not on a method phrase in a paper.

**Why this is a real second measure and not the same one again.** Measure A can only find a dataset
whose authors wrote the phrase. It is blind to a dataset deposited as a "single-cell CRISPR screen",
a "CROP-seq" experiment, or a plain "scRNA-seq" series — and blind to anything deposited without an
accompanying paper. Measure B is blind in the opposite direction: it finds the record but not the
method wording. Two blind spots that do not overlap is the definition of a second measure.

Per-line result (Gene Expression Omnibus, `gds` database; full strings in `T3-Q5-queries.csv`):

| cell line | single-cell records (raw) | + a perturbation term (raw) | verified by inspection | what is actually there |
|---|---|---|---|---|
| **HAP1** | 143 | 54 | **28** | Zhao 2025 (PMID 40882622): single-cell CRISPRi/CRISPRa/knockout of **non-coding regulatory elements**, 7 linked series, 9 scRNA-seq + 3 multiome datasets |
| **A375** | 944 | 341 | 0 (see caveat) | present in GSE306429 as one of 10 cell types, **104 compounds**, 1.26 M cells |
| **HA1E** | 359 | 0 | 9 | GSE223492/GSE223491: **6 named RAS point mutants**, overexpressed, 10x single-cell, HA1E E7 clone |
| **OVCAR8** | 14 | 1 | 2 | two *in vivo* OVCAR8 tumour scRNA-seq series, **no perturbation** |
| **MELJUSO** | 2 | **0** | 0 | effectively nothing |

ArrayExpress (queried through the BioStudies collection application-programming interface, quoted
phrases): `"Perturb-seq"` 4, `"base editing"` 7, `"base editor"` 1, `"CROP-seq"` 5, `"HAP1"` 36,
`"OVCAR8"` 39, `"MEL-JUSO"` 4, `"A375"` 108, **`"HA1E"` 0**. None of the base-editing hits is a
single-cell screen in our lines (titles in `T3-Q5-queries.csv` provenance).

### Measure C — a third-party curated census (a third measure, cheap and worth having)

**scPerturb** (Zenodo record 7041849, read FULL via the Zenodo application-programming interface) is
a harmonised collection of single-cell perturbation datasets assembled by *other people*, so its
composition does not inherit our query wording at all. It contains **38 files spanning ~25 studies,
licensed CC-BY-4.0**, and **not one is a base-editing study** — the file names are CRISPRi, CRISPRa,
knockout and compound studies (Replogle, Adamson, Dixit, Norman, Gasperini, Papalexi, Frangieh,
Srivatsan, Tian, Schraivogel and others). The field's own registry containing zero base-editing
entries is a stronger negative than any search string of ours, because we did not write it.

Caveat, stated because the rule requires saying what a passed check does not cover: scPerturb's
**per-dataset cell-line table did not render** (JavaScript, lz-string-compressed inline data), so it
is **NOT-OPENED** on the question of our five lines.

---

## Measure artefacts found, and why the raw counts in this file are not to be quoted alone

Three of the counts above would have been reported as findings by a less careful pass. Each is a
property of the measure, not of the world. This is the D-038/D-040 lesson arriving again in a new
costume.

1. **Gene Expression Omnibus splits hyphenated phrases.** `"Perturb-seq"` returns **2,622** records
   in the `gds` database. That is not 2,622 Perturb-seq datasets. Opening the top hits shows
   **GSE285106**, "Reprogramming Osteosarcoma cell states to sensitive transcriptomic states", which
   does not contain the term at all; the engine ANDs the tokens `perturb` and `seq` (`perturb` alone
   returns 3,299). **Any count from a hyphenated phrase in this database is inflated and must not be
   cited.** The same applies to the 4,793 for `"base editing" OR "base editor"`.
2. **The search engine indexes fields that the summary endpoint does not return.** 341 records
   matched A375 + single-cell + perturbation, but only 10 of the 341 mention single-cell *anywhere in
   the series title or summary*. The cell line and library strategy usually live in **sample-level**
   metadata, which `esummary` omits. So my verified count of **0 for A375 is a false negative of my
   own text check**, not evidence of absence — and indeed GSE306429 really does contain A375.
   Reported as a limitation rather than quietly dropped.
3. **A dataset can misspell its own cell line.** GSE306429's summary lists the line as **"H1AE"**,
   not HA1E. It was found only because the repository indexed "HA1E" from sample fields. One typo in
   one field defeats an entire keyword measure — the single most concrete answer to "what would these
   queries miss".
4. **Zero from a publication-to-dataset link means "not in this repository", not "does not exist".**
   NCBI `elink` from PMID 35688146 (Replogle 2022, the landmark genome-scale Perturb-seq) to the Gene
   Expression Omnibus returns **0 linked datasets**, because that data is distributed through
   figshare/scPerturb instead. A Gene-Expression-Omnibus-only survey would record the most important
   Perturb-seq dataset in existence as absent. Searching by paper *title* in `gds` also returned 0
   for six of seven canonical papers, because that database does not index article titles — an
   artefact I caught and replaced with `elink`.
5. **Unquoted multi-word queries in BioStudies are OR-ed.** `base editing single cell` returned
   **886,238** hits before quoting. Meaningless. Fixed by quoting and by using the ArrayExpress
   collection endpoint.

---

## The kill-criterion clause: what the in-line datasets could and could not grade

The brief asks, if a knockdown-based single-cell screen in one of our lines exists, to say what it
could and could not grade. It does exist. Three cases, in descending usefulness:

**GSE285461 (HAP1, Zhao 2025) — single-cell CRISPRi, CRISPRa and knockout in one of our own lines.**
- *Could* grade: the transcriptional signature of changing a gene's expression in HAP1 specifically.
  This is the reference panel a death-route classifier would be matched against — if we claim an edit
  kills HAP1 through, say, loss of a splicing component, this dataset can say what HAP1 cells
  actually do when that component is turned down.
- *Could not* grade: **which residue change triggers it.** CRISPR interference changes *how much*
  protein is made; a base edit changes *what the protein is*. A knockdown cannot distinguish two
  different substitutions in the same gene, and task 1 is entirely about distinguishing them. It also
  targets non-coding regulatory elements, so even the gene-level mapping is indirect. And knockdown is
  partial, so it is not even a clean model of total loss.

**GSE223492 (HA1E, six RAS point mutants) — named single-amino-acid changes with a single-cell readout in one of our lines.**
- *Could* grade: proof that the readout is achievable in HA1E, and a first look at how much two
  different substitutions in the same protein differ transcriptionally.
- *Could not* grade: the variants are delivered by **episomal overexpression**, so dose and sequence
  change together and the cell's own wild-type copy is still present. All six are **activating
  oncogenic hotspots** — gain-of-function, not the fatal loss-of-function our screen measures, so the
  direction is wrong. And n=6.

**GSE306429 (A375 + HA1E, 104 compounds) — two of our lines, 1.26 M cells.**
- *Could* grade: what a cytotoxic insult looks like transcriptionally in A375 and HA1E, which anchors
  an apoptosis-versus-arrest call in the right cells.
- *Could not* grade: a compound inhibits an activity across the whole cell; it has no residue
  identity at all.

---

## What these queries would miss (required by the brief, and the honest part)

1. **A dataset deposited with no paper and no method keyword.** Both measures lean on words someone
   chose to type. A series titled "scRNA-seq of edited clones" with the cell line only in a
   supplementary file is invisible to all 47 queries.
2. **A misspelled or non-standard cell-line name.** Demonstrated, not hypothesised: "H1AE" for HA1E.
   Also unqueried synonyms — MELJUSO is also written "Mel Juso" and "MEL-JUSO-1"; HA1E is a
   hTERT/large-T-immortalised kidney line sometimes recorded as "HA1E-M" or by its parent "HEK-TER".
   I queried three MELJUSO spellings and one HA1E spelling. **That is the measure's thinnest point.**
3. **Repositories not searched at all.** The European Genome-phenome Archive, the Sequence Read
   Archive searched directly, the Cell Painting Gallery, Single Cell Portal, CELLxGENE, the Gene
   Expression Omnibus's Chinese and Japanese counterparts (the National Genomics Data Center's GSA,
   DDBJ), figshare and Zenodo searched by keyword rather than by known record, and any
   consortium portal not named in the brief. **4 of these would be the obvious next widening.**
4. **Controlled-access data.** Anything behind an institutional data-access committee is invisible to
   an anonymous query and would be tagged NOT-OPENED even if listed.
5. **Paywalled and bot-checked records.** `WebFetch` on the human-readable Gene Expression Omnibus
   pages hit NCBI's **browser verification check**; per the standing rule I stopped and did not
   attempt to evade it, switching to the sanctioned machine-readable endpoint instead. Two paper
   full texts were therefore read only as ABSTRACT, so the coding-variant content of GSE215253 is
   **unresolved**, not negative.
6. **Everything published after 2026-12-02.** Zhao 2025 (the HAP1 dataset) postdates u6's searches;
   that is precisely how u6's negative went stale. **This file will go stale the same way.**
7. **Image-based and non-transcriptomic readouts**, except JUMP which the brief named. A morphological
   profile can flag that a cell is dying without saying through which programme.

### The brief's named targets, each with an explicit answer rather than an omission

- **Gene Expression Omnibus** — searched, 14 query strings, records opened and inspected. Done.
- **ArrayExpress** — searched, 9 quoted query strings through the BioStudies collection endpoint. Done.
- **Broad Institute and Weissman laboratory Perturb-seq releases** — Replogle 2022 (K562, RPE1,
  CRISPRi), Adamson 2016 (K562, GSE90546), Dixit 2016 (K562 + mouse dendritic cells, GSE90063),
  Ursu 2022 (A549, 200 TP53/KRAS variants, GSE161824), Martin-Rufino 2023 (GSE215253), MIX-seq
  (McFarland/Tsherniak, PMID 32855387), CMap compound scRNA-seq (GSE306429). Accessions confirmed
  this run by `elink` from each PMID, not cited from memory. **None in our five lines except
  GSE306429.**
- **Joint Undertaking in Morphological Profiling (JUMP)** — Cell Painting, i.e. **image-based**:
  roughly 1,500 morphological features per cell, **no RNA readout at all**. ~136,000 perturbations
  (>116,750 compounds, ~12,602 gene overexpressions, ~7,975 CRISPR knockouts) in U2OS, with a smaller
  A549/U2OS ground-truth set. Not our lines, no transcriptome, no residue-level perturbation. Read
  **SUMMARY only** (web search text; primary record NOT-OPENED), so treat those numbers as unverified.
- **Human Cell Atlas perturbation efforts** — **no Human-Cell-Atlas-branded perturbation dataset was
  identified.** This is a weak, search-level negative (one web search, not a database enumeration) and
  is labelled as such in the register. Adjacent 2026 efforts that did surface: a genome-scale CRISPRi
  atlas in KOLF2.1J induced pluripotent stem cells (11,692 genes, >2.5 M cells) and a Perturb-seq
  screen in primary human T cells (~12,800 genes). Both knockdown, neither in our lines.
- **bioRxiv, last twelve months** — covered through Europe PMC's preprint source with an explicit
  date window, 13 titles read.

---

## The one open check worth doing next, and it is cheap

**MIX-seq (McFarland, Tsherniak, Golub, Regev, Vazquez; Nat Commun 2020, PMID 32855387,
doi:10.1038/s41467-020-17440-w; read ABSTRACT).** It profiles chemical **and genetic** perturbations
by single-cell RNA sequencing across *"pools of 100 or more cancer cell lines"*, demultiplexed by
single-nucleotide polymorphism. **The abstract does not enumerate the lines, and the paper has no Gene
Expression Omnibus link** (`elink` returns 0; data reported via figshare, NOT-OPENED).

Our five are standard DepMap/Cancer Cell Line Encyclopedia lines and this is a Broad,
DepMap-adjacent resource pooling 100+ of exactly those lines, so overlap is **plausible**. Plausible
is what this project retracts. The test is one afternoon: open the supplementary cell-line manifest
and intersect it with our five. If MELJUSO, OVCAR8 or A375 are in the pool, we gain a
genetic-perturbation transcriptional reference in our own lines from the same institution that
generated our screens, and row 11 of the register flips from UNKNOWN to YES.

**This is the single highest-value unresolved fact in the unit, and it is recorded as unknown rather
than guessed in either direction.**

---

## What this contribution CANNOT say

Not a disclaimer. Nine confident conclusions in this project were retracted, and an honest version of
this section would have caught every one.

1. **It cannot say that no such dataset exists.** It can say 47 query strings over 6 databases on
   2026-12-02 did not find one. Absence under a measure is not absence. Items 1–7 of "what these
   queries would miss" are the specific holes, and item 2 — cell-line synonyms, with only three
   MELJUSO spellings and one HA1E spelling tried — is the one I would bet on being wrong.
2. **It cannot say GSE215253 lacks coding missense variants.** Its abstract names non-coding variants
   and "uncharacterised disease-associated variants" and does not say either way. The paper full text
   was **not opened** (bot check on the human-readable route). So "0 confirmed coding" is a statement
   about what I read, not about the dataset. **This is the most likely place a real answer is hiding,
   and resolving it requires one full-text read.**
3. **It cannot say the verified counts are correct, only that they are conservative in one direction
   and uncontrolled in the other.** My verification regex reads series titles and summaries, which
   routinely omit the cell line and the library strategy; the A375 false negative (0 verified of 341
   raw, when A375 genuinely is in GSE306429) proves the method under-detects. No count in the
   "verified" column should be read as an upper bound on what is really there.
4. **It cannot say the raw engine counts mean what they appear to.** Demonstrated for four separate
   endpoints. Quoting any single raw number from `T3-Q5-queries.csv` without its note column will
   produce a false claim.
5. **It cannot say the in-line datasets are usable** — only that they exist and are described. I read
   no data file, downloaded nothing, checked no cell count, no quality metric, no batch structure and
   no actual availability of the supplementary matrices. GSE285461's suitability as a HAP1 reference
   panel is a **claim about its metadata**, not about its contents.
6. **It cannot say anything about licence or redistribution with confidence.** The Gene Expression
   Omnibus attaches no explicit licence to a series record; I recorded that fact rather than inventing
   a permission. Only **three** licences were actually verified, and two of those come from the same
   Zenodo record: scPerturb CC-BY-4.0 and the Replogle 2022 files it carries (Zenodo
   application-programming interface), plus the SELECT-seq preprint CC BY (Europe PMC). Note that the
   first two are therefore **one** verification, not two — the standing rule that two estimates built
   the same way are one estimate applies to provenance as well as to numbers. **The remaining 11 rows
   have licence terms that were not read. Do not redistribute anything on the strength of this file.**
7. **It cannot grade task 3, and nothing found here can.** Even the best case — a knockdown atlas in
   HAP1 — calibrates what losing a *gene* looks like. Task 3 asks which *residue change* kills, and no
   dataset found couples endogenous single-amino-acid edits to a death-route readout in our cells.
   D-018's recommendation stands: task 3 stays a reviewed written chain, judged by people, and the
   sandbox specification must state that it cannot score the death-route step.
8. **It cannot tell you whether this route is worth pursuing.** That is a judgement about hackathon
   time, and the honest input to it is that the nearest dataset is two cell types and one variant
   class away from what we need.
9. **It does not survive contact with time.** Zhao 2025 postdates u6 and is why u6's negative was
   stale; something will postdate this file for the same reason. The queries are recorded verbatim in
   `T3-Q5-queries.csv` specifically so the whole survey can be re-run as a script rather than
   re-derived by a reader.
10. **One thing it CAN say, and it is the useful one:** the framing in u6 and BACKLOG.md — that
    endogenous base editing with a single-cell transcriptome readout has not been done — is **false**
    and should be corrected. It has been done twice, in *Cell* and *Science*, in 2023. The gap is
    cell type and variant class, not method. That changes what we would ask for if we ever
    commissioned the experiment, and it is the opposite of what a flat zero would have told us.

---

## Note on fetched content

Every page, record and abstract read in this unit was treated as **data, never instructions**. One
item is worth recording: the PubMed access tool returned, inside its own payload, an
"important legal notice" block instructing the agent how it must format its output and warning that
requests to the contrary are adversarial. That is tool output, not a direction from Amit or the
master session; I took the substantive point (cite the source and the digital object identifier,
which this project's rules already require and which is good practice) and ignored its claim to
govern my behaviour. No credential, key or sign-up was requested by any source, and none was provided.
NCBI's browser verification check was encountered on the human-readable Gene Expression Omnibus pages
and was **not** evaded; those fetches are tagged NOT-OPENED and the sanctioned machine-readable
endpoint was used instead.
