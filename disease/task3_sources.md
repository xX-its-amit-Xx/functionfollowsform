# Task 3 ground truth: what DisMech and the functional/proteomic assays can actually carry

Owner: `ffff-cases`, written 2026-12-01 for D-025. Covers my slice: **DisMech** and **functional / proteomic
assay data**. `ffff-features` owns the Genomics 2 Proteins residue-level interface annotations.

Scripts: `disease/parse_dismech.py`, `disease/mine_mavedb.py`, `disease/mave_overlap.py`. Raw data in
`C:\Temp\ffff-cases\` (downloaded, untrusted, kept outside the repo and read with `python -P`).

## The headline, before the detail

1. **DisMech cannot carry task-3 ground truth.** It is indexed by **disease**, not by variant. Across its
   entire 4,257-record knowledge base there are 584 distinct amino-acid-change strings, and they sit in
   free-text prose, not in a structured variant field. It is a source of *candidate mechanism vocabulary*
   and of *pointers to publications*, and nothing more. That is the honest answer to "what is it silent on":
   it is silent on variants.
2. **MaveDB is the real find, and it carries a MEASURED mechanism, not a computed one.** For KRAS and ERBB2
   there are paired **abundance**, **activity** and **binding-to-a-named-partner** assays on the same
   variants. That combination assigns a mechanism class from measurement alone — which is exactly what
   D-014 point 3 wanted and what D-203 showed computed structure cannot deliver for the clinically richest
   genes.
3. **Everything in both sources is retrievable by an agent with a browser in one request.** I verified it:
   a MaveDB per-variant score table came back in 0.32 seconds over plain unauthenticated HTTP, and the
   whole of DisMech is one 17 MB JavaScript file. Per D-025 none of this can be scored as discovery.
4. **Close the BRCA2 Table S1 request to Amit.** It is superseded: MaveDB holds a larger (462-variant) open
   deposit of the same assay family. Obtaining it also forced a correction to my own earlier case study —
   see "A correction I owe" below.
5. **Coverage is narrow.** Only **5 of our 47 genes** have any MaveDB score set at all: BRCA1, BRCA2,
   ERBB2, KRAS, NF2. Measured against the gene list, that is the ceiling on measured mechanism evidence.

## 1. DisMech

What it is, restated from the brief and confirmed on the site: a Monarch Initiative knowledge base,
AI-drafted with human review, CC-BY 4.0, with no peer-reviewed paper found. Every page carries a
non-dismissible disclaimer. **Treated as a pointer throughout, never as evidence.**

**How it serves data.** The entire searchable knowledge base is a single JavaScript file,
`https://dismech.monarchinitiative.org/app/data.js`, 17,152,108 bytes, which assigns a JSON array to
`window.searchData` (4,257 records) plus a `searchMetrics` object. No login, no key, no rate limit
encountered. There is no REST API at `/api`, `/api/v1` or `/download` (all HTTP 404).

**What a record contains**, with how often each field is populated across all 4,257:

| field | non-empty | what it holds |
|---|---|---|
| `name`, `disease_id` | 4,257 / 4,200 | the disease and its MONDO ontology identifier |
| `description` | 4,257 | several paragraphs of prose about the disorder |
| `pathophysiology` | 4,255 | **the mechanism terms** — e.g. for BRCA-mutant prostate cancer: "Homologous Recombination Repair Deficiency", "Genomic Instability", "Synthetic Lethality with PARP Inhibition", "PARP-Androgen Receptor Co-Dependency", "BRCA Reversion-Mediated PARP Resistance" |
| `biological_processes` | 4,164 | process-level terms |
| `cell_types`, `cell_type_ids` | 3,875 | cell types, with ontology identifiers |
| `phenotypes`, `phenotype_ids` | 4,256 | Human Phenotype Ontology terms |
| `genes` | 3,693 | gene symbols implicated in that disease |
| `causal_graph_edges`, `causal_graph_longest_path` | 4,257 | **in the search index these are COUNTS, not graphs** — the values are strings like `"2"`, `"1"`, `"0"` |
| `page_url`, `source_file` | 4,257 | the per-disorder page, and the YAML file it was built from |

**The causal graph is on the per-disorder page, not in the index.** I fetched one
(`/pages/disorders/BRCA-Mutant_Prostate_Cancer.html`, 769 KB): it contains 45 inline SVG elements, 72
mentions of "pathograph", 437 occurrences of `PMID` resolving to **57 distinct PubMed identifiers**, and
1,213 occurrences of "evidence". So the graph and its citations exist, but only per disease page, and
extracting them means parsing SVG and prose rather than reading a field.

**Coverage of our 47 genes:** 25 genes appear in some record's `genes` field, across **185 gene-disease
records**, carrying **1,626 pathophysiology terms** and 348 causal-graph edges (counted as index values).
Per-gene breakdown in `C:\Temp\ffff-cases\probe\dismech_by_gene.csv`.

**What it is silent on — the decisive limitation.** The indexing unit is a disease. A record says "this
disease involves homologous recombination repair deficiency" and "these genes are implicated". It does
**not** say which amino-acid change produces which mechanism. Across the whole file there are 711
HGVS-style and 698 bare one-letter amino-acid strings (584 and 387 distinct), all inside prose. For a task
that asks "why is *this substitution* fatal", DisMech supplies the *vocabulary of possible answers* and a
reading list, not an answer key.

**Verdict:** usable for two things only. (a) A controlled vocabulary of mechanism and pathophysiology terms
per disease, which is worth having because D-012's fixed mechanism class list is still open and this is a
human-reviewed source of candidate classes. (b) A pointer to primary publications per disease, to be opened
and read before anything is believed. Evidence tier: **none on its own**. A DisMech statement is at best
SECONDHAND and must be replaced by the primary record it cites.

## 2. Functional and proteomic assays keyed to a specific amino-acid change

### Where they live

**MaveDB** (`mavedb.org`, API at `api.mavedb.org/api/v1`) is the open registry of multiplexed assays of
variant effect — deep mutational scans, saturation genome editing, base-editing screens — each deposited
with **per-variant scores**. It is the right place to look for exactly what D-025 asks for. Queried all 47
genes through `/target-genes/search` and then `/score-sets/{urn}`, keeping only hits whose mapped HGNC gene
name matches ours exactly.

**Result: 5 of 47 genes, 64 score sets.** BRCA1 7, BRCA2 7, ERBB2 5, KRAS 43, NF2 2. Every one is licensed
**CC0** (public domain dedication) — no restriction on our use, and no barrier to anyone else's.

### The inventory

Score sets that matter, with the fields D-025 asked for. "Direction" is stated because it differs between
assays and getting it backwards inverts every conclusion.

| Gene | URN | Assay type / what it measures | n variants | System | Direction | Publication |
|---|---|---|---|---|---|---|
| BRCA1 | `00000097-0-2` | Saturation genome editing, cell survival | 3,893 | **HAP1** (matches our lines) | low = damaging | PubMed 30209399, Nature 2018 |
| BRCA1 | `00000081-a-2` | Homology-directed repair, fluorescence | 2,820 | reporter assay | low = damaging | PubMed 30219179, AJHG 2018 |
| BRCA1 | `00000081-a-1` | Depletion score, RING + BRCT domains | 1,061 | — | low = damaging | PubMed 30219179 |
| BRCA1 | `00001222-b-2` / `-a-2` | Multiplexed functional / growth assay | 2,271 / 1,427 | — | low = damaging | PubMed 35196514, AJHG 2022 |
| BRCA1 | `00001237-a-1` / `-a-2` | **Imaging: localisation / morphology** (VarChAMP) | 430 / 430 | imaging | per-variant image features | unpublished (2025) |
| BRCA2 | `00001279-a-1` | Saturation genome editing, exons 15-26 | 6,959 | **HAP1** | low = damaging | PubMed 39779857, Nature 2025 |
| BRCA2 | `00001224-a-1` | Arrayed homology-directed repair | 462 | VC-8 hamster + human cDNA | low = damaging (≈1 pathogenic control, ≈5 wild type) | PubMed 38417439, AJHG 2024 |
| BRCA2 | `00001268-{0,a,b,c}-1` | Saturation editing of exon 13, plain / **cisplatin** / **olaparib** selection | 252 each | — | low = damaging | PubMed 37713444, PLoS Genet 2023 |
| BRCA2 | `00001263-a-2` | Saturation genome editing | 871 | — | low = damaging | unpublished |
| ERBB2 | `00001309-a-1` + `-b-1` | **abundance AND activity, paired** | 10,699 + 11,142 | — | low = damaging | Crossref 10.64898/2026.10.04.756099 (2026) |
| ERBB2 | `00000051-b-1` | Helix region scan | 480 | — | — | PubMed 26824389, eLife 2016 |
| KRAS | `00001302-*` | **abundance (12 sets) and activity (4 sets)**, incl. SOS1-activation and LZTR1-knockout backgrounds | ~4,100 each | — | low = damaging | Crossref 10.64898/2026.10.04.756099 |
| KRAS | `00000115-*` | **binding to named partners**: RAF1, RALGDS, PIK3CG, SOS1, LZTR1, plus DARPins — including **binding free energy changes (ΔΔG)** | 3,351–14,859 | bindingPCA | low = weaker binding | multiple |
| NF2 | (2 sets) | — | — | — | — | — |

### Why this is the best task-3 evidence available, and what it buys

D-018 established the hard problem: our log fold change oracle cannot grade task 3, because depletion cannot
distinguish *how* a cell stopped growing. D-203 then showed the computed-structure fallback is unavailable
for the clinically richest genes. The MaveDB assay families answer both, for the few genes they cover,
because **different assays on the same variant separate mechanisms that a single fitness readout merges**:

- **abundance** — is the protein still present? Low abundance means destabilisation or degradation.
- **activity** — does it still do its job? Normal abundance with low activity means a functional lesion in a
  protein that is folded and present: a catalytic or allosteric defect, not a stability defect.
- **binding to a named partner** — which specific interaction is lost? Normal abundance and normal activity
  with reduced binding to RAF1 but not to SOS1 localises the lesion to one interface, by measurement.

That is a decision tree yielding an **observed** mechanism label, where D-014 point 3 could only offer a
computed one. For KRAS it is unusually complete: five named partners, with ΔΔG, on thousands of variants.

**The catch, and it is a real one.** Of the 5 genes with MaveDB data, only **BRCA1 and BRCA2 are essential
in any of our five cell lines** (D-201). ERBB2, KRAS and NF2 are essential in none, so in our screen no
change in them is fatal, so there is no "why is this fatal" to ask. The genes with the best measured
mechanism evidence are mostly genes our screen cannot pose the question for. This is the same three-way
squeeze as D-203, now with a fourth axis, and it should be stated in the specification rather than
discovered by whoever builds the scoring.

### A correction I owe

Obtaining the full BRCA2 deposit forced a withdrawal of my own earlier claim, and the failure mode is the
one D-024 now makes a standing check.

I previously reported that the BRCA2 homology-directed-repair assay "agrees with our screen 5 times out of
5". Those five came from the paper's **Table 1, which lists only the 90 variants the assay found
NON-FUNCTIONAL**, plus one variant the text names as functional. Taking damaged variants from a table of
damaged variants and observing that our screen also finds them damaged is **selection on the outcome**.

The unselected deposit (462 variants, `urn:mavedb:00001224-a-1`) gives **8 exact-substitution overlaps, all
missense, with Spearman correlation between assay score and our log fold change of +0.024** — no
demonstrable relationship. On the assay's own scale (≈1 = the pathogenic D2723H control, ≈5 = wild type;
29.9% of the 462 fall below the paper's non-functional threshold of 1.66):

| change | assay score | our mean LFC | fatal at D-017? | agreement |
|---|---|---|---|---|
| D2723N | 0.887 (damaged) | −1.130 | yes | agrees |
| R2973H | 3.086 (functional range) | −1.242 | yes | disagrees |
| V3079I | 5.158 (most functional of the 8) | −0.830 | just short | disagrees |
| S2522F | 2.851 | −0.321 | no | — |
| R2787C | 2.903 | +0.095 | no | — |

With n = 8 the honest statement is **no demonstrable agreement**, not "they disagree". What survives
untouched is the assay's internal finding that the same residue with different substitutions behaves
oppositely (BRCA2 L3180P non-functional, L3180R normal), because that is internal to the assay and never
depended on our screen.

**One further limitation found, and it is the highest-value piece of work left.** The BRCA2 saturation
genome editing set in **HAP1** — same gene, same cell line as ours, 6,959 variants, saturating — is
deposited with the `hgvs_pro` column **empty on all 6,959 rows**. It is nucleotide-level only. It therefore
cannot be joined at the amino-acid level until the `c.` notation is translated through NM_000059.4
ourselves. Doing that translation is the single most valuable next step for BRCA2: it is the only dataset
that is same-gene, same-cell-line and saturating, and it would re-test the agreement question at an n far
above 8.

## 3. Leakage: what an agent with a browser can retrieve in one query

D-025's blocker. For each source, what a browser-equipped agent gets for free. **I verified the MaveDB case
rather than assuming it**: `GET https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00001268-c-1/scores`
returned HTTP 200, `text/csv`, 17,153 bytes, in **0.32 seconds**, with no login, no key and no referrer
check. The columns are `accession, hgvs_nt, hgvs_splice, hgvs_pro, score` — the answer key format.

| Source | Reachable in one query? | What the agent gets | Consequence for scoring |
|---|---|---|---|
| **MaveDB score tables** | **Yes, verified** — one unauthenticated GET, 0.3 s, CC0 | the complete per-variant score table for any of the 64 score sets | A mechanism or effect label taken from MaveDB **cannot be scored as discovery** for BRCA1, BRCA2, ERBB2, KRAS or NF2. |
| **DisMech** | **Yes** — one GET of a 17 MB JavaScript file | the whole knowledge base: mechanism terms, genes, phenotypes, pointers | Any mechanism *vocabulary* answer is free. Only the mapping from a specific substitution to a mechanism is not, because DisMech does not contain it. |
| **DisMech disorder pages** | Yes, one GET each | causal graph as SVG, 57 PubMed identifiers on the one page I checked | The reading list is free; the reading is not. |
| **ClinVar** | Yes — the same E-utilities calls I used | pathogenic/benign label per variant | Already established as no use for scoring (D-204). |
| **Our own answer key** | **Yes** — Hanna 2021 / Zenodo dataset 4, public, CC BY 4.0 | the held-out log fold change values themselves | The blocker. Tasks 1 and 2 become retrieval with web access on. |

**What this leaves as genuinely unscorable-by-retrieval**, and therefore what task 3 should actually test:

- **The assembly, not the facts.** Each link in a chain may be individually retrievable while the chain as a
  whole exists nowhere. Nobody has written "KRAS G12C has normal abundance, reduced RAF1 binding, and that
  is why this cell line dies": the abundance set, the binding set and the fitness screen are three separate
  deposits. Joining them, and justifying each join, is a real capability.
- **The cross-source disagreements.** My BRCA2 result above is the model: the assay says functional,
  our screen says fatal, and resolving that requires reasoning about what each assay can and cannot see
  (the repair assay is blind to splicing; our screen cannot see death route). No single source states it.
- **Everything with no deposit.** 42 of 47 genes have no MaveDB score set at all. For those, a mechanism
  claim cannot be retrieved because it has not been measured.

**Recommendation on D-025's options**, from my slice: I support the orchestrator's **(a)** — evaluate on the
Broad proprietary set, develop on public data. My reason is narrower than theirs and independent of it:
every source I was asked to mine turned out to be retrievable in a single unauthenticated request, so there
is no configuration of public sources that makes tasks 1 and 2 discovery-scorable with web access on. If
(b) is chosen, task 3's scoring must grade the assembly and the per-link evidence, not possession of the
facts, because possession is free.

## Sources and how each was read

- **DisMech**, `dismech.monarchinitiative.org`, fetched 2026-12-01. `app/data.js` read **FULL** by script
  (4,257 records parsed); one disorder page read **PART** (structure and citation counts, not the prose).
  CC-BY 4.0, AI-drafted with human review, no peer-reviewed paper found. Pointer only.
- **MaveDB**, `api.mavedb.org/api/v1`, fetched 2026-12-01. Metadata for 64 score sets read **FULL** for the
  queried fields. Per-variant scores downloaded for 3 score sets (`00001268-c-1`, `00001279-a-1`,
  `00001224-a-1`) and read **FULL** by script. All CC0. I deliberately did **not** download the BRCA1
  saturation-editing set, which the orchestrator says another session is already handling.
- **Screen table** `C:\Temp\ffff\curated\guide_lfc.csv`, all 230,156 rows, read **FULL** by script. All
  log fold change figures are my own computation.
- Publications are cited by identifier from the MaveDB deposits and were **NOT-OPENED** here, except
  AJHG 2021 (PubMed 33609447), read FULL earlier this session, which is the source of the superseded
  5-of-5 claim.
- No fetched page, record or data file asked me to do anything. The DisMech JavaScript file and the MaveDB
  CSV files are downloaded data and were read as data, in their own directory, with `python -P`, with the
  path passed as an argument.

## 4. Task-3 ground-truth rows: the format, and a worked one from measured data

### The method: a mechanism class assigned by measurement, not by structure

`disease/mechanism_from_assays.py` demonstrates the decision tree on KRAS, the gene with the most complete
assay panel, and writes `disease/kras_measured_mechanism.csv` (3,540 missense changes). The tree:

| abundance | activity | named-partner binding | mechanism assigned |
|---|---|---|---|
| low | — | — | **destabilised or degraded** — the protein is not there, so any downstream loss follows from that |
| normal | low | one or more lost, others kept | **lost interface**, and the partner is named |
| normal | low | none lost | **functional lesion** not explained by abundance or by the tested interfaces |
| normal | normal | one or more lost | **selective interface loss** without measurable activity loss |
| normal | normal | none lost | no measured defect |

Yield over 3,540 KRAS missense changes: 2,376 no measured defect, 807 destabilised, 254 functional lesion,
65 lost interface with a named partner, 9 selective interface loss, 29 insufficient assays. 1,169 changes
have all five assays.

**A limit of the tree, found by checking its output against known biology rather than trusting it.** The
five changes at S17 (H/K/L/M/N) are classified "lost interface: RAF1+SOS1+RALGDS" — normal abundance,
activity near zero, all three partner bindings lost. But S17 is the serine of the P-loop (residues 10–17,
GAGGVGKS) that coordinates the magnesium ion and the β-phosphate of GTP, and S17N is the textbook
dominant-negative RAS mutant. Lose the nucleotide and you lose every effector interaction at once, so the
real mechanism is **lost nucleotide binding** and the three interface losses are its consequence. The tree
mislabels it because the panel has no nucleotide-binding assay.

**Consequence for D-012's still-open mechanism class list:** "all tested partners lost simultaneously, with
normal abundance" must be its own class, meaning an upstream cofactor or nucleotide defect — never recorded
as a sum of separate interface losses. This is also a ready-made hard-tier item, since the plausible answer
is wrong and the right one requires knowing what the P-loop does.

**And a second limit, established not assumed:** the abundance assay cannot be trusted per-variant for
truncations. Binning KRAS's 179 stop-gains by position gives a **U-shaped** profile — median abundance
+1.59 at residues 1–40, +0.65 at 41–80, +0.12 at 81–120, +0.12 at 121–160, +3.08 at 161–188. The high
values at 161–188 are correct, since most of the protein remains. The high values at the extreme
N-terminus (positions 2, 3, 5, 9, 10, 11, all +2.5 to +3.6) cannot be. The cause is untested; reinitiation
at a downstream start codon and a normalisation artefact are both plausible. Missense values show no such
anomaly. Stop-gains are therefore excluded from per-variant mechanism calling — the fourth time D-024's
confound has surfaced in this project.

### The row format

Already in use for case studies, and it is the right answer format per D-025 point 3. Per fatal change, per
named cell line, a list of steps, each carrying: `step` (what happens, in plain words), `evidence` (what was
measured), `tier` (D-001: T1 screen, T2 cell follow-up, T3 single-protein assay), `source` with `read` tag,
and optionally `note`. A row is usable only if **each link has its own evidence**. Two conventions matter:

- **A computed link is labelled computed**, never observed (D-014). In the worked row below, step 4 is
  explicitly my inference from residue chemistry, not a measurement.
- **An open link is left open.** A chain with an honest gap is better ground truth than one completed by
  assumption, because an agent's answer at that step can then be graded as "correctly identified as
  unknown". The worked row leaves the death route open, per D-018.

### The worked row

`casestudies/kras-s145l-measured-mechanism-degradation.json` — KRAS S145L, the most depleted KRAS change in
our own screen (mean LFC −1.525 across five cell lines), with its mechanism measured: abundance 0.188
(below the 10th percentile of 0.381) against activity 0.727 (at the 25th percentile of 0.733). Low abundance
with comparatively preserved per-molecule activity is the signature of a protein made and then destroyed.
Five steps: our screen's observation; the abundance assay; the activity assay that separates "absent" from
"present but broken"; a **computed** structural rationale; and the death route left **open**.

All 8 of our KRAS changes have abundance and activity data, which is an unusually complete join: S145L
destabilised, E76K modestly destabilised, G75K/H94Y/S106F/P110F normal on both assays and not depleted —
four consistent true negatives — and the two stop-gains excluded. Our KRAS coverage includes neither
position 12 nor 13, so the famous oncogenic variants are absent from our data; and KRAS is essential in none
of our five lines (D-201), so its per-gene score has no floor even where an individual change is clearly
depleted.
