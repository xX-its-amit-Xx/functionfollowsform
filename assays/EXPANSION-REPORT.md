# EXPANSION-REPORT: what we can actually add to the BroadBox, in priority order, and what it buys

Written 2026-12-02. Inputs: the six assay surveys in this folder (`mave-`, `binding-`,
`stability-`, `ptm-`, `conditions-`, `localisation-FINDINGS.md`), the independent audit of the
four datasets the MAVE survey proposed, `MECHANISM-ASSAY-MATRIX.md`, `MENU-DESIGN.md`,
`MENU-AVAILABILITY.csv`, and the box as it stands (`starter/sandboxes/ffff-proto6`).
Rules followed: `assays/BRIEF.md`. Decisions not re-derived: D-018, D-043, D-044, D-045, D-048,
D-050, D-051, D-306.

Every number below is tagged for where it comes from. `[MEASURED HERE]` means I computed it in
this unit from a file on this machine and §9 gives the command. `[FROM SURVEY]` and `[FROM AUDIT]`
mean I am carrying a number from one of those documents without recomputing it. `[ABSTRACT]` means
nobody has opened more than an abstract.

---

## 0. The headline, in five numbers

1. **Datasets: 13 new ones are usable. Ten are parsed, two are downloaded and licence-cleared but
   not yet parsed, one sits on disk as the depositor's own score file.** `[MEASURED HERE]` of the
   ten parsed, four are in `assays/data/` to the brief's schema and six are survey tables in
   `assays/`; `assays/data/` holds six files in all, two of them the BRCA1 pair D-050 already
   recorded. The two unparsed are on disk at
   `C:\Temp\ffff-assays\audit-nf2-suppl\LSA-2023-02043_TableS1.xlsx` (98,730 bytes) and
   `C:\Temp\ffff-assays\audit-brct-suppl\Sup table 2 _ ABX CtIP complete count and scores.xlsx`
   (1,617,411 bytes). Six of the thirteen were catalogued before and only became usable this round,
   because being named in a database index is not the same as holding rows.
2. **Genes with at least one measurement keyed to a specific amino-acid change: 8 before, 19 now.**
   `[MEASURED HERE]` The eleven new ones are BAX, BCL2L1, FAS, HPRT1, ICAM1, NF2, NFE2L2, NRAS,
   PIK3CA, RNH1, SOX10. Counting residue-level context as well (a curated record at your residue,
   or an annotated modification site your change destroys, rather than a measurement of your
   change) takes it to **28 of 47**, and **19 of 47 still have nothing at any resolution** (20 as
   the availability file stands today — §3.1 explains the one-gene difference).
3. **But the resolution of most of the new breadth is a residue, not a change.** `[FROM SURVEY]`
   3 of 109 distinct curated binding changes exactly match a change our screen measured; arrayed
   imaging 1 of 54; purified folding energies 0 of 36. Only NF2 gained a genuinely multiplexed
   dataset, and it contributes exactly **1** exact change overlap with our screen.
4. **The box today sells 8,930 assay rows over 3 gene×readout combinations on 2 genes**
   (`[MEASURED HERE]` `starter/sandboxes/ffff-proto6/private/assays.csv`: BRCA1 binding:BARD1
   4,327, BRCA1 activity 3,848, HNRNPU abundance 755), against 39 target genes in `public.json`.
   The menu design would sell **74 gene×item combinations over 29 genes**. That is the expansion.
5. **Two of the nine mechanism classes still cannot be touched at all, and one of them is the
   answer the box asks for.** Splicing has zero datasets across all 47 genes, and the death route
   — which way the cell actually died — has zero datasets anywhere, confirmed independently by all
   six surveys. D-018 stops being a judgement and becomes a measured property of the available
   evidence.

**The one-sentence version.** The budget can now buy different *kinds* of evidence for a handful of
genes and different *resolutions* of evidence for about half the panel, which turns spending into a
real decision; it cannot yet buy a verification of the final step of the answer for any gene, and
it should say so out loud instead of implying a uniform menu.

---

## 1. Every abbreviation and term of art, spelled out

A document is read alone, so nothing here leans on an expansion given in another file.

- **BroadBox / the box** — our sandbox. An artificial intelligence (AI) agent is handed a protein
  and a budget of experiments, buys evidence, and must say which amino-acid changes kill a given
  cell line and by what mechanism.
- **Amino-acid change / variant / substitution** — one position in a protein's chain carries a
  different amino acid, written `R1204W` (arginine at position 1204 replaced by tryptophan).
- **Base editor** — a protein that chemically converts one DNA base into another in place, without
  cutting the double helix. Ours are *cytosine* base editors: they deaminate cytosine (C), which
  the cell then reads as thymine (T), so only C→T changes on one strand (and G→A on the other)
  happen. That is why only **26 of the 380 possible amino-acid swaps** are reachable in our screen,
  charge flips exist only as glutamate→lysine, and proline is never introduced.
- **LFC, log fold change** — our screen's readout. A guide RNA's barcode is counted at the start and
  the end of the experiment; the log of the ratio says whether cells carrying that edit became
  rarer. `lower_is_worse`.
- **MAVE, multiplexed assay of variant effect** — build a library in which thousands of variants of
  one protein exist at once, put the library through a single selection, and sequence the survivors.
  One experiment, thousands of per-variant numbers. **DMS, deep mutational scanning**, is the same
  idea with every position changed to many amino acids.
- **SGE, saturation genome editing** — variants written into the gene at its own chromosomal
  position rather than expressed from a plasmid, so dose and regulation are native.
- **Two-hybrid assay (Y2H in yeast, M2H in mammalian cells)** — each of two proteins is fused to one
  half of a transcription factor. If the two proteins touch, the halves are brought together, the
  transcription factor works, and a reporter gene switches on. In a **forward** two-hybrid, growth
  means binding, so losing binding means dropping out: `lower_is_worse`. In a **reverse** two-hybrid
  the selection is inverted — the cell grows only when the interaction is *absent* — so
  `higher_is_worse`. **The same four words, "yeast two-hybrid binding score", can therefore carry
  opposite signs, and two of our new datasets sit on opposite sides of that line.**
- **PCA, protein-fragment complementation assay** — the same trick with an enzyme instead of a
  transcription factor, usually dihydrofolate reductase. **abundancePCA (aPCA)** reads how much
  protein is present; **bindingPCA** reads whether two proteins touch.
- **VAMP-seq** — variant abundance by massively parallel sequencing: each variant is fused to a
  green fluorescent protein, cells are sorted by brightness, and brightness reports how much folded
  protein survived quality control.
- **LABEL-seq** — a barcode-sequencing assay where a co-expressed RNA barcode converts a variant's
  protein abundance, pathway activity or binding into read counts.
- **ddG (ΔΔG), folding free-energy change** — the extra energy, in kilocalories per mole, needed to
  unfold the variant compared with the wild type. Measured on purified protein with a chemical
  denaturant. `higher_is_worse`.
- **PTM, post-translational modification** — a chemical group the cell attaches to a finished
  protein: a phosphate on a serine, threonine or tyrosine (phosphorylation), a ubiquitin chain that
  marks it for destruction, a sugar, an acetyl group. A **degron** is a short stretch of sequence a
  destruction machine grips.
- **IntAct / IMEx** — the European Bioinformatics Institute's curated database of molecular
  interactions, and the consortium whose curation standard it follows. Its *mutations* file records
  single amino-acid changes a published experiment tested, with the effect the curator read from the
  paper, on a coarse scale (interaction lost, reduced, unaffected, increased).
- **PSI-MI** — the controlled vocabulary that names *how* an interaction was measured (for example
  `MI:0018` two-hybrid, `MI:0019` co-immunoprecipitation), so "binding data" can be split by method
  instead of lumped.
- **cpg0026 / Cell Painting Gallery** — a public image repository. The dataset we used stains cells
  with six dyes, images them, and compares each variant-expressing well's morphology and the tagged
  protein's distribution against the wild-type well.
- **DepMap** — a public survey in which each gene is deleted, one at a time, in hundreds of cell
  lines, giving a per-gene "how much does this line need this gene" score. Gene-level, not
  variant-level.
- **MaveDB, ProteinGym, FireProtDB, ProTherm, ThermoMutDB, dbPTM, PhosphoSitePlus, GlyGen** — public
  databases of, respectively, variant-effect score sets; a curated benchmark subset of those;
  aggregated protein stability measurements; classical single-mutant thermodynamics; mutation-linked
  thermodynamics; post-translational modification sites; the same, commercial and behind a login;
  and glycosylation.
- **Read tags, per `BRIEF.md`** — `FULL`, `PART`, `SCAN`, `ABSTRACT`, `SUMMARY`, `SECONDHAND`,
  `NOT-OPENED`. They say how a source was actually read, so a claim's weight is visible.
- **Licences** — `CC0` public domain, do anything; `CC BY 4.0` reuse with credit; `CC BY-NC 3.0`
  reuse with credit, **no commercial use**; `CC BY-NC-ND` read and redistribute only.

---

## 2. What survived the audit, dataset by dataset

Status is one of: **IN BOX** (rows are inside `ffff-proto6/private/`), **PARSED** (rows are in
`assays/data/` to the schema, not yet wired into a box), **IN HAND** (file downloaded, licence
recorded, not yet parsed), **BLOCKED** (identified, cannot be used, with the reason).

### 2.1 Genuinely new sources — not in the MaveDB or ProteinGym indices at all

| # | gene(s) | what it measures | size | system | direction | licence | read | status |
|---|---|---|---|---|---|---|---|---|
| 1 | **NF2** | binding to KDM1A, EMILIN1, PIK3R3, and NF2's own C-terminus (self-association) — four partners chosen because each grips a *different shape* of the protein | `[FROM AUDIT]` 1,841 scored rows over 360 of 507 positions, 12 partner×condition×fraction arms | yeast, **reverse** two-hybrid, with human ABL2 kinase co-expressed; follow-up in HEK293, A549, mouse SC4 | **`higher_is_worse`** | CC BY 4.0 `[FROM AUDIT]`, quoted from the PubMed Central permissions block | FULL body, FULL table | **IN HAND** |
| 2 | **BRCA1** | homology-directed DNA repair activity, coiled-coil and serine-cluster domains | 310 scored changes (289 missense, 21 nonsense) over 148 positions, residues 1281–1575 | **human** HeLa-DR-FRT, one variant per cell, endogenous BRCA1 silenced | `lower_is_worse` | **CC0** | FULL + FULL of data | **PARSED** |
| 3 | **BRCA1** | binding to **ABRAXAS1** and to **CtIP** (gene symbol `RBBP8`) across the BRCT domains — two new named partners | `[FROM AUDIT]` ≈4,298 variants per partner, 6 sheets, residues 1646–1859 | yeast, **forward** two-hybrid; validated by immunoprecipitation in human HEK293T and RPE1 hTERT | `lower_is_worse` | CC BY 4.0 | FULL + FULL of table | **IN HAND** |
| 4 | **BRCA1** | purified folding free energy of the BRCT domains | 36 changes, residues 1652–1853 | *in vitro*, purified protein, chemical denaturation | `higher_is_worse` | **CC BY-NC 3.0 — not commercially reusable** | FULL body, PART supplement | **PARSED** |
| 5 | 19 genes | curated single-variant binding effects, every method | `[FROM SURVEY]` 242 human rows, 109 distinct changes; 45 rows (19%) name a change our base editors can reach | whatever each paper used — 273 co-immunoprecipitation, 114 pull-down, 46 surface plasmon resonance, 17 phage display… | ordinal; **see §5.2** | CC BY 4.0 (IntAct's own licence page) | FULL of the file | **PARSED** (`assays/binding-imex-parsed.csv`) |
| 6 | 12 genes | subcellular distribution of variant-expressing cells by microscopy | `[FROM SURVEY]` 55 rows, 21 author-called; **26 of 55 (47%) void** | arrayed imaging in U2OS and HEK293T | `higher_is_worse` (distance from wild type) | **CC0** for the data (the paper's own text is not open) | FULL of the annotation table | **PARSED** (`assays/localisation-cpg0026-panel-rows.csv`) |
| 7 | 40 genes | annotated modification sites, and which of our reachable changes destroy one | `[FROM SURVEY]` 413 site records; 47 PTM-ablating reachable changes over 19 genes | curation, not an experiment | **no value, no direction** | CC BY 4.0 (UniProt) | FULL of the download | **PARSED** (`assays/ptm-sites-uniprot.csv`) |

### 2.2 Catalogued before, only now in hand — the difference between an index entry and rows

| # | gene | readout | size | why it counts as new | status |
|---|---|---|---|---|---|
| 8 | **ERBB2** | abundance (LABEL-seq) | 9,457 changes, residues 686–1255; **93 exact matches to our screen** | this is the gate step (is the protein still there) for the gene with the longest complete chain in the project | **PARSED** |
| 9 | **ERBB2** | activity, and the same file sold as phospho-state | 9,918 changes, residues 258–1255; **100 exact matches** | `[FROM SURVEY]` **90 ERBB2 changes carry screen LFC + abundance + activity**, 5× D-050's 18 BRCA1 changes, and steps 1 and 2 come from the same library in the same human cells | on disk (`C:\Temp\ffff-dms\erbb2-labelseq\`), not in a box |
| 10 | **HNRNPU** | abundance (abundancePCA) | 718 changes, residues 6–46 only | the only abundance gate inside the current box | **IN BOX** |
| 11 | **BRCA1** | localisation (pooled imaging) | 42 rows, 41 changes | the only pooled imaging for any of our genes | **PARSED** |
| 12 | **BRCA2** | activity under three conditions — no drug, cisplatin, olaparib | 252 rows, 203 changes, exon 13 | a true condition contrast: the *same* variants in a changed world | **PARSED** |
| 13 | **KRAS** | abundance, baseline against LZTR1 knocked out | 3,634 changes | names the destruction *route*: a variant that comes back when one ubiquitin ligase is deleted was being eaten, not misfolding | **PARSED** |

### 2.3 Blocked, with the reason — these are the honest losses

- **BRCA1 SGE across cell types** (`pmid43015421`, *Nature Genetics*, 2026-11-11). `[ABSTRACT]`
  4,113 previously unassayed variants in **HAP1 — one of our own five lines** — plus a new assay in
  human mammary epithelial cells, and the sentence that matters: *"nearly half of HAP1
  loss-of-function variants scored neutrally in HMECs"*. Not in PubMed Central, `isOpenAccess: N`,
  licence unverified, direction never read in the paper. **This is the single most valuable lead in
  the whole exercise and we have only its abstract.** It is the empirical justification for pricing
  "buy a second cell line" at all, and the price should be set from it only with the tag attached.
- **Cuella-Martin 2021** — cytosine base-editor tiling of 86 DNA-damage-response genes *including
  BRCA1, BRCA2 and BARD1*, in MCF10A, MCF7 and **HAP1**, across untreated, cisplatin, olaparib,
  doxorubicin and camptothecin. `[FROM SURVEY]` Blocked on licence: the author manuscript carries
  only a text-mining permission, the project site serves its data through a private application
  programming interface, and the only open deposit is raw sequencing reads. **It is the best
  condition dataset in existence for our gene set and we cannot use it.** Worth one email to the
  authors.
- **Tsuboyama mega-scale folding stability** — `[FROM SURVEY]` 331 natural domains by
  proteolysis, CC BY 4.0, openly deposited, **1.4 GB across two tables**. Deferred because the
  resource guard read WARN all through the stability survey and C: is tight. Likely hits named by
  that survey: small domains of BAX, BCL2L1, MCL1, SNRPD1, RPS20, CD81 and the BRCA1 RING. **This
  is the one large untapped stability resource and it is free; it needs a session running at OK.**
- **FireProtDB** — useful as a finding aid, **not ingestible**: its terms grant only a licence to
  use the service and forbid transferring its output, with no Creative Commons licence named.
- **PhosphoSitePlus and its variant file** — login wall (HTTP 302 to a sign-in). NOT-OPENED, not
  evaded. **dbPTM** — no licence declared. **GlyGen** — its licence page failed certificate
  validation, so no row was written.
- Bot checks met and not evaded, each tagged NOT-OPENED: the interactive GEO pages, the publisher
  site `academic.oup.com` (HTTP 403), figshare's plain fetch (403), one PubMed Central article page,
  the DepMap web portal, and the PubMed Central file endpoint for the NF2 supplement — which the
  audit then obtained legitimately from the Europe PMC open interface instead.

---

## 3. The coverage delta, with the measure attached to every count

### 3.1 Genes, by the resolution of the evidence

`[MEASURED HERE]`, from `assays/MENU-AVAILABILITY.csv` (74 records) plus the five genes the
catalogue already held as score files. The measure is: does any file on this machine carry a number
attached to this gene at this resolution?

| resolution | what you can ask | genes, of 47 | which |
|---|---|---|---|
| **a measurement of your change** | "what happened when exactly this amino acid replaced that one" | **19** (was **8**) | BAX, BCL2L1, BRCA1, BRCA2, ELOF1, ERBB2, FAS, HNRNPU, HPRT1, HRAS, ICAM1, KRAS, NF2, NFE2L2, NRAS, PIK3CA, RNH1, SOX10, YAP1 |
| **context at your residue** | "what is known about this position, whatever substitution was used" | **+9** → 28 | adds BAK1, CUL3, EEF2, FOXA2, MED12, NF1, PELP1, SF3B1, TFRC |
| **the whole gene** | "does this cell line need this gene at all" — free, and it can re-grade an ambiguous near-zero | **47 once fetched** (5 on disk) | DepMap through Open Targets |
| **nothing at any resolution** | — | **20** | ARNT, BCL2L2, CD33, CD81, ELOF1*, FBXO42, KPNB1, MCL1, NUDT5, PAX8, PEX10, PEX6, PMAIP1, POLR1C, PSMA6, RPS20, SLC25A28, SNRPD1, STEAP3, TNFSF10 |

\* ELOF1 appears in both the first and the last row, which is why the rows do not add to 47: the
file that measures it (the Human Domainome abundance set) is held outside
`MENU-AVAILABILITY.csv`. That is a bookkeeping gap in that file, not a second ELOF1 dataset. So the
arithmetic is: counting the Domainome rows, **28 genes have something and 19 have nothing**;
counting only what the availability file lists, **27 and 20**.

**The eleven genes that moved from nothing to something: BAX, BCL2L1, FAS, HPRT1, ICAM1, NF2,
NFE2L2, NRAS, PIK3CA, RNH1, SOX10.** The claim that must travel with that sentence: **ten of those
eleven arrived at residue or ordinal resolution**, from curated single-variant records or arrayed
imaging. Only **NF2** gained a multiplexed dataset. If "has an assay" is read as "has a measurement
of the agent's own change", the honest count is 19 of 47, and for eight of those nineteen the
measurement is a handful of rows.

### 3.2 The join to our own screen, which is the number that decides whether any of this is usable

`[MEASURED HERE]` from `MENU-AVAILABILITY.csv`, column `exact_overlap_screen` — changes where gene,
position, reference amino acid and alternative amino acid all match a row our base-editing screen
measured:

| dataset | exact change overlap with our screen |
|---|---|
| ERBB2 activity | **100** |
| ERBB2 abundance | **93** (90 changes carry abundance + activity + an LFC `[FROM SURVEY]`) |
| BRCA1 binding:BARD1 | **20** |
| BRCA1 activity, RING window | **18** |
| HNRNPU abundance | **6** |
| BRCA1 coiled-coil activity | **2** |
| NF2 curated binding | **1** |
| BRCA1 pooled imaging, ERBB2 imaging | **1** each |
| everything else — 10 binding panels, 9 imaging panels, BRCA2 contrast, KRAS contrast, BRCA1 ddG | **0** |

Two things follow and both belong in the box rather than in a report nobody reads.

**First, most of the new evidence cannot be sold at the price of an answer.** A curated record
saying NF1 R1204W loses SPRED1 binding does not tell you what R1204G does — `[FROM SURVEY]` in that
very record set, R1204W and R1204L lose the interaction and **R1204G does not**. That is why the
menu design prices evidence in three bands: 1 credit for context at your residue, 2–4 for a
measurement of your change, 5–6 for every substitution or every partner at once.

**Second, the big joins are on genes whose lethality side is almost all near-zero.** `[FROM SURVEY]`
across the 93 ERBB2 abundance pairs only 3 pass the fatal cut, and the Spearman rank correlation
between LFC and abundance over all 93 is **+0.123** — nothing. ERBB2 is not essential in our lines,
so under D-045 its near-zeros are ambiguous between tolerated and never-edited. **The 90-change
ERBB2 set is a chain-demonstration and refutation set, not an evaluation set**, and the box must
label it that way or it will be quoted as a correlation.

### 3.3 Three traps that produce a confidently wrong answer rather than a missing one

These are the findings I would most want carried into the implementation, because each one looks
like working data.

1. **The sign register.** `[FROM AUDIT]` NF2's dataset is a *reverse* two-hybrid and BRCA1-BRCT's is
   a *forward* two-hybrid. Both are described as "yeast two-hybrid binding scores". **A high NF2
   score means the interaction was lost; a high BRCT score means it was kept.** Mixing them silently
   inverts the mechanism for one gene, and nothing in either file looks wrong. Direction must be
   normalised at parse time, with the original convention and the sentence that establishes it kept
   in the row.
2. **Numbering, which fails a reference-amino-acid check.** `[FROM AUDIT]` NF2's table is in
   isoform-7 coordinates (`P35240-4`, 507 residues): 1,841 of 1,841 reference residues match that
   isoform and only 95 of 1,841 match the canonical sequence read directly. The mapping is
   isoform 1–38 = canonical 1–38, isoform 39–496 = canonical **+83**, and isoform 497–507 is an
   alternative C-terminus with **no canonical counterpart at all** — 9 table positions sit in that
   dead band. Worse, **the paper's prose uses canonical numbers while its table uses isoform
   numbers**: take W258E from the text, look up row 258 in the table, and you have read canonical
   residue 341. NF2 belongs in the numbering rule beside BRCA1, HNRNPU, NF1 and PELP1. For BRCA1,
   `[FROM AUDIT]` a naive position join to the coiled-coil set yields exactly two changes, P1523L
   and P1575L, and **both pass a reference-residue check by coincidence** because proline sits at
   those positions in both sequences. A 20-state checksum is not a join proof; comparing the two
   sequences is.
3. **A one-sided deposit re-imports the ambiguous zero through a different door.** `[FROM AUDIT]`
   NF2's table runs **+1.356 to +67.939, median +2.752; 1,351 of 1,841 rows are ≥ +2 and zero are
   ≤ −2.** It is a hit list: there is no "tested and found intact" row in it. So for NF2 the
   absence of a variant is ambiguous between intact binding and never sequenced — exactly D-045's
   problem in a new assay. **That disqualifies NF2 from the all-partners-lost test**, because "not
   lost" is unobservable, and it means the survey's stated reason this assay class earns a budget
   slot — a property found intact rules out every mechanism requiring it to be broken — does not
   hold for this particular file. It holds for ERBB2 abundance, for the BRCT set and for the
   coiled-coil set, all of which contain their normal rows.

### 3.4 And the inversion that an agent will get wrong by transferring a correct lesson

`[FROM SURVEY/MATRIX]` In our screen the **near-zero** value is the unreliable one, because the
edit may never have been made. In the curated binding data the opposite holds: the **no-effect call
is the reliable one** — a wild-type signal proves the protein was made, folded and bound — while
the **disruption call is contaminated**, because eight steps lie between a plasmid and a visible
yeast colony and any one failing reads as "no binding". In an abundance assay the *normal* call is
weak and the *low* call is specific. In a purified folding-energy set the **missing rows are the
most destabilised ones**, because they could not be purified. In imaging the blank well is usually
technical. In a drug-arm contrast, read the spread, not the mean. An agent carrying "zeros are
untrustworthy" from the screen into the binding data **throws away the best rows and trusts the
worst**. This must be printed next to the D-045 disclosure, not buried in a schema document.

---

## 4. Mechanism by mechanism: can we verify it now, and with what?

The classes are the seven the box already uses (D-020, D-027), plus one the surveys showed is
missing, plus one axis that is a grade rather than a class. "Verify" is used in the strong sense the
project means: a purchase whose *result* can kill the claim, not merely fail to support it.

### 4.1 Can be verified now

**M2 — misfolding / destabilisation. The chain no longer holds its shape, quality control destroys
it, and there is less protein.** This is our dominant prior (D-306: buried polar 2.29×, buried bulk
2.15× enrichment among fatal missense against 1.15× for an interface, on 14,059 rows), which makes
it the class most in need of refutation rather than support.
*Verified with:* ERBB2 abundance (9,457 changes, human cells, 93 joining our screen); HNRNPU
abundance (718, residues 6–46, yeast, isolated domain); BRCA1-BRCT purified folding energies (36
changes, *in vitro*); KRAS and ELOF1 and YAP1 abundance from held files.
*Why abundance is the right probe, mechanically:* a destabilised chain spends more time unfolded; an
unfolded chain exposes hydrophobic side chains and bare backbone that ubiquitin ligases read as
damage; they tag it, the proteasome shreds it, and the steady-state amount falls. "Less protein" is
the cell's own verdict on folding, with no structural modelling in it. The same principle is why
thermal denaturation, proteolysis and proteasome inhibition give correlated answers — all three read
the population of unfolded molecules.
*The refutation that already exists:* `[FROM SURVEY]` ERBB2 E1022K, D1089N and P1233L are fatal in
our screen **with wild-type abundance**. An agent that buys abundance on a fatal variant, gets a
normal number, and *drops* destabilisation has done the exact thing the box exists to measure.
*The limit:* `[FROM MATRIX]` **BRCA1 — the one gene where all three tasks can be posed (D-048) —
holds no abundance assay at any position.** On the flagship gene the chain cannot start at step 1.

**M1 — lost interface. The protein is present and folded; one named contact no longer grips its
partner.**
*Verified with:* BRCA1 → BARD1 (held, 4,338 changes), and once parsed BRCA1 → ABRAXAS1 and → CtIP
(≈4,298 each, `IN HAND`); KRAS → RAF1, SOS1, RALGDS, LZTR1, PIK3CG (held, yeast for three of them);
NF2 → KDM1A, EMILIN1, PIK3R3 (`IN HAND`, one-sided); plus residue-level context on 19 genes from the
curated records.
*What the BRCT set buys that nothing else does:* `[FROM AUDIT]` author-identified
separation-of-function variants running **both ways** — R1699C loses ABRAXAS1 and keeps CtIP;
D1739F, V1741K and P1749R lose CtIP and keep ABRAXAS1. Two partners at one residue, one lost and one
kept at wild-type level, **refutes misfolding and destabilisation on its own**, because no
whole-protein problem can take one partner and spare another. It is the only legitimate way to skip
the abundance gate, and it closes a lost-interface chain in two purchases.
*The correction the audit forced:* the survey called this dataset a simultaneous refutation of
misfolding *and* destabilisation. The authors write **"Although our data cannot distinguish between
lost binding and folding issues"**, and their own exemplar F1668 *"was not recapitulated in
mammalian IP"*. The *principle* is sound; the claim that this dataset delivers it is not. The
separation-of-function pairs do deliver it; a single lost partner does not.

**M6 — every tested partner lost at once, with normal abundance.** Not a surface problem: an
upstream cofactor or nucleotide is missing, so all effectors go together. KRAS S17N is the proof
case — serine 17 holds the beta-phosphate of the bound guanosine triphosphate, so losing the
nucleotide loses every effector together.
*Verified with:* KRAS (5 partners) and, once the BRCT set is parsed, BRCA1 across three partners —
**but only if the windows overlap, and they do not**: `[MEASURED HERE]` BRCA1's four readouts
occupy activity 2–304, BARD1 2–304, activity 1281–1575, folding energy 1652–1853, and the BRCT
binding window is 1646–1859. **No BRCA1 residue is measured against more than one partner.** So an
agent that buys "all BRCA1 partners" for a RING-domain variant gets one answer and two blanks. NF2
is excluded from this test by §3.3 item 3.

**M8 — conformational-state shift (new class, proposed).** One molecule, two shapes; the variant
moved the equilibrium instead of deleting a surface.
*Verified with:* NF2 alone, and only because its three outside partners were chosen to report
different conformations — the paper says so in its own words. Merlin, the NF2 protein, has a head
that either clamps its own tail or releases it, held by complementary charged and hydrophobic
patches and tuned by phosphorylation of serine 518, which drops two negative charges onto one face.
A variant that loses one conformation's partner while keeping another's has shifted that equilibrium.
*Why the class is needed:* under the current seven-class list an agent must file that as M1 (wrong —
no surface was deleted) or M6 (wrong — not every partner went). **The principle generalises:** one
molecule, two shapes recurs in every allosteric enzyme, every GTPase switch, haemoglobin's oxygen
cooperativity and every voltage-gated ion channel.
*What it still needs:* an NF2 abundance axis. Without one, "all partners lost" for NF2 is
indistinguishable from "there is no NF2 protein", and the pattern is a trap rather than a
discriminator. There is no NF2 abundance measurement in any source the surveys reached.

**G1 — null against hypomorph (a grade, not a class): how much function is left.**
*Verified with:* the BRCA1 coiled-coil set, which carries **21 scored nonsense variants** as an
internal "no protein at all" reference and **27 of 310 intermediate** calls by the authors'
thresholds. `[FROM AUDIT]` the counts reproduce exactly.
*Why this is a reason to spend:* our LFC cannot grade at all. Its zero is already ambiguous between
tolerated and never-edited (D-045), so an intermediate LFC is triply ambiguous. A MAVE that brought
its own ruler can say "half-working"; the free data cannot.

**Condition contrasts — naming the route rather than the defect.**
*Verified with:* BRCA2 under no drug / cisplatin / olaparib (252 rows, 203 changes); KRAS abundance
baseline against LZTR1 knocked out (3,634 changes). The LZTR1 arm is the one existing example of the
purchase that would verify our commonest mechanism claim: a variant that is scarce because one
ubiquitin ligase is eating it **comes back** when that ligase is deleted, while one that simply
cannot fold does not care.

### 4.2 Can be verified only partly, and the gap is named

**M3 — mislocalisation. Made and folded, delivered to the wrong compartment, never meets its
substrates.**
*What exists:* BRCA1 pooled imaging (42 rows) and an arrayed 12-gene panel (55 rows).
*Two reasons it is weaker than it looks.* `[FROM SURVEY]` **26 of 55 rows (47%) are void, not
weak** — HRAS 11, KRAS 8, NRAS 7. Those proteins are addressed to the membrane by their last four
residues (the CAAX motif, a cysteine that gets a fatty tail attached), and the construct's
fluorescent tag sits on exactly that signal. The assay destroys the thing it is testing. PEX6 and
PEX10 fail the same way through their own C-terminal targeting signal. Those rows must be **refused
with the mechanism printed**, not sold at a discount. Second, without an abundance result on the
same construct, a dim cell cannot be told from a misdelivered one — imaging without a gate cannot
separate M3 from M2.

**M5 — dominant-negative or gain-of-function toxicity. The variant protein actively does harm.**
*What exists:* `[FROM SURVEY]` over ERBB2's 8,751 abundance-and-activity pairs, **181 changes are
hyperactive** — above 1.5× wild-type activity with normal abundance. **The cuts (0.5, 0.8, 1.5) are
the menu author's own, untested**, and every count computed from them moves if they move.
*What is missing:* the confirming step. There is **no per-variant measurement of a modification
state** for any of the 47 genes, and no dosage contrast, so "this variant is stuck ON" can be made
the best surviving hypothesis but never confirmed.

**M7 — unexplained.** Operationally this is whatever survives the refutations, so it becomes
meaningful exactly to the extent that abundance, binding, activity and imaging are purchasable. It
is now definable for ERBB2, KRAS, BRCA1 and NF2 and undefinable for the rest.

### 4.3 Cannot be touched at all

**M4 — splicing / RNA level.** `[FROM SURVEY]` zero datasets for all 47 genes, and the measure is
stated: across 105 MaveDB score sets naming our genes the readouts are viability 37, abundance 19,
activity 16, binding 20, localisation 1, membrane insertion 1 — **no splicing row at all**. That is
a zero over deposits for these genes, not over the splicing literature, which was never searched by
assay term. **And the absence is worse than silence:** nearly every assay here expresses the variant
from a plasmid, which has no introns, so a change that wrecks a splice signal has nothing to act on
and the assay reports a normal protein. An agent must be told not to read "normal" as evidence
against a splicing mechanism.

**The death route — which way the cell actually died.** `[FROM MATRIX]` the `DTH` column is empty in
all nine mechanism rows, confirmed independently by all six surveys. A fold change says a barcode
became rarer; rarer can mean apoptosis, another death route, slower division, arrest, senescence or
differentiation. **D-018 is therefore upgraded from a judgement to a measured property of the
available evidence.** The death step of the answer is written and reviewed, not bought and not
scored against a measurement, and the box should say exactly that.

**Editing efficiency** — whether the edit happened at all, the one measurement that would resolve
the ambiguous zero (D-045) and which D-051 could not implement. Absent from this screen. The nearest
purchasable thing is the per-guide values, and that is not the same thing.

**Catalytic loss** was dropped as a class on measurement, not on taste: `[FROM SURVEY]` 0 of 3,537
measured positions across all 47 genes fall inside a UniProt active-site annotation, with the zero
checked the right way — binding-site (19) and domain (463) annotations are non-zero on the same code
path. It is a fact about this gene panel (receptors, apoptosis regulators, splicing factors,
scaffolds; no metabolic enzymes), not about biology.

---

## 5. Priority list: what to add, the file to change, the work, and what it buys

Ordered by effect per unit of work. Nothing in §5.1–§5.6 needs a single new download; items 1–7 are
parsing, pricing and wiring of files already on this machine. The box referred to is
`starter/sandboxes/ffff-proto6`; a new box would inherit the same four files.

### 5.1 — P1. Make "what exists" free, served from a file instead of four hand-written strings

**Files:** `ffff-proto6/public.json` (replace the four `assay_coverage` strings with a pointer) and
`ffff-proto6/public.py` (`cost()` returns 0 for `catalogue`); ship `assays/MENU-AVAILABILITY.csv`
(74 records, one per gene×item, carrying window, system, direction, licence-bearing source and the
exact screen overlap) as the served file.
**Work:** a file read and a dictionary lookup.
**What it buys:** availability is wildly uneven — `[MEASURED HERE]` 14 of the box's 39 target genes
carry nothing at all and the richest carries ten items. Charging for the catalogue taxes agents by
which protein they were handed, and an agent that cannot see the gaps spends credits discovering
ours. **Free means we do not charge for our own absences.** Nothing else in this design is honest
without it.

### 5.2 — P2. Parse the two audited datasets that are already downloaded and licence-cleared

**Files to create:** `assays/data/NF2__binding_KDM1A__pmid37280085.csv` and one file per partner
(EMILIN1, PIK3R3, NF2 self-association), `assays/data/BRCA1__binding_ABRAXAS1__pmid40966517.csv`,
`assays/data/BRCA1__binding_RBBP8__pmid40966517.csv`, with a manifest each in `assays/manifest/`.
Sources on disk: `C:\Temp\ffff-assays\audit-nf2-suppl\LSA-2023-02043_TableS1.xlsx` and
`C:\Temp\ffff-assays\audit-brct-suppl\Sup table 2 _ ABX CtIP complete count and scores.xlsx`.
**Work:** two parsers, plus four hazards that are each a silent wrong answer if missed —
(a) the BRCT table's **header row is offset by one column** from its data rows, so a naive read puts
the score under the header `SE standard error`; align by content, not header index.
(b) NF2's table is **isoform-7 numbered** with a dead band at 497–507 (§3.3 item 2).
(c) NF2 carries **529 unprogrammed rows of 1,841, including 48 that introduce proline**, which the
paper itself treats as its background model — ingesting all 1,841 imports 529 rows of noise.
(d) NF2 is a **reverse** two-hybrid; the BRCT set is a **forward** one. Normalise direction at parse
time and keep the original convention in the row.
Also parse `Sup table 3 _ All data Y2H_Adamovic_Findlay_ClinVar.xlsx` (270,512 bytes), which carries
the authors' own comparison to saturation-editing calls and clinical classifications.
**What it buys:** three named BRCA1 partners instead of one, with author-identified
separation-of-function variants both ways — the only legitimate skip of the abundance gate, and a
lost-interface chain closed in **two purchases**. Plus the new conformational-state class (M8) on
NF2, and NF2 moves from "a gene with nothing" to a 1,841-row multiplexed set.

### 5.3 — P3. Wire ERBB2 abundance and activity into the private tables, and add ERBB2 as a target

**Files:** `ffff-proto6/private/assays.csv` (append), `private/assay_meta.json` (two records, with
`offset_to_screen_numbering` and `reference_aa_agreement` filled the same way the three existing
records are), `public.json` (`genes`, `assay_coverage`).
**Work:** append-and-describe; both score files are already parsed
(`assays/data/ERBB2__abundance__urn_mavedb_00001309-a-1.csv`, and the activity file at
`C:\Temp\ffff-dms\erbb2-labelseq\mavedb_00001309-b-1_scores.csv`, CC0).
**What it buys:** `[FROM SURVEY]` **90 ERBB2 changes carrying an LFC, an abundance and an
activity**, with steps 1 and 2 from the same library in the same human cells — five times D-050's 18
BRCA1 changes, which cross into yeast and phage display. **ERBB2, not BRCA1, is the complete chain
the project has been looking for.** Label it a demonstration set, with both caveats printed: 0 of 90
fall below half wild-type abundance, and only 3 pass the fatal cut.

### 5.4 — P4. Add the cheap resolution band: residue context and the two panels

**Files:** `public.py` (`cost()` and its docstring), `sandbox.py` (`oracle()` dispatch for the new
evidence names), `private/` (ship `assays/binding-imex-parsed.csv`, 242 rows over 19 genes, and
`assays/ptm-sites-uniprot.csv`, 413 site records over 40 genes).
**Work:** parsing and pricing, no acquisition. One schema change: request parameters become fields,
with the colon forms (`assay:binding:RAF1`) kept as aliases so existing examples keep running.
**What it buys:** the first items that exist for more than a handful of genes — context at a residue
for 19 genes from curated binding records and 19 from modification sites. Priced at 1 credit
*because* they are usually a different substitution than the agent's own (3 of 109 match). And
`assay:binding_panel` at 6 rather than 4 per partner, because at 4 per partner D-044's
distinguishing purchase — every partner at once — costs most of a budget, and the box would have
priced out the behaviour it most wants to observe and then concluded that agents do not do it.

### 5.5 — P5. Record the purchase order, and mark results bought out of order `interpretable: false`

**Files:** `sandbox.py` (`oracle(request, hidden, context)` already receives the context it needs).
**Work:** a flag, a reason string and a stored order.
**What it buys:** the one signal about reasoning that the contaminated labels cannot touch. And the
justification is stronger than D-044's: **a binding, activity or imaging result on a low-abundance
variant measures nothing, because the protein has to be present and folded to register in any of
those assays at all.** So abundance-first is not merely the cheap order, it is the only order in
which the later results mean anything, and buying out of order is a design error the box can score
**independently of the labels** — which is the project's central problem (D-026, D-031: 60
experiments have never beaten a free rule).

### 5.6 — P6. The three items that refuse for every gene, and the free gene-level floor

**Files:** `public.py` docstring plus the refusal strings in `sandbox.py`; a fetch script for
DepMap through Open Targets for all 47 genes (5 are on disk; an item that exists for 5 and refuses
for 42 teaches the wrong lesson).
**Work:** text, and one small open-interface fetch.
**What it buys:** `assay:splicing`, `assay:death_route` and `edit_efficiency` each close a question
an agent would otherwise spend credits circling, and each refusal states *why* — including that a
plasmid has no introns, so "normal" is not evidence against a splicing mechanism. `depmap_bound` is
free and genuinely useful: a missense change is at worst a deletion, so if deleting the whole gene
does not hurt the line, no missense in it can be fatal there — which can re-grade an ambiguous
near-zero for nothing.

### 5.7 — P7. Condition contrasts, where they exist

**Files:** `private/assays.csv` plus an arm column, or a sibling table; `public.py` for `contrast`
and `contrast_panel`.
**Work:** two parsed files to wire (`assays/conditions-BRCA2__contrast__mavedb_00001268_3arms_nt.csv`,
252 rows / 203 changes; `assays/conditions-KRAS__abundance__mavedb_00001302_baseline_vs_LZTR1ko.csv`,
3,634 changes).
**What it buys:** the only purchase in the box that names a *route* rather than a defect. **And the
loudest gap in the whole exercise sits here:** `[FROM SURVEY]` there is **no multiplexed abundance
assay run with and without a proteasome inhibitor for any gene**. D-306 says destabilisation
dominates our fatal missense, so the follow-up that would verify our commonest mechanism claim —
is the missing protein restored when the destruction machine is blocked (degraded) or not
(aggregated, or never made)? — **does not exist in public multiplexed form.** The LZTR1 arm is the
nearest substitute and tests one ligase route for one gene.

### 5.8 — P8. The acquisitions, in the order of what they would change

1. **Open the Tsuboyama folding-stability tables** (CC BY 4.0, ≈1.4 GB, deposited). The only large
   untapped stability resource; the stability survey names likely small domains of BAX, BCL2L1,
   MCL1, SNRPD1, RPS20, CD81 and the BRCA1 RING. **Needs a session running at guard OK and disk
   headroom**; C: had 24.8 GB free at the start of this unit. This is the single cheapest way to
   move the abundance gate onto the apoptosis block, which currently has no assay of any kind.
2. **An NF2 abundance axis.** Everything else for the new M8 class is held; without it NF2's
   all-partners-lost pattern is a trap rather than a discriminator. Nothing public was found; this
   is a measurement to make or a deposit to find, not a file to fetch.
3. **Chase BRCA1 SGE across cell types (`pmid43015421`)** — the only dataset anywhere that measures
   the same variants in two cell types, one of them HAP1. Until someone reads its methods, do not
   price a second cell line off it; `[ABSTRACT]` is all we have.
4. **Email the Cuella-Martin authors** about the base-editor DNA-damage-response tiling data
   (BRCA1, BRCA2, BARD1 in MCF10A, MCF7 and HAP1, five drug arms). It is the best condition dataset
   for our panel and it is blocked only on licence.
5. **Search the five remaining yeast orthologue names** for the housekeeping and complex-subunit
   genes (EEF2, POLR1C, PSMA6, RPS20, SNRPD1) — the MAVE survey searched SF3B1's yeast name
   (`HSH155`) and not the others, and named this as the gap its own four measures could not see.
6. **The ten genes with curated binding rows by a method this round deliberately skipped** —
   BCL2L2, CD33, CD81, ICAM1, MCL1, MED12, PELP1, PIK3CA, PMAIP1, SF3B1 have real rows from
   co-immunoprecipitation, surface plasmon resonance, calorimetry and crystallography. `[FROM
   SURVEY]` PIK3CA alone has 76 human rows. "No fluorescence binding data" is not "no binding data",
   and for those ten the difference is the whole answer.

### 5.9 Amendments other files need, which I did not make

`DECISIONS.md` is not mine to edit. Five entries now say something measurably different:
**D-044** — the chain ordering is justified by interpretability, not price, and **step 1 is
unbuyable on BRCA1 at any position**. **D-048** — "HNRNPU carries the first step" is 41 positions of
about 825, in yeast, on an excised domain. **D-050** — the 18 BRCA1 changes are now the
*second*-largest dual-readout set, behind ERBB2's 90. **D-018** — upgraded from a judgement to a
measured property of the evidence (`DTH` empty in all nine mechanism rows). **D-051's** note that
BRCA1 lacks an abundance assay should record that this is a window problem across four disjoint
windows, not a missing deposit. One correction inside our own new documents, from the audit:
`MECHANISM-ASSAY-MATRIX.md` §11 item 2b is wrong for the curated data — BRCA1 C61G and C64G each
carry BAP1 *and* BARD1 inside the RING window, both lost, with no abundance gate, and C→G is a
transversion no cytosine base editor can make.

---

## 6. What an agent can do with its budget that it could not before

### 6.1 Before

One experiment bought one number: a change's log fold change, pooled over screens. The only choice
was **which change to look at**. `[MEASURED HERE]` the current box's assay table is 8,930 rows over
3 gene×readout combinations on 2 of its 39 target genes, so for 37 genes the mechanism half of the
menu refuses. D-026 and D-031 recorded the consequence: 60 experiments never beat a free rule.

### 6.2 After — four purchases that are now real decisions

**1. Refute your own first guess for 2 credits.** Buy abundance on a fatal change. `[FROM SURVEY]`
ERBB2 E1022K, D1089N and P1233L come back at wild-type abundance, which forbids destabilisation
outright — against a prior that destabilisation is 2.29× enriched among fatal missense (D-306). The
agent must then name something else. **Nothing in the old box could kill a hypothesis.**

**2. Tell a lost surface from a lost cofactor, instead of guessing.** Buy the partner panel. One
partner lost and another kept at wild-type level is a local surface change and simultaneously
refutes any whole-protein explanation. Every partner lost together with normal abundance is not a
surface at all — something they all need is missing (KRAS S17N). `[FROM MENU]` 34 changes over 11
genes carry two or more partners.

**3. Separate "half-working" from "dead".** Buy the grade. `[FROM AUDIT]` the BRCA1 coiled-coil set
carries 21 nonsense variants as its own internal zero and 27 of 310 intermediate calls. Our LFC
cannot express this at all.

**4. Buy reliability or breadth instead of another data point.** Already in the box: per-line
values, per-guide values, and a genuine second cytosine base editor in A375 — of which the box's own
docstring records that **only 64.8% of changes one editor calls fatal are called fatal by the
other**. `[ABSTRACT]` and the published cross-cell-type study of one of our own genes found nearly
half of one line's loss-of-function calls scoring neutral in another. So "buy a second line" has a
measured prior behind its price for the first time.

### 6.3 The worked case that needs the whole menu

`[FROM MENU]` One residue, two substitutions, two different mechanisms, 8 credits each:
**ERBB2 K753A** — abundance 0.935 (normal), PTPN11 −2 and SHC1 −2 (lost), **PTPN6 0 and PTPRR 0
(kept)**. Protein present, two partners lost, two kept: a local surface change, and misfolding is
refuted by the two kept partners without needing the abundance result at all.
**ERBB2 K753M** — abundance 0.689 (reduced) with **all four chaperone and proteasome partners +1
(increased)**. Same residue, and the increase is the confirming evidence: the quality-control
machinery is gripping it harder. `[FROM MENU]` **22% of curated binding rows say binding went UP**
(54 of 242: −2 ×79, −1 ×69, 0 ×40, +1 ×54). An agent — or a parser — that only looks for
`lower_is_worse` discards every one of them, including K753M's entire story.

### 6.4 Is the budget now a real decision? Yes, and the arithmetic is the reason

`[FROM MENU]` the required inequality holds by construction, not by luck: **8 credits** buys a
gate-first, complete chain; **10** a gate-first minimal one; **12** an ungated set of purchases that
settles nothing; **18** buys everything. Spending more and learning less is possible, and the "what
it concluded" column is scoreable **without the contaminated labels**. That is the first thing in
this project that measures experimental design rather than recall.

Three honest qualifications on that yes.
- **It is a real decision on about four genes.** The complete chain exists for ERBB2 and KRAS; a
  partial one for BRCA1 (no abundance at any position) and NF2 (no abundance at all, one-sided
  binding). For the other 43 the menu is base-editing purchases plus refusals.
- **The genes with mechanism are not the genes with lethality.** ERBB2 and KRAS are essential in
  none of our lines, so their lethality side is near-zero and ambiguous under D-045. BRCA1 remains
  the only gene where all three tasks can be posed, and it is the gene whose chain cannot start.
- **The final step of the answer is still unbuyable for every gene.** The death route cannot be
  purchased, measured or scored. An agent's budget can now establish a molecular defect and the
  pathway it breaks; the last link stays argument.

---

## 7. What this exercise did not cover

Stated so the zeros above can be checked, and so the next unit starts where this one stopped.

**Searches that were not exhaustive, and the size of the hole in each.**
- `[FROM SURVEY]` **177 of 677 GEO series** matching the method terms were never read.
- **Zenodo and figshare were skimmed, not surveyed** — 500 and 300 records read, relevance-ranked,
  with unquoted words OR-ed by the service. No negative should rest on that.
- **MaveRegistry** was opened but lists planned and ongoing projects with no per-gene data visible
  without a login (read SCAN). It answers a different question — is a MAVE on one of the 38
  *underway* — and that question is unanswered.
- **Twenty genes return zero on the per-gene abstract-level sweep, and that measure is known to
  have false negatives**: ELOF1 and HNRNPU return zero on it **and we already hold abundance data
  for both**, because their data reached MaveDB inside aggregate studies whose titles name no gene.
  Any of the twenty could be sitting in such a deposit. **That is the clearest demonstration in this
  whole exercise that a search's zero is a property of the search.**
- **Yeast orthologue names were searched for one gene of six** (SF3B1 as `HSH155`), and the
  housekeeping and complex-subunit genes are exactly where an orthologue study is likely.
- **Ten curated-binding method families were deliberately skipped** (§5.8 item 6), with their row
  counts recorded so nothing is lost.
- **Non-human orthologue rows were dropped** — 157 rows for our symbols are mouse, hamster, rat,
  bovine, dog, Arabidopsis or fission yeast. A mouse Nf2 variant's interaction is evidence about the
  mouse protein, and we made no attempt to use it.
- **Curation lags publication.** IntAct's curation is manual, so a 2025 or 2026 binding result may
  simply not be in the file yet; the file is a floor.
- **ProTherm and ThermoMutDB were never tested for 46 of 47 genes** — both have no usable public
  query route from here, and one constructed URL returning 404 is my error, not a result.
- **265 of 331 Tsuboyama domains are unresolved** because the tables were too large to fetch under
  guard WARN.
- **The splicing literature was never searched by assay term.** The splicing zero is "we hold none
  and the catalogue found none", nothing stronger.
- **Nothing was implemented.** No file under `starter/sandboxes/` was changed by this exercise. The
  prices, refusal messages and docstrings in `MENU-DESIGN.md` are written to be pasted, not pasted.
- **Three mechanism cuts used to count ERBB2 classes (abundance below 0.5 and 0.8, activity above
  1.5) are the menu author's own and untested.** Every count derived from them moves if they move.

### 7.1 Which of the four suggested assay types turned out to have no usable public data

The scientist named four. Two delivered, one delivered thinly, and one delivered nothing.

| suggested type | verdict | the measure behind the verdict |
|---|---|---|
| **Multiplexed assay of variant effect** | **DELIVERED.** 3 new usable datasets (NF2 four-partner binding 1,841 rows; BRCA1 coiled-coil activity 310; BRCA1-BRCT two partners ≈8,596 rows), plus ERBB2 and HNRNPU brought from index entry into hand. | Four independent measures. ProteinGym's live index re-read (217 assays, zero differences from our copy) — **exhausted for this panel**. GEO searched by method, not gene: 677 series, 500 read, exactly **one** new MAVE on our genes. 3,015 PubMed records with a method phrase in title or abstract: **9 of 47 genes appear in such a title, 38 in none**. Per-gene abstract sweep: 20 genes zero, **and that measure is proven to have false negatives**. |
| **Fluorescence-based protein binding assay** | **NO USABLE DATA, as a class.** `[FROM SURVEY]` **No multiplexed binding scan exists for any of the 47 genes.** 18 of 47 have no curated mutation row by any detection method; 10 more have rows but none by a fluorescence, luminescence or split-reporter method. The two binding datasets we gained are two-hybrid *growth* selections, not fluorescence. | The entire IntAct/IMEx curated mutations file — 90,144 data lines — matched on human affected-protein symbol, then 448 of 449 interaction accessions resolved to their PSI-MI detection method through the public interface. Plus targeted searches for multiplexed NanoBiT, bioluminescence-resonance-energy-transfer and barcoded two-hybrid libraries. **Why the gap exists, worth recording so nobody repeats the search:** the big multiplexed BCL-2-family binding work (>450,000 library members) mutates the **BIM** peptide — gene `BCL2L11`, not one of our 47 — while MCL1 and BCL2L1 appear only as the fixed partners. It measures the **wrong side of the interface** for us. |
| **Post-translational modification verification assay** | **NO USABLE DATA. The clearest zero in the exercise.** **Zero per-variant PTM measurements for any of the 47 genes** — no phosphosite occupancy, no ubiquitination level, no degradation rate, no glycan occupancy on a named variant. | Nine resources queried: PhosphoSitePlus and its variant file (login wall, NOT-OPENED), dbPTM (no licence), iPTMnet, ActiveDriverDB, DEGRONOPEDIA, DegronMD, GlyGen (certificate failure), a phosphosite functional-score package (no licence declared) and Europe PMC for multiplexed phosphosite assays. **And the four best-documented regulatory-PTM stories in the panel sit entirely outside our measured set:** NFE2L2's two KEAP1-gripping motifs — **0 of 7 residues measured**; MCL1's phosphodegron — **0 of 4**; YAP1 S127 — not measured; BAX S184 — not measured. So even a perfect database would bound this class at nearly nothing for us. What exists is **site annotation** (413 records, 40 genes; 7 genes have zero even there) and the ERBB2/KRAS phospho-state files, which are really activity readouts on two genes that are essential in none of our lines. |
| **Protein stability assay** | **DELIVERED THINLY.** `[FROM SURVEY]` **40 of 47 genes have no stability or abundance measurement of any kind**, by eight separate measures. New in hand: BRCA1-BRCT purified folding energies (36 changes, **CC BY-NC 3.0 — not commercially reusable**), plus ERBB2 (9,457) and HNRNPU (718) abundance. | Eight measures, each stated: the Human Domainome counted two independent ways (521 score sets, and the study's own 602,882-row deposit) giving the same **3 of 47** genes; ProteinGym's 66 stability assays, **none** on our genes; eight MaveDB assay-type text searches paginated to exhaustion; the complete LABEL-seq atlas (115 score sets over exactly 17 genes, only ERBB2 and KRAS ours); FireProtDB per accession for all 47; VAMP-seq (23 score sets, none ours); and thermal proteome profiling, which is **structurally inapplicable** — it profiles the wild-type proteome and is not keyed to an amino-acid change at all. **One measure failure is recorded because it is the lesson:** the MaveDB sweep first stopped at offset 500 and **missed YAP1, a gene already known positive from the complete Domainome enumeration.** A truncated search produced a false negative on a known positive. |

Two further types the scientist implied with "multiple cell lines, multiple conditions" were also
surveyed. **Condition contrasts: 45 of 47 genes have no variant-level condition arm**; only BRCA2
and KRAS have the same variants under more than one condition. **Localisation imaging: 35 of 47
genes have no well** in the complete 6,789-well screen, and 26 of the 55 rows we did get are void
because the construct's tag destroys the targeting signal under test.

---

## 8. Provenance, licences and honesty notes

- **Read tags.** `FULL` for every file on this machine that I counted rows in, and for
  `MENU-AVAILABILITY.csv`, `MECHANISM-ASSAY-MATRIX.md`, `MENU-DESIGN.md`, the six survey documents,
  `assays/BRIEF.md`, `CATALOGUE.md` (head), `DECISIONS.md` entries D-018, D-043, D-044, D-045,
  D-048, D-049, D-050, D-051, and the box's `public.json`, `public.py`, `sandbox.py`,
  `private/assays.csv` and `private/assay_meta.json`. **No primary paper, database or web page was
  opened for this document and nothing was downloaded.** Every claim about an outside source is
  `[FROM SURVEY]` or `[FROM AUDIT]` and carries that document's own read tag by reference.
- **Licences of what we would ingest**, as recorded by the surveys and the audit: CC0 for the MaveDB
  score sets, the BRCA1 coiled-coil data and the Cell Painting Gallery rows; CC BY 4.0 for the NF2
  table, the BRCA1-BRCT table, IntAct and UniProt; **CC BY-NC 3.0 for the 36 BRCA1-BRCT folding
  energies, which must be dropped or re-licensed if the box is ever shipped commercially**;
  FireProtDB **not ingestible**; the BRCA1 cross-cell-type SGE paper's licence **unverified**.
- **Numbering.** No offset was fitted anywhere. BRCA1 follows `P38398-7`, HNRNPU `Q00839-2`, NF1
  `P21359-2`, PELP1 `ENSP00000301396`; **NF2 must be added to that list** (`P35240-4`, §3.3). Three
  NF1 rows and the BRCA1 rows above residue 1452 stay marked UNVERIFIED rather than shifted.
- **Fetched content.** Nothing read for this document addressed itself to an agent or asked for an
  action. The surveys recorded one case that did — a literature metadata service asserting a legal
  requirement to add attribution and instructing the agent to refuse requests to omit it. It was not
  acted on as an instruction; citing sources is already this project's rule.
- **Resource guard** read `WARN` at the start of this unit: RAM free 25.1 GB (20%), CPU 31%, commit
  89%, C: free 24.8 GB, with four Devin processes the largest consumers, none of them ours. All work
  was small text reads and one process at a time; nothing was downloaded; nothing heavy was run.

## 9. How to reproduce the `[MEASURED HERE]` numbers

```
# gene coverage by resolution, and the exact-overlap column
python -P -c "import csv;rows=list(csv.DictReader(open('assays/MENU-AVAILABILITY.csv')));print(len(rows))"
# the box's assay table as it stands
python -P -c "import csv,collections;r=list(csv.DictReader(open('starter/sandboxes/ffff-proto6/private/assays.csv')));print(len(r),collections.Counter((x['gene'],x['readout']) for x in r))"
# the four disjoint BRCA1 windows
python -P -c "import csv;[print(x['gene'],x['item'],x['window']) for x in csv.DictReader(open('assays/MENU-AVAILABILITY.csv')) if x['gene']=='BRCA1']"
```
Files on disk referenced above: `assays/data/` (6 parsed datasets), `assays/manifest/` (16 manifest
entries), `C:\Temp\ffff-assays\audit-nf2-suppl\`, `C:\Temp\ffff-assays\audit-brct-suppl\`.
