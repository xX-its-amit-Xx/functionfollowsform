# T3-Q3-ROUTES.md — the route bank: how a damaged protein ends in a missing barcode

Track 3, Queen 3. Written 2026-12-02. The question: **what are the real, named molecular routes
from a damaged protein to a cell that disappears from a pooled screen — and which of them are not
death at all?**

The answer, in one sentence: there are **fifteen** named regulated-death routes in the
field's own controlled vocabulary and this bank now holds a file for every one of them, plus
three look-alikes that are not death; **every one of the eighteen names an observable that would
tell it apart from a cell that is merely dividing more slowly, and not one of those observables
can be bought from this box's menu.** The count of routes this box can grade on mechanism is
therefore **0 of 18**, and that number is the deliverable.

## Words used here, plain first

A document is read alone, so every term is expanded here even if it was expanded in another file.

- A **missense change** swaps one amino acid for another. A **stop-gain** (also called nonsense)
  cuts the protein short.
- **Log fold change (LFC)** is how much the population carrying one change grew or shrank across
  the screen, on a doubling scale. Minus one means roughly half as many cells as the controls.
- A **pooled screen** mixes thousands of edited cell populations in one flask, each tagged by the
  DNA sequence of the guide that edited it (its **barcode**), and sequences the barcodes at the
  start and the end. What it reports is each barcode's **share** of the library.
- **Regulated cell death (RCD)** is death that runs through a signalling programme and can
  therefore be blocked by a drug or a mutation. **Accidental cell death** cannot.
- **Apoptosis** is the orderly suicide programme; the cell packages itself. **Necrosis** is the
  messy kind; the cell bursts. Both come in several molecularly distinct varieties, which is the
  whole reason this bank has eighteen files and not two.
- **The Nomenclature Committee on Cell Death (NCCD)** is the field's standing committee that
  defines these terms. Its 2018 recommendations (Galluzzi L, Vitale I, Aaronson SA, et al.,
  *Cell Death and Differentiation* 2018;25:486–541, PubMed identifier 29362479,
  [DOI](https://doi.org/10.1038/s41418-017-0012-4)) are the **independent** controlled vocabulary
  this bank is tested against. Read method **PART**: the full text was retrieved from PubMed
  Central and the section "Box 1 Operational definitions" was read in full and is quoted verbatim
  throughout; roughly 130 kilobytes of the rest was not read.
- **MOMP**, mitochondrial outer membrane permeabilisation, means holes in the outer of the
  mitochondrion's two membranes.
- **BH3** is a short helix (BCL-2 homology domain 3) that one BCL-2-family protein pushes into a
  groove on another. Which helix fits which groove is the entire logic of apoptotic control.

## Files

| file | what it is |
|---|---|
| `T3-Q3-routes/T3-Q3-*.json` | 18 route files, against `T3-Q3-SCHEMA.md`. 62 arrows in all. |
| `T3-Q3-SCHEMA.md` | the schema, field by field, with the verdict vocabulary |
| `T3-Q3-build_route_bank.py` | the editable source. The JSON is generated; edit the script and re-run |
| `T3-Q3-lookalike-audit.csv` | prespecified test (b), one row per route |
| `T3-Q3-nccd2018-vocabulary.csv` | prespecified test (a), one row per vocabulary entry |
| `T3-Q3-panel-node-coverage.csv` | which route nodes our own 47-gene instrument measures |
| `T3-Q3-sources.csv` | every source, with PubMed identifier, DOI, read method and read note |
| `T3-Q3-summary.json` | the counts below, machine-readable |
| `T3-Q3-PROVENANCE.md` | where every column came from, and what the data cannot support |
| `T3-Q3-WORKER-SPEC.md` | the spec a worker implements the `route_bank` skill from |

Run: `python -P T3-Q3-build_route_bank.py` from this directory. No arguments, no network, no
dependencies outside the standard library, under a second.

**Path note.** The track king's plan asks for these at
`aiscientist/track3-network/routes/`. The task that produced them required every file to live in
`aiscientist/track1-firstprinciples/` with a `T3-Q3-` prefix, and that is where they are. To put
them where the plan expects, run the builder with that directory as its argument:
`python -P T3-Q3-build_route_bank.py ../track3-network` — the script takes the output directory as
`sys.argv[1]` precisely so this never becomes a copy-paste fork.

## The index

Routes to death. "Panel" is how many of this route's genes our own 47-gene screen measures.

| id | route | panel | arrows | state | can the box see the difference? |
|---|---|---|---|---|---|
| R01 | Intrinsic apoptosis | **6** | 8 | curated | no |
| R02 | Extrinsic apoptosis | **2** | 7 | curated, 1 arrow unsourced | no |
| R03 | p53-dependent apoptosis **and** p53-dependent arrest | 1 | 5 | curated | no |
| R04 | Mitotic catastrophe, and the mitotic death it sometimes becomes | 0 | 3 | curated | no |
| R05 | Necroptosis | 0 | 4 | curated, 1 arrow unsourced | no |
| R06 | Pyroptosis | 0 | 3 | curated | no |
| R07 | Ferroptosis | **5** | 8 | curated, 1 source NOT-OPENED | no |
| R08 | Autophagy-dependent cell death (autosis) | 0 | 3 | curated | no |
| R09 | Parthanatos | 0 | 3 | curated | no |
| R10 | Mitochondrial permeability transition-driven necrosis | 0 | 2 | curated | no |
| R11 | Lysosome-dependent cell death | 0 | 1 | **definition only** | no |
| R12 | Entotic cell death | 0 | 2 | curated | no |
| R13 | Anoikis | 0 | 2 | curated | no |
| R14 | NETotic cell death | 0 | 1 | **definition only** | no |
| R15 | Immunogenic cell death | 0 | 1 | **definition only**, vetoed in vitro by its own definition | no |

The look-alikes. **This group is the point of the exercise.**

| id | look-alike | panel | arrows | why it matters |
|---|---|---|---|---|
| L01 | Cellular senescence | 0 | 3 | the vocabulary states in its own words that senescence "does not constitute a form of RCD" — the cell is alive and will never divide again |
| L02 | Differentiation | 4 (our assignment) | 2 | a cell that commits to a mature identity stops dividing and is perfectly healthy |
| L03 | **Simply dividing more slowly** | 0 | 4 | no biology in it at all, and the most likely explanation of a small negative LFC |

## Prespecified test (a): completeness against an independent controlled vocabulary

The test was fixed before the curation: compare the route set against the NCCD 2018 vocabulary and
**report what we missed, with the read method**.

Result, measured over the 22 entries of Box 1:

- **15** entries are regulated-death modalities (counting the variants `Anoikis`, `Mitotic death`
  and `Autosis`). **15 of 15 now have a file.**
- **3 of those 15 are definition-only** — `Lysosome-dependent cell death`, `NETotic cell death`,
  `Immunogenic cell death`. For these, the only arrow in the file is the vocabulary's own
  definition restated, and **no experimental record was opened**. They are registered, not
  curated, and the files say so in their own `definition_only` field.
- **7 of the 15 were missing from the brief's required set and were added here**: parthanatos
  (R09), mitochondrial permeability transition-driven necrosis (R10), lysosome-dependent cell
  death (R11), entotic cell death (R12), anoikis (R13), NETotic cell death (R14), immunogenic cell
  death (R15). The brief named nine items; the independent vocabulary names six more that are
  real, published death routes, and two of those (parthanatos, MPT-driven necrosis) are
  **mitochondrial and DNA-damage routes that our DNA-repair-heavy panel could plausibly engage**.
  So the completeness test did its job: it found a real gap, and the gap was in the brief.
- **4 entries are definitions or not death modes** (`Cell death`, `Programmed cell death`,
  `Regulated cell death`, `Efferocytosis`) and one is explicitly unregulated
  (`Accidental cell death`). These are registered in the vocabulary table with the reason, not
  counted as misses.
- **2 entries are things the vocabulary explicitly says are NOT regulated cell death**:
  `Cellular senescence` and `Mitotic catastrophe`. Both are in the bank — senescence as look-alike
  L01, mitotic catastrophe as R04 — and both carry the vocabulary's own disclaimer verbatim.

**The result that runs the other way, and it is the more useful half.** Two of our three
look-alikes have **no entry in the vocabulary at all**: differentiation and dividing more slowly.
A controlled vocabulary of cell *death* has no field for a cell that does not die. By this
project's own standing rule, a source with no field for a fact is **silent** on it: the absence of
"dividing more slowly" from Box 1 is not evidence that it does not empty a barcode. It is evidence
that the best vocabulary in the field was built to answer a different question from the one a
pooled screen asks.

What this test does **not** cover: it checks our route *names* against one committee's list in one
year. It does not check whether our *arrows* are right, whether we chose the best primary record
for each, or whether any route runs in our cell lines. A later NCCD recommendation, or a
non-NCCD classification, would give a different denominator.

## Prespecified test (b): the look-alike audit

The test, fixed in advance: **for each route, does the bank name an observable separating it from
slower division? The count where the answer is no IS the honest measure of how much of task 3
this box can grade.**

Measured over the 18 files:

| measure | count | denominator |
|---|---|---|
| routes naming an observable that separates them from slower division | **18** | 18 |
| routes where that observable is **purchasable from the box's menu** | **0** | 18 |
| routes with any **indirect** test in the box | 5 | 18 |
| items on the box's menu as implemented | 13 | — |

So the audit has two answers and they point opposite ways, which is why both are reported.

**The bank is complete on its own terms**: 18 of 18 routes name a discriminating measurement. The
measurements are real and specific — caspase-3/7 activity for intrinsic apoptosis, phospho-MLKL or
rescue by necrosulfonamide for necroptosis, the gasdermin-D cleavage fragment for pyroptosis,
rescue by an iron chelator for ferroptosis, nuclear apoptosis-inducing factor plus a PARP
inhibitor for parthanatos, senescence-associated beta-galactosidase at pH 6 for senescence.

**The box can buy none of them.** The menu as implemented in
`starter/sandboxes/ffff-proto5/public.py` is thirteen items and every one is either a
base-editing fitness number (`be_screen`, `be_screen:<CELL LINE>`, `be_guide`) or a protein-level
functional assay (`assay:abundance`, `assay:activity`, `assay:binding:BARD1`,
`dms_region:<READOUT>`). The functional assays speak to the **proximate molecular defect** — is
the protein still there, does it still work, which partner did it stop binding — and that is
genuinely useful for the first half of a causal chain. Not one of the thirteen reports a cell
state. **0 of 18.**

The five routes with an indirect test (R01, R02, R03, R07, L03) share one shape worth naming,
because it is the only purchase in this box that bears on mechanism at all: buying
`be_screen:<CELL LINE>` for the route's **own nodes** tests whether a line *could* run the route.
Damaging BCL2L1, the gene for the BCL-xL brake, depletes HAP1 and OVCAR8 and does nothing in A375,
which is a measured statement about those lines' dependence on that brake. For ferroptosis the
same trick gives a **directional** prediction across five panel genes: damaging NFE2L2 should
sensitise, damaging CUL3 should protect, damaging TFRC or SLC25A28 should protect by starving the
cell of iron. That pattern is testable today with purchases the box already sells. It still does
not say which route any individual change took — it says which routes the instrument leaves
open — and the difference between those two statements is exactly the difference between grading
task 3 and not grading it.

What this audit does **not** cover: it audits the *bank*, not an agent. It does not show that any
of the named observables would in fact separate the routes in our cell lines (none has been run
there), and it does not price the observables — `forcina2017` shows the class of instrument needed
(live and dead markers, high-throughput time-lapse imaging and a kinetic model), not what it would
cost to add to this box.

## What our own instrument measures, and what it does not

Computed here from the 47 gene symbols in `C:\Temp\ffff\curated\per_gene_summary.csv` (read FULL
by script, 47 rows), with the route assignment made by this curation:

- **17 of 47 panel genes sit on a route in this bank.** Intrinsic apoptosis has 6 (BAX, BAK1,
  BCL2L1, BCL2L2, MCL1, PMAIP1), ferroptosis-or-iron-handling 5 (SLC25A28, STEAP3, TFRC, NFE2L2,
  CUL3), extrinsic apoptosis 2 (FAS, TNFSF10), lineage identity 4 (SOX10, PAX8, FOXA2, ARNT).
- **The apoptotic executioners are absent.** APAF1, caspase-9, caspase-3, caspase-8 and BID:
  0 of 47. What the panel measures is the **regulators** of intrinsic apoptosis, not the machine
  they regulate. That is a real asymmetry and it decides what Track 3 can say: we can measure
  which brake a line leans on, and we cannot measure whether the brake was released.
- **Thirteen of the eighteen routes have no measured node at all**: R04, R05, R06, R08, R09, R10, R11,
  R12, R13, R14, R15, L01, L03. No spindle-checkpoint gene, no RIPK1/RIPK3/MLKL, no
  inflammasome or gasdermin, no autophagy gene, no PARP1 or AIFM1, no PPIF, no cathepsin, no
  integrin, no CDKN1A/CDKN2A/TP53/RB1.
- **The zero has a measure.** "0 of 47 by exact gene-symbol membership in the panel gene list."
  It is not a claim that those routes are irrelevant to our proteins; it is a claim about which
  genes the library targeted. A route can be the cause of death with none of its own genes in the
  panel — that is the normal case, since the route is downstream of the damaged protein.

## Two corrections this unit owes the track

Both were found while curating and both are recorded in `KNOWN_CORRECTIONS` in the builder.

1. **HA1E's Cellosaurus accession in the track king's plan is wrong, and it points at a mouse.**
   `aiscientist/track3-network/KING-PLAN.md`, question 2, lists "HA1E CVCL_WS52". CVCL_WS52 is
   **R1-Oct4-EGFP, a mouse embryonic stem cell line** (page read in full, 2026-12-02). HA1E is
   **CVCL_VU89**. Any Q2 work keyed to the first accession is keyed to the wrong species.
2. **The `edit_efficiency` menu item does not exist.** `PROTO5-SPEC.md` section 2 lists it and
   calls it "probably the most valuable purchase in the box". The string `efficien` does not occur
   in `starter/sandboxes/ffff-proto5/public.py`; the implemented menu has thirteen items and this
   is not one of them. Since `edit_efficiency` is the purchase that would disambiguate the
   one-sided zero of D-045, its absence is a design gap, not a typographical one.

A third item is a weaker flag, not a correction: the KING-PLAN describes STEAP3 as "a p53-induced
gene". No record read in this unit says so. The record that was read (Ohgami RS et al.,
*Nature Genetics* 2005, PubMed 16227996, [DOI](https://doi.org/10.1038/ng1658), read method
ABSTRACT) characterises Steap3 as an endosomal ferrireductase of the transferrin cycle in
erythroid cells and does not mention p53. Treat STEAP3's p53 link as unsourced until someone opens
a record for it.

## The cell-line switch, as far as a primary record will carry it

Queen 2 owns the full version, normalised against our own screen. This is the citation half, and
it is deliberately thin where the records are thin. All five rows come from Cellosaurus entries
read on 2026-12-02 (full, except HAP1, where the first 100,000 of 339,087 characters were read).

| line | accession | what the record says about p53 | verdict for p53-dependent routes |
|---|---|---|---|
| HAP1 | CVCL_Y019 | TP53 p.Ser215Gly, hemizygous, inherited from parent KBM-7 | **uncertain** — a missense allele in the DNA-binding core is a reason to doubt, not a measurement |
| OVCAR8 | CVCL_1629 | TP53 c.376-1G>A, **homozygous** splice-acceptor mutation deleting p.Tyr126_Lys132 | **probably vetoed** — the strongest p53 evidence we have for any line |
| A375 | CVCL_0132 | **no TP53 entry.** Lists BRAF p.Val600Glu, two CDKN2A nonsense alleles, a TERT promoter change | **unknown** |
| MELJUSO | CVCL_1403 | **no TP53 field at all** | **unknown** |
| HA1E | CVCL_VU89 | no p53 statement; SV40 large T antigen is an **integrated gene**, with human TERT | **probably vetoed by inference** |

The HA1E inference is the weakest link in the bank and is flagged as such in the route files. Large
T antigen binding and inhibiting p53 is a 1979 and a 1992 result; both records are tagged
**NOT-OPENED** in this unit, found by title search only. So "p53 cannot run in HA1E" is an
inference across two unread papers. It is probably right. It is not evidence yet.

And the general point, which generalises past this project: three of five lines are **silent** on
p53, and silence is the most dangerous kind of record. Two of those silences come from pages that
*do* carry a variations field and used it for other genes, which is suggestive — and a database
that lists BRAF, CDKN2A and TERT for a line and nothing for TP53 has still not said that TP53 is
intact.

## What this contribution CANNOT say

Not a disclaimer. This project has retracted nine confident conclusions and every one would have
been caught by an honest version of this section.

1. **It cannot grade a mechanism, and neither can the box.** 0 of 18 routes have a distinguishing
   observable on the menu. Every route in this bank, and all three look-alikes, produce the same
   measurement: a barcode's share went down. That is not a gap this bank can close by curating
   harder.
2. **It cannot distinguish death from arrest, senescence, differentiation or slower division** —
   and the strongest form of that statement is the one worth keeping: the look-alikes are not
   *merely* possible, one of them (L03, dividing more slowly) is **always available in every line
   for every change** and needs no biology at all.
3. **It contains two arrows with no source**: R02.S1b (TRAIL binding its receptor) and R05.S4
   (phospho-MLKL rupturing the membrane). Both are textbook. Neither is curated, both are counted,
   and the routes that contain them are not fully curated routes.
4. **Three routes are registered from a vocabulary and nothing more** (R11, R14, R15). If a reader
   treats a definition-only file as a curated route, this bank has misled them, which is why the
   field is in the JSON and not only in this file.
5. **Not one arrow in this bank was verified in HAP1, MELJUSO, OVCAR8, HA1E or A375.** The records
   behind it are mouse embryonic fibroblasts, mouse neurons, mouse bone-marrow macrophages, HeLa,
   HL-60, Jurkat, THP-1, MCF7, BJAB, HUT78, SKW6.4, hepatic stellate cells, hepatocellular
   carcinoma lines and 177 unnamed cancer lines. The route bank is a bank of **mechanisms known to
   exist in mammalian cells**, not a bank of mechanisms shown to operate in our instrument.
6. **Most sources were read at ABSTRACT level.** Counted from `T3-Q3-sources.csv`, which lists
   the 50 source records the route files actually cite: **40 ABSTRACT**, 4 FULL (all of them
   Cellosaurus database pages), 3 PART (the NCCD Box 1 glossary, the HAP1 Cellosaurus page, and
   our own F3 table), 2 NOT-OPENED (one real record and one explicit "no source" marker), 1
   OWN-REASONING. An abstract is the authors' claim about their result, not the result. No figure
   was inspected, no method section was checked, and no number in this bank was taken from a
   figure caption.
7. **Three NOT-OPENED records carry weight they should not**: Kobayashi 2004 for the
   CUL3–KEAP1–NFE2L2 arrow, and Lane 1979 and Mietz 1992 for the HA1E p53 veto. Each was located
   by a title search and never read. Anything resting on them is provisional.
8. **The panel-node assignment is mine, not a measurement.** Calling SOX10, PAX8, FOXA2 and ARNT
   "differentiation nodes", or TFRC and STEAP3 "ferroptosis nodes", is an assignment by known
   biochemical role. No record read here shows that damaging any of them causes differentiation or
   ferroptosis in our lines. Notably, **no record read here links TFRC or STEAP3 to ferroptosis at
   all.**
9. **The per-line BCL2L1 contrast is not normalised.** It pools silent, missense, stop-gain,
   intron, splice and UTR guides, and the five lines differ in overall screen sensitivity (EEF2
   runs from −0.331 in HAP1 to −0.078 in A375). Until Queen 2 normalises against the silent-guide
   and non-targeting nulls, the contrast could be screen depth rather than biology. A375 is also
   the only line with a BE4 editor screen, so for A375 cell line and editor are partly confounded.
10. **The one measured thing that points the wrong way is reported, not hidden.** Damaging FAS
    depletes cells in all five lines (mean LFC −0.152 to −0.258) and damaging TNFSF10 depletes
    them more (−0.251 to −0.339). If those genes were acting as a death receptor and a death
    ligand, damaging them should if anything **protect** a cell in a proliferation screen. So
    those depletions are evidence of something other than death-receptor signalling, and they are
    a standing warning against the inference "this gene depleted, therefore its pathway ran".
11. **None of this is a score.** There is no Matthews correlation coefficient here and there
    cannot be: the oracle for tasks 1 and 2 is the log fold change table, and D-018 established
    that it contains no information about which death route was taken. Attaching a correlation
    coefficient to this bank would be this project's tenth retraction. The two numbers that are
    honest are 15 of 15 against the vocabulary and **0 of 18** on the look-alike audit.
12. **The two prespecified tests are tests of this curation, not of nature.** Both counts are
    properties of the measure: "15 of 15" is against one committee's 2018 list, and "0 of 18" is
    against one sandbox's thirteen-item menu as implemented on 2026-12-02. Change the list or the
    menu and both numbers change, which is the right behaviour for an honest measure and the
    reason the menu is frozen inside every route file.

## The principle worth carrying out of here

The deep problem is not about cell death. It is that **an instrument's output has fewer degrees of
freedom than the world it is pointed at**, and when it does, any number of distinct causes land on
the same reading. A pooled screen compresses eighteen mechanisms into one scalar, so the scalar
cannot invert. The same shape appears wherever a single summary stands in for a process: a credit
score that cannot tell a thin file from a bad one; a thermometer that cannot tell a fever from a
hot room; a test-negative epidemiological design, which exists precisely because case counts alone
cannot separate how much disease there is from how much testing happened. The structural fix is
always the same and it is never statistical: **add a measurement with a different failure mode**,
so the two readings disagree where the causes differ. For task 3 that measurement is a
death-specific, time-resolved, single-cell readout — and the honest thing to say about this box is
that it does not sell one.
