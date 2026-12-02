# THE EXPANDED EXPERIMENT MENU, AND ITS PRICES

What an agent inside BroadBox can buy, what each item costs, what it gets back, what it is told when
the answer is "you cannot buy that", and which of those items are real today.

**Status.** A design document with measured availability. Nothing here is implemented yet. Every number
tagged `[MEASURED HERE]` was computed today, 2026-12-02, from files already on this machine; the
commands are in §11. Numbers tagged `[FROM SURVEY]` come from the six assay surveys reported in
`assays/*-FINDINGS.md` and are their authors' claims, not mine. Resource guard was WARN at the start
and at the end; nothing was downloaded and nothing heavy was run.

**Reads.** `FULL` for every local file. No primary paper was opened for this document. The one external
claim that matters (half of HAP1 loss-of-function BRCA1 variants scoring neutral in mammary epithelial
cells) is `[FROM SURVEY]` `ABSTRACT`-read and is used only as a justification for pricing, never as data.

**What this builds on, and does not re-derive.** `assays/BRIEF.md` (the row schema and the rules),
`assays/CATALOGUE.md` (what we hold), `assays/MECHANISM-ASSAY-MATRIX.md` (which assay can settle which
mechanism, and which end of each one lies), and `DECISIONS.md` D-018, D-043, D-044, D-045, D-048, D-050,
D-051. Where this document disagrees with one of them, it says so and gives the number.

**Companion file, generated with this document:** `assays/MENU-AVAILABILITY.csv` — 74 records, one per
(gene, menu item), with the row count, the position window, the experimental system, the direction, the
source identifier, and the exact-change overlap with our own screen. It is the file the free `catalogue`
item (§3.1) serves, and it is meant to ship inside the public archive.

---

## 0. The verdict, before the detail

**What the box sells today.** Thirteen priced items, and behind them exactly **three** gene-and-readout
combinations of real assay data: BRCA1 activity (3,848 rows), BRCA1 binding to BARD1 (4,327) and HNRNPU
abundance (755) — 8,930 assay rows in all, over 2 of the 39 genes in the panel. `[MEASURED HERE]` from
`starter/sandboxes/ffff-proto5/private/assays.csv`. The other 37 genes can be asked only for a log fold
change, so for 37 of 39 proteins the "menu" is one item with a cell-line switch.

**What this design sells.** Twenty-two items, and behind them **74 gene-and-item combinations over 29
genes**, of which **25 are in the panel**. Four axes instead of one: more kinds of measurement, more
named partners, more cell lines, more conditions. `[MEASURED HERE]` from `MENU-AVAILABILITY.csv`.

**Six findings that shaped the prices, rather than decorating them.**

1. `[MEASURED HERE]` **The new breadth is almost all at a different resolution than the question.** Of
   the curated binding records the surveys brought in, **3 of 109 distinct changes are an exact match for
   a change our own screen measured** (HRAS E31K, NF1 R1204W, NF2 T352M). The arrayed localisation panel
   matches **1 of 54** (ERBB2 S842I); the BRCA1 imaging set **1 of 41** (BRCA1 C64Y); the purified
   folding-energy set **0 of 36**. So most of what the surveys added is *evidence about a residue*, not a
   measurement of the agent's change. **Priced as such: a residue-level ordinal record costs 1 credit, a
   measurement of your own change costs 2 to 4.** Selling residue context at a measurement price would be
   selling the agent a near-miss as an answer.
2. `[MEASURED HERE]` **ERBB2 is the chain the project has been looking for, and it is not BRCA1.**
   **90 ERBB2 changes carry all three of: a base-editing log fold change in our five cell lines, an
   abundance measurement, and an activity measurement** — and the two assays come from the same library
   in the same human cells, so step 1 and step 2 do not cross systems. D-050's BRCA1 set is 18 changes
   and crosses from human cells to yeast and to phage display. **BRCA1 has no abundance assay at any
   position, so on the flagship gene the gate cannot be bought at any price** (matrix §10), and the box
   must say so rather than let an agent spend looking for it.
3. `[MEASURED HERE]` **The same ERBB2 library populates four mechanism classes with numbers.** Over the
   8,751 changes carrying both abundance and activity: 21 destabilised (abundance below half wild type),
   1,373 partly destabilised, 634 a functional lesion (normal abundance, activity below half), 1,207 a
   partial lesion, **181 HYPERACTIVE** (activity above 1.5× wild type with normal abundance) and 5,335
   normal in both. The cuts at 0.5, 0.8 and 1.5 are **mine, not the authors'**, and their sensitivity is
   untested. The hyperactive count matters because the matrix recorded M5 (toxic gain of function) as
   having no confirming purchase: **it has one, for one gene.**
4. `[MEASURED HERE]` **Two partners at one residue, with the gate, exists exactly once.** 34 changes
   across 11 genes carry two or more measured partners, which is the differential test that refutes
   misfolding and destabilisation together (matrix §5 corollary 3). Of those 34, **one** also has an
   abundance measurement of the same substitution: **ERBB2 K753A** — abundance 0.935 of wild type, PTPN11
   and SHC1 totally disrupted, PTPN6 and PTPRR unchanged. §9 works it through, with its sibling K753M,
   which is the opposite mechanism at the same residue.
5. `[MEASURED HERE]` **22% of the curated binding rows say binding went UP, and a `lower_is_worse` reader
   throws them away.** Of 242 rows: 79 totally disrupted, 69 significantly decreased, 40 unchanged, **54
   increased**. For ERBB2 the increases are to chaperones and proteasome subunits (HSP90AA1, CACYBP,
   MLF2, NUDCD3), and an increase there is evidence of misfolding — the quality-control machinery is
   gripping the protein harder. A menu that sells only "did binding fall" cannot express it.
6. `[MEASURED HERE]` **Nearly half the localisation rows are void, not weak.** Of 55 rows in the arrayed
   imaging panel, **26 (47%) are on HRAS, NRAS or KRAS**, whose membrane-targeting signal is the last four
   residues of the protein — and the construct carries its tag on exactly that end. The tag destroys the
   signal under test, so those rows cannot report mislocalisation at all. The menu refuses them with the
   reason, instead of selling them cheap (matrix §11 item 7).

**The one design claim this document makes that the prices exist to serve.** The box's standing failure
is that spending 60 experiments has never beaten a free rule (D-026, D-031). The reason is that with one
evidence type the only choice is which change to look at, and that choice is nearly worthless. With this
menu the agent must choose an *order*, and **the order is scoreable without the contaminated labels**:
abundance before binding is the only order in which the binding result means anything, because the bait
protein must be present and folded to register at all (matrix §5 corollary 1). An agent that buys three
binding assays before the gate has made a design error that costs it 12 credits and settles nothing,
while the gate-first route costs 8 and settles the mechanism. That inequality is built into the price
list on purpose, and §5.5 does the arithmetic.

---

## 1. Vocabulary: every abbreviation and term of art, expanded

Written out because a document is read alone. If you know these, skip to §2.

| term | what it means, in plain words |
|---|---|
| **amino acid** | one of the 20 chemical units a protein chain is built from. Each has the same backbone and a different side group, and the side group is what does the chemistry: charged, oily, bulky, small. |
| **substitution / change** | one amino acid in the chain swapped for another, written `K753A` = position 753, lysine (K) replaced by alanine (A). |
| **missense** | a change that swaps one amino acid for another, as against **nonsense** (also *stop-gain*, written `*`), which ends the chain early and usually destroys the protein. |
| **base editor** | a protein machine that chemically rewrites one DNA letter in the living cell without cutting the DNA. Ours are **cytosine base editors**: an enzyme (a deaminase) strips an amine group off cytosine (C), turning it into something the cell reads as thymine (T). That single chemistry is why only **26 of the 380 possible amino-acid swaps are reachable** in our data, why charge flips exist only as glutamate→lysine (E→K), and why proline is never introduced (D-015). |
| **guide / sgRNA** | the short RNA that tells the editor where to work, by pairing with one DNA strand and leaving the other as a single-stranded bubble the deaminase can reach. |
| **LFC (log2 fold change)** | how much a guide's barcode became rarer over the experiment, on a doubling scale: −1 means half as common. `lower_is_worse`: a cell that died stops contributing its barcode. |
| **near-zero LFC is ambiguous** | the central defect of our data (D-045). The table records the edit a guide was *predicted* to make. If the deaminase never caught its target cytosine, the cell stays wild type and grows normally, and the row reads ≈0 for a change **that was never made**. Roughly a third of attempts fail. |
| **MAVE (multiplexed assay of variant effect)** | one experiment that measures thousands of variants at once, by pooling them, selecting on some property, then counting each variant's DNA barcode before and after. **Deep mutational scanning (DMS)** is the same idea applied to every position in a region. |
| **abundance assay** | measures how much folded protein is left. **VAMP-seq** and **LABEL-seq** are two designs; **aPCA (abundance protein-fragment complementation assay)** is a third, where the protein carries half of an enzyme the cell needs (dihydrofolate reductase, which makes a DNA building block) and growth tracks how much protein is present. |
| **ddG (ΔΔG, folding free energy change)** | the extra energy, in kilocalories per mole, needed to unfold the mutant compared with the wild type. Measured on purified protein in a tube by adding a chemical that unpicks folding and watching a built-in fluorescent amino acid (tryptophan) become exposed. `higher_is_worse`: more energy cost means a less stable fold. About 1.4 kcal/mol is one hydrogen bond. |
| **two-hybrid** | a binding test run inside yeast. One protein carries a DNA-binding part, the other a transcription-activating part; only if they touch does the pair switch on a reporter gene the yeast needs to grow. A **forward** two-hybrid grows when they bind (`lower_is_worse`); a **reverse** two-hybrid grows when they *stop* binding (`higher_is_worse`). Same sentence in a methods section, opposite sign — see matrix §9. |
| **BiFC (bimolecular fluorescence complementation)** | two halves of a fluorescent protein, one on each partner; they glow only when brought together, and **irreversibly**, so it reports "did they ever meet", not how tightly. |
| **FRET (fluorescence resonance energy transfer)** | energy hops from one dye to another only when they are within a few nanometres, falling as the **sixth power** of distance. So it reports geometry, not strength. |
| **LUMIER** | a pull-down with a light readout: the partner carries luciferase, an enzyme that emits light. Mechanically an immunoprecipitation, so it inherits antibody and washing artefacts; it is **not** an in-cell proximity measurement. |
| **split-ubiquitin** | two halves of ubiquitin, a small tag, reassemble when the partners touch, releasing a reporter by protease cleavage. |
| **PSI-MI ordinal** | the controlled vocabulary the curated binding records use: `MI:1128` totally disrupts, `MI:1133` significantly decreases, `MI:2226` no effect, `MI:1132` significantly increases. We encode them **−2 / −1 / 0 / +1**. It is a rank, not a number: −2 is worse than −1, but not twice as bad. |
| **PTM (post-translational modification)** | a chemical group added to a finished protein to change its behaviour: a phosphate on serine, threonine or tyrosine (adding two negative charges), a ubiquitin chain marking it for destruction, a sugar, a fatty acid anchoring it to a membrane. |
| **phospho-ERK2 occupancy** | what the ERBB2 and KRAS "activity" scores actually measure: what fraction of the pathway's output enzyme (ERK2) is carrying its activating phosphate. It is a **modification state**, which is why §3.12 sells it under its own name as well. |
| **degron** | a short stretch of protein sequence that, when exposed or modified, is recognised by the cell's destruction machinery. |
| **CAAX motif** | the last four residues of HRAS, KRAS and NRAS — cysteine, two oily residues, any residue. An enzyme attaches a fatty tail there, which is what sticks the protein to the inner face of the cell membrane. **A tag on the C terminus blocks it.** |
| **PTS1** | peroxisomal targeting signal 1, the last three residues of a protein destined for the peroxisome (PEX6, PEX10 handle this route). Same problem: it is the very end of the chain. |
| **DepMap** | a public resource that deleted every gene, one at a time, in hundreds of human cell lines and measured how much each deletion slowed growth. The **gene effect** is that slowdown, scaled so about −1 is as bad as deleting a gene the cell cannot live without. |
| **SGE (saturation genome editing)** | changing the real gene in its real place in the genome to every possible variant, rather than expressing a variant copy from a plasmid. Closer to the truth, and the only design that can see splicing, because the plasmid versions have no introns. |
| **the gate** | shorthand used throughout for the abundance purchase. A binding, activity or localisation result on a variant whose abundance is low measures nothing about that property, because the protein has to be there to be tested. |
| **credit** | the unit of the agent's budget in this design. Today's box counts *experiments*; this one counts credits, because items cost different amounts. |

---

## 2. The request schema, and the one change it needs

Today a request is four fields, and the parameters are glued into the evidence string:

```json
{"evidence": "assay:binding:BARD1", "gene": "BRCA1", "position": 64, "alt_aa": "Y"}
```

That works for 13 items keyed on 13 strings. It stops working at 22 items with partners, cell lines,
conditions and modification marks, because the price table would need one key per combination — ERBB2
alone has 15 named partners, so `assay:binding` would become 15 keys for one gene, and
`cost()` could no longer be read as a menu by a person or an agent.

**The change: the item name is the item name, and parameters get their own fields.**

```json
{"evidence": "assay:binding",      // WHAT kind of evidence. One of the 22 names in §4.
 "gene":     "ERBB2",              // gene symbol
 "position": 753,                  // residue number, in THIS screen's numbering (see below)
 "alt_aa":   "A",                  // the amino acid it is changed to, one letter. Omitted by
                                   //   whole-residue and whole-gene items.
 "partner":  "PTPN11",             // REQUIRED by assay:binding. A gene symbol.
 "cell_line": "HAP1",              // REQUIRED by be_screen:line. One of the five.
 "condition": "LZTR1ko",           // REQUIRED by contrast. An arm named in the catalogue.
 "mark":      "pERK2",             // REQUIRED by assay:ptm_state.
 "readout":   "abundance",          // REQUIRED by dms_region and grade.
 "window":    10}                  // OPTIONAL for be_neighbourhood; default 10, maximum 25.
```

Four properties this shape has that the glued string does not:

- **`cost()` stays readable as a menu.** 22 names with one price each, and the parameter does not change
  the price. An agent reading the docstring sees the whole menu, which is the point of BroadBox printing
  it verbatim.
- **A refusal can name the alternatives in the same field.** "`partner` PTPN11 is not measured for
  BRCA1; the partners that are: BARD1, BAP1" is a message about one field, which is what the
  `{"field": ..., "message": ...}` refusal shape is for.
- **Old requests keep working.** `assay:binding:BARD1` is accepted as an alias for
  `{"evidence": "assay:binding", "partner": "BARD1"}`, and likewise `be_screen:HAP1` and
  `dms_region:activity`. Proto5's example files and any strategy written against them keep running.
  Aliases are a one-line normalisation step, so there is no reason to break them.
- **Unknown fields are still refused**, as proto5 already does: an agent that invents `replicate: 2` is
  told that the box has no replicates to sell, not silently charged.

**Numbering, which is a correctness matter and not a formatting one.** Every `position` is in *this
screen's* numbering. Our screen numbers four genes against sequences that are not the database default:
BRCA1 against isoform `P38398-7`, HNRNPU `Q00839-2`, NF1 `P21359-2`, PELP1 `ENSP00000301396` (D-300).
A report therefore carries the sequence its own source used, and the box **never fits an offset** to make
a join work. Two live cases: BRCA1 canonical numbering runs **+21** against ours above residue 1452, so
the famous M1775R is our 1796 while our row at 1775 is E1775K (matrix §9.1); and 3 of the 11 curated NF1
rows sit above residue 1371, where our isoform is 21 residues shorter, so they are marked `UNVERIFIED`
and excluded from any join rather than shifted into place. A silently wrong join is worse than a missing
one, because nothing downstream looks broken.

## 3. THE MENU: every purchasable item

PENDING-3

## 4. The price list, and the `cost()` docstring the agent reads word for word

PENDING-4

## 5. Why these prices: four principles, and the arithmetic that proves cheap-and-early wins

PENDING-5

## 6. Which items exist for which gene, and how the box says so

PENDING-6

## 7. The refusal messages, verbatim

PENDING-7

## 8. What this makes measurable — and what is only measurable in principle

PENDING-8

## 9. One worked case that needs the whole menu: ERBB2 K753A against K753M

PENDING-9

## 10. What to implement, in order, and what I did not do

PENDING-10

## 11. Provenance, and how to reproduce every `[MEASURED HERE]` number

PENDING-11
