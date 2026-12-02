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

**What this design sells.** **Twenty-five named items, 22 of which can return data for at least one
gene** (the other three are specified and refuse everywhere, deliberately — §3 group F), and behind them
**74 gene-and-item combinations over 29 genes**, of which **25 are in the panel**. Four axes instead of
one: more kinds of measurement, more named partners, more cell lines, more conditions. `[MEASURED HERE]`
from `MENU-AVAILABILITY.csv`.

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

That works for 13 items keyed on 13 strings. It stops working at 25 items with partners, cell lines,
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

- **`cost()` stays readable as a menu.** 25 names with one price each, and the parameter does not change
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

Twenty-five named items in six groups; 22 of them can return data for at least one gene, and three
refuse for every gene by design (group F). Each entry gives the price, what the purchase physically measures, an
example request, an example report, which genes carry it, and the trap it carries. **Items marked NEW
do not exist in today's box.** Items marked `PROPOSED, NO DATA` are specified here and refuse for every
gene, deliberately — see §8.2 for why a refusal that exists is better than an item that does not.

Every report, for every item, carries five fields the agent needs and today's box does not always
supply: `system` (the actual experimental system), `direction` with the **sentence from the source that
establishes it**, `source_id`, `read` (how that source was read), and `interpretable` with a reason when
it is `false`. §4 explains why the direction sentence travels with every single row rather than being
stated once.

### GROUP A — free items: the gates on the budget itself (price 0)

#### 3.1 `catalogue` — price **0** — NEW
**What it buys.** Everything the box holds for one gene: which items exist, over which residues, in which
system, with how many rows, and what is missing. One record per (gene, item), served from
`MENU-AVAILABILITY.csv`.

**Why free, and this is a principle rather than generosity.** 14 of the 39 panel genes carry no assay of
any kind (§6). An agent that pays to discover that has been charged for *our* incompleteness, and the
charge lands unequally: an agent handed BRCA1 pays little to map the menu, one handed PAX8 pays the same
and learns there is nothing. **Charging for the menu puts a bias into the measurement we are trying to
make.** The same principle appears wherever a measurement has a setup cost: you do not bill the control
well to the treatment arm.

```json
{"evidence": "catalogue", "gene": "NF2"}
```
```json
{"evidence": "catalogue", "gene": "NF2", "cost": 0,
 "items": [
   {"item": "residue_context:binding", "granularity": "per_residue_ordinal", "n_rows": 78,
    "n_changes": 12, "n_positions": 12, "window": "41-538", "exact_overlap_screen": 1,
    "partners": ["EIF3C", "HGS", "MED28", "NF2", "SPTBN1"], "n_changes_ge2_partners": 11,
    "system": "curated IMEx; reverse yeast two-hybrid, Saccharomyces cerevisiae",
    "direction": "see_sign_register", "source_id": "imex_mutations"},
   {"item": "assay:binding_panel", "n_changes": 11, "window": "41-538", "exact_overlap_screen": 1},
   {"item": "assay:localisation", "n_rows": 5, "n_changes": 5, "exact_overlap_screen": 0,
    "system": "human HeLa, C-terminally tagged ORF, immunofluorescence"}],
 "absent": [
   {"item": "assay:abundance", "why": "No abundance assay exists for NF2 in any public source these six surveys found. This is the single most consequential gap in the box: without it NF2's all-partners-lost pattern cannot be told apart from the protein simply not being there."},
   {"item": "assay:activity", "why": "No activity assay for NF2."},
   {"item": "assay:ddg", "why": "Purified folding energies exist for one gene only: BRCA1, residues 1652-1853."},
   {"item": "assay:splicing", "why": "No splicing or RNA-level readout exists for ANY of the 47 genes, by these searches."},
   {"item": "be_screen", "why": "NF2 is in the screen; this item is available. Listed here only in catalogues where it is not."}],
 "note": "NF2 is in the lethality screen (39 genes). 8 of the 47 catalogued genes are not: ELOF1, HPRT1, KRAS, MCL1, PSMA6, RPS20, SNRPD1, SOX10."}
```

**Availability.** Every gene. For a gene with nothing, the report is all `absent` with reasons — which is
information, not an error.

#### 3.2 `depmap_bound` — price **0** — NEW
**What it buys.** The whole-gene deletion effect in one named cell line, from DepMap: how much slower the
line grows when the gene is deleted outright.

**Why it belongs in the menu, and why at zero.** A missense change is **at worst** as bad as deleting the
gene, because the worst a single amino-acid swap can do is destroy the protein. So if complete deletion
does not slow the line, **no missense in that gene can be fatal in that line** — a free upper bound on
every prediction for that gene. It also partly repairs D-045's ambiguity: a near-zero LFC in a gene
DepMap calls non-essential in that line is "nothing to see here", while the same value in a gene DepMap
calls essential is genuinely ambiguous between tolerated and never-edited. One free purchase that
re-grades a contaminated label is the cheapest real improvement available to this box.

```json
{"evidence": "depmap_bound", "gene": "MCL1", "cell_line": "HAP1"}
```
```json
{"evidence": "depmap_bound", "gene": "MCL1", "cell_line": "HAP1", "cost": 0,
 "depmap_id": "ACH-002475", "depmap_cell_line_name": "HAP1", "tissue": "hematopoietic tissue",
 "gene_effect": -1.148, "expression_log2tpm": 6.04,
 "direction": "lower_is_worse", "bound": "fatal_missense_possible",
 "rule": "gene_effect at or below -0.5 means deletion hurts this line, so a missense here CAN be fatal. Above -0.5, deletion is tolerated and no missense in this gene can be fatal in this line.",
 "system": "DepMap CRISPR knockout gene effect, retrieved through the Open Targets platform",
 "source_id": "opentargets_depmap", "read": "FULL"}
```

**Availability.** `[MEASURED HERE]` **5 of 47 genes today** — BAK1, BAX, BCL2L1, BCL2L2, MCL1 — all five
of our cell lines each, 25 rows on disk at
`aiscientist/track1-firstprinciples/T3-Q2-depmap-bcl2family.csv`. The remaining 42 need one query per
gene against the same public endpoint, by a script already in this repository
(`aiscientist/track1-firstprinciples/scripts/T3-Q4-06-depmap-fetch.py`). **Do not ship this item until
all 47 are fetched**, because an item that exists for 5 genes and refuses for 42 teaches an agent that
the bound is rare when it is in fact universal.

#### 3.3 `anchors` — price **0** — exists already, as published text
Five changes whose outcome is independently known, with their values, published in the task text (D-045
consequence 4). Keep as it is. It is free because buying calibration should never compete with buying
data: the agent that found D-045 did so by spending its first five experiments on anchors, and a box
that charges for that is charging for the one behaviour it most wants to see.

---

### GROUP B — the base-editing axis: breadth, reliability, and locality

#### 3.4 `be_screen` — price **1** — exists
One change's log2 fold change, pooled over the three cell lines the fatal label is defined on.
Unchanged from today, including its refusals.

#### 3.5 `be_screen:line` — price **1** — exists
The same change in **one** named line: A375, HA1E, HAP1, MELJUSO, OVCAR8.

```json
{"evidence": "be_screen:line", "gene": "MED12", "position": 11, "alt_aa": "Y", "cell_line": "HAP1"}
```
```json
{"evidence": "be_screen:line", "gene": "MED12", "position": 11, "alt_aa": "Y", "ref_aa": "H",
 "cell_line": "HAP1", "lfc": -1.031, "n_guides": 2, "in_label": true, "cost": 1,
 "direction": "lower_is_worse",
 "direction_note": "A guide's barcode becomes rarer when the cells carrying that edit stop dividing or die, so a more negative value is worse.",
 "ambiguity": "A value near zero is ambiguous between tolerated and never edited, at roughly a third editing failure (see the task text).",
 "system": "pooled cytosine base-editing screen, human HAP1 (near-haploid, chronic myeloid leukaemia derived)"}
```

**Note the honesty field.** `in_label: false` for A375 and HA1E tells the agent it has bought generality
and not the answer. Today's box already does this; it is listed because the new bundle item below must
keep it.

#### 3.6 `be_line_panel` — price **3** — NEW
The same change in **all five lines at once**, with the spread.

**Why it is priced at 3 and not 5.** `[FROM SURVEY]`, `ABSTRACT`-read: a cross-cell-type saturation
editing study of BRCA1 reports that **nearly half of HAP1 loss-of-function variants scored neutral in
human mammary epithelial cells** — same variants, same assay, same group. HAP1 is one of our five lines.
So the prior probability that a second line disagrees is near one half, which makes the breadth purchase
informative *by construction* and makes D-043's claim that pooling hides the only thing worth knowing a
measured claim rather than an argued one. A bundle discount is the box stating that opinion in the one
place the agent cannot ignore: the price.

```json
{"evidence": "be_line_panel", "gene": "BRCA1", "position": 51, "alt_aa": "F"}
```
```json
{"evidence": "be_line_panel", "gene": "BRCA1", "position": 51, "alt_aa": "F", "ref_aa": "L", "cost": 3,
 "by_line": {"HAP1": {"lfc": -1.402, "n_guides": 3, "in_label": true},
             "MELJUSO": {"lfc": -0.221, "n_guides": 3, "in_label": true},
             "OVCAR8": {"lfc": -0.908, "n_guides": 3, "in_label": true},
             "A375": {"lfc": -0.117, "n_guides": 3, "in_label": false},
             "HA1E": {"lfc": 0.042, "n_guides": 3, "in_label": false}},
 "spread_across_lines": 1.444, "label_lines_pooled": -0.844,
 "reading": "Line-specific: fatal in HAP1, tolerated in HA1E. The pooled value sits near the cut and represents neither.",
 "direction": "lower_is_worse"}
```
*(The numbers in this example are illustrative of the shape, not read from the table.)*

**The trap.** The pooled value is a mean over three lines. A change that is strongly fatal in one and
neutral in two lands near the cut, and the cut then decides the label by arithmetic rather than biology.
The spread, not the mean, is the thing worth having — the same instinct as matrix §7's drug-arm row.

#### 3.7 `be_guide` — price **2** — exists
Every individual guide's own value for one change, in each label line, and how many guides there are.
The reliability purchase. Unchanged from today.

#### 3.8 `be_neighbourhood` — price **3** — NEW
Every measured change within ±`window` residues of a position (default 10, maximum 25), with its LFC and
guide count. **Held-out changes are removed and the report says how many were removed.**

**Why it is in the menu.** D-044 asks the agent to predict the rest of a protein from what it bought, and
the free baseline it must beat is neighbour-averaging — the structural method already does exactly this
(matrix / D-303). An agent that cannot buy the neighbourhood cannot either use that method or beat it;
one that can, and still loses to it, has told us something real.

```json
{"evidence": "be_neighbourhood", "gene": "HNRNPU", "position": 24, "window": 10}
```
```json
{"evidence": "be_neighbourhood", "gene": "HNRNPU", "position": 24, "window": 10, "cost": 3,
 "changes": [{"position": 16, "ref_aa": "R", "alt_aa": "C", "lfc": -0.118, "n_guides": 1},
             {"position": 22, "ref_aa": "E", "alt_aa": "K", "lfc": -1.207, "n_guides": 2},
             {"position": 26, "ref_aa": "S", "alt_aa": "F", "lfc": -0.044, "n_guides": 1}],
 "n_returned": 3, "n_held_out_removed": 1,
 "note": "1 change in this window is held out and was removed. Its position is not disclosed; the count is, so that you can see the window is not complete.",
 "direction": "lower_is_worse"}
```

**Why the removed count is disclosed rather than hidden.** D-051 found that proto5's three-valued label
is partly determined by guide count, and resolved it by publishing the dependence instead of concealing
it. Same rule: an agent that does not know a window is incomplete will mis-estimate the local fatal rate.
Publishing the count costs nothing; a silently truncated window is a hidden fact about the measurement,
which D-045 already ruled a defect rather than a challenge.

---

### GROUP C — the mechanism chain, in the only order in which it means anything

The five chain items are **abundance → ddG → activity → PTM state → binding**, and the prices rise along
it. Matrix §5 corollary 1 is the reason, and it is stronger than D-044's: this is not merely
cheap-before-expensive, it is **the only order in which the later results can be interpreted at all.**

#### 3.9 `assay:abundance` — price **2** — exists (BRCA1 absent; see the trap)
**What it physically measures.** How much folded protein the cell still contains. In LABEL-seq the
variant carries a small tag that grips a specific RNA hairpin on a co-expressed circular RNA carrying
that variant's own DNA barcode, so **more protein pulls down more of its own barcode**, and the count
ratio against wild type is the score. In aPCA the variant carries half of an enzyme the cell needs; the
halves only reconstitute if there is enough protein, so growth tracks protein level.

```json
{"evidence": "assay:abundance", "gene": "ERBB2", "position": 753, "alt_aa": "A"}
```
```json
{"evidence": "assay:abundance", "gene": "ERBB2", "position": 753, "alt_aa": "A", "ref_aa": "K",
 "readout": "abundance", "value": 0.935, "unit": "ratio_to_wild_type", "cost": 2,
 "direction": "lower_is_worse",
 "direction_quote": "score = mean WT-relative effect size across replicates (1 = wild type, below 1 = less abundance / activity / binding than wild type)",
 "system": "human cells (line not named in the deposit), LABEL-seq",
 "source_id": "urn:mavedb:00001309-a-1", "licence": "CC0 1.0", "read": "FULL",
 "gate": "PASSED. Abundance is within normal range, so a binding, activity or localisation result on this change is interpretable.",
 "contamination_warning": "The NORMAL call is the unreliable end of this assay: only 0.26% of 9,457 ERBB2 changes fall below half wild type and the median is 0.971. A normal value can mean genuinely stable, outside the assay window, below dynamic range, or destabilised but rescued by aggregation or by over-expression saturating the degradation machinery. The LOW call is the specific one."}
```

**Availability.** `[MEASURED HERE]` **ERBB2** 9,457 changes, residues 686–1255, human cells, **93 of them
also in our screen**; **HNRNPU** 718 changes, residues 6–46, **in yeast on an isolated 41-residue
domain**, 6 also in our screen. Catalogued but not parsed to the schema: ELOF1, YAP1, KRAS (KRAS is not
in the screen at all).

**The trap, and it is the most important sentence in this document.** `[MEASURED HERE]` **BRCA1 has no
abundance assay at any position.** Its four readouts occupy four windows — activity 2–304, BARD1 binding
2–304, activity 1281–1575, folding energy 1652–1853 — and only the first two overlap. So on the gene
where all three tasks can be posed (D-048), **the gate cannot be bought at any price**, and every BRCA1
mechanism answer is therefore ungated. The box must say this in the catalogue and in the refusal, must
not score an agent down for failing to buy it, and must require the answer to carry `gated: false`.
D-048's framing needs this correction; so does D-044's chain, whose step 1 is unavailable on the
flagship gene.

**The correction to D-048 that goes with it.** D-048 called HNRNPU "a partial second case carrying the
first step of the chain". `[MEASURED HERE]` that first step is **41 positions of a roughly 825-residue
protein, measured in budding yeast on a domain cut out of the protein**. It is a real measurement and a
much narrower one than the phrase implies.

#### 3.10 `assay:ddg` — price **3** — NEW
**What it physically measures.** The protein is made in bacteria, purified, and then unfolded by adding
guanidinium hydrochloride, a salt that competes for the hydrogen bonds holding the fold together. A
tryptophan buried in the core fluoresces differently once exposed, so the fluorescence against
denaturant concentration gives the energy cost of unfolding. `higher_is_worse`: a bigger number means
the mutant needs less help to fall apart.

```json
{"evidence": "assay:ddg", "gene": "BRCA1", "position": 1699, "alt_aa": "W"}
```
```json
{"evidence": "assay:ddg", "gene": "BRCA1", "position": 1699, "alt_aa": "W", "ref_aa": "R",
 "readout": "other:folding_ddg", "value": 3.02, "unit": "kcal_per_mol", "cost": 3,
 "direction": "higher_is_worse",
 "direction_quote": "A positive value of DDG(U-F) indicates that the mutation is destabilising and a negative value stabilising.",
 "system": "in vitro; purified BRCA1 BRCT repeats (residues 1646-1863) expressed in E. coli; guanidinium hydrochloride equilibrium denaturation at 10 C, pH 8.5, tryptophan fluorescence, three-state fit",
 "source_id": "rowling2010_brca1_brct", "licence": "CC BY-NC 3.0 (NON-COMMERCIAL)", "read": "FULL",
 "scale_note": "About 1.4 kcal/mol is the cost of one hydrogen bond, so 3.02 is a fold giving up roughly two.",
 "censoring_warning": "13 of this set's 36 variants could not be purified at all - they went into inclusion bodies - and the authors conclude those are destabilised MORE than any variant with a number. In any assay with a detection floor the MISSING rows are the extreme ones. If you analyse only the 23 numeric rows you have silently dropped the worst and biased the mean toward mildness."}
```
*(The value shown is the shape of a report, not a row read from the file.)*

**Availability.** `[MEASURED HERE]` **one gene only: BRCA1, 36 rows over 28 positions, residues
1652–1853 — 23 with a number and 13 censored as unpurifiable.** `[MEASURED HERE]` **0 of the 36 is an
exact match for a change our screen measured**, and only 3 of the 28 positions appear in our screen at
all. The licence is non-commercial, the only such source in the collection, so it is flagged for Amit
before it ships.

**Why it is in the menu at all, given that overlap.** Two reasons. It is the only item that returns an
answer in physical energy units rather than a relative score, which is what makes "destabilised" a
quantity rather than a label; and the **censored rows are themselves a purchasable lesson** — an item
whose missing values are its most extreme ones is the cleanest teaching case in the box for the general
rule that a detection floor biases every statistic computed above it.

#### 3.11 `assay:activity` — price **3** — exists, now with more than one window per gene
**What it physically measures.** Depends entirely on the gene, and the report must say which function:
BRCA1 2–304 is autoubiquitination by the RING domain, measured by phage display in a tube; BRCA1
1281–1575 is repair of a cut chromosome, measured as a green fluorescent protein switching on in human
HeLa cells; ERBB2 is pathway output; BRCA2 is survival of a cell that needs the repair pathway.

```json
{"evidence": "assay:activity", "gene": "BRCA1", "position": 1523, "alt_aa": "L"}
```
```json
{"evidence": "assay:activity", "gene": "BRCA1", "position": 1523, "alt_aa": "L", "ref_aa": "F",
 "readout": "activity", "value": -0.41, "unit": "enrich2_score", "cost": 3,
 "direction": "lower_is_worse",
 "direction_quote": "the scores for nonsense variants shifted to the left, scores for synonymous variants remained centered around zero, and scores for missense variants separated into one group that remained centered around zero (functionally normal) and a second, smaller group with scores that shifted to the left (loss of function)",
 "function_measured": "homology-directed repair of a double-strand break, reported by a DR-GFP cassette in the genome",
 "system": "human HeLa-DR-FRT cells, one full-length BRCA1 variant per cell from a single integration site, endogenous BRCA1 silenced by a 3'UTR-targeting siRNA so the cell depends on the variant",
 "source_id": "pmid37917606", "licence": "CC0 1.0", "read": "FULL",
 "window": "1281-1575, 148 positions, 310 scored variants",
 "attrition_note": "310 variants survived of 5,940 possible: 3,925 were created, 889 integrated, 310 cleared the read-count cutoff. 5% of the design space, and which 5% is not random.",
 "gate": "NOT AVAILABLE for BRCA1 - no abundance assay exists at any BRCA1 position. This result is ungated: a low value could be a repair defect or simply less protein, and nothing purchasable here can tell those apart."}
```

**Availability.** `[MEASURED HERE]` BRCA1 two windows — 3,857 changes over 2–304 (18 in our screen) and
310 over 1281–1575 (2 in our screen); ERBB2 9,918 parsed missense over 258–1255 (93 in our screen,
sharing them with its abundance set); plus BRCA2 and HRAS catalogued and not parsed. A gene can carry
**more than one** activity assay measuring **different functions in different systems**, so `function_measured`
and `system` are not decoration: an agent comparing a phage-display number with a HeLa number is
comparing two experiments, and the chain across them is a hypothesis, not a verification (D-016, D-050).

#### 3.12 `assay:ptm_state` — price **3** — NEW, and it is the scientist's requested item
**What it physically measures.** The fraction of the pathway's output enzyme carrying its activating
phosphate, per variant. Mechanically: the variant library is expressed, the cells are split, and two
reagents are used to pull barcodes down — one that binds ERK2 only when it carries the activating
phosphate, one that binds it regardless. The ratio of the two barcode counts is the variant's score. So
**the number is a modification state**, not an activity in the abstract.

```json
{"evidence": "assay:ptm_state", "gene": "ERBB2", "position": 1022, "alt_aa": "K", "mark": "pERK2"}
```
```json
{"evidence": "assay:ptm_state", "gene": "ERBB2", "position": 1022, "alt_aa": "K", "ref_aa": "E",
 "readout": "other:ptm_state", "mark": "pERK2", "value": 1.547, "unit": "ratio_to_wild_type",
 "cost": 3, "direction": "context_two_sided",
 "direction_quote": "a barcode-sequencing assay that converts MAPK pathway activity (ERK2 phosphorylation) into a sequencing-based readout in human cells",
 "reading": "ABOVE wild type. Less phosphate than wild type means the pathway is not being driven; MORE means it is being driven harder. Both are abnormal, in opposite directions, so this readout has no single worse end.",
 "system": "human cells (line not named in the deposit), LABEL-seq",
 "source_id": "urn:mavedb:00001309-b-1", "licence": "CC0 1.0", "read": "FULL",
 "same_library_as": "assay:abundance for this gene - so an abundance result and this result on the same change do not cross systems",
 "class_note": "181 of 8,751 ERBB2 changes with both readouts are above 1.5x wild type with normal abundance. That is the only positively confirming evidence for a toxic-gain mechanism anywhere in this box."}
```

**Availability.** `[MEASURED HERE]` **ERBB2 (9,918 parsed missense) and KRAS (catalogued, 4,138; KRAS is
not in the screen)**. That is all. **This is the same underlying file as `assay:activity` for those two
genes, sold under a second name**, and that is a deliberate honesty move rather than double-selling: the
catalogue files it as activity, which is biologically right, and that filing hides the fact that the
measurement is a modification state. An agent asked to verify a modification mechanism should be able
to find it by its own name. The price is the same (3), and **buying both names for the same change costs
nothing the second time**, because it is the same measurement (§4, the repeat rule).

**What it cannot do, stated because the gap is the point.** `[FROM SURVEY]` This is the **only**
per-variant modification measurement in the whole collection. Everything else the modification survey
found is either a site *annotation* with no value and no direction (UniProt, 413 sites over 40 genes), or
non-commercially licensed and therefore unusable (PhosphoSitePlus CC BY-NC-SA, iPTMnet CC BY-NC-SA), or
behind a sign-in wall that was not evaded (PhosphoSitePlus downloads return an OAuth2 redirect), or in
yeast with alanine substitutions our editors cannot make. So for 45 of 47 genes, "did this change remove
a modification site" is answerable (§3.16) and "is the modification still there" is not.

#### 3.13 `assay:binding` — price **4** — exists for one partner; now many
**What it physically measures.** Depends on the design, and the report must say which, because the
failure modes differ: a two-hybrid reads a reporter gene switched on in yeast; BiFC reads two halves of a
fluorescent protein locked together irreversibly; FRET reads energy hopping between dyes within a few
nanometres; LUMIER reads light from an enzyme tag after a pull-down; split-ubiquitin reads a protease
releasing a reporter.

```json
{"evidence": "assay:binding", "gene": "ERBB2", "position": 753, "alt_aa": "A", "partner": "PTPN11"}
```
```json
{"evidence": "assay:binding", "gene": "ERBB2", "position": 753, "alt_aa": "A", "ref_aa": "K",
 "readout": "binding:PTPN11", "value": -2, "unit": "imex_effect_class_ordinal", "cost": 4,
 "direction": "lower_is_worse",
 "direction_quote": "MI:1128 - Region of a molecule whose mutation or deletion totally disrupts an interaction strength.",
 "scale": "ORDINAL, not continuous: -2 totally disrupted, -1 significantly decreased, 0 no effect, +1 significantly increased. -2 is worse than -1 but not twice as bad, and the gap between them is not a quantity.",
 "system": "split-ubiquitin reconstruction (protein complementation); host Saccharomyces cerevisiae; partner species Homo sapiens; PSI-MI MI:0112",
 "source_id": "imex_mutations", "licence": "CC BY 4.0", "read": "FULL",
 "gate": "PASSED - assay:abundance for this change was bought first and returned 0.935 of wild type.",
 "contamination_warning": "THE OPPOSITE END LIES HERE than in the base-editing screen. In this assay the NO-EFFECT call is the reliable one and the DISRUPTION is contaminated, because eight things lie between a plasmid and a visible colony: the plasmid must arrive, the fusion must be expressed, fold, reach the nucleus, the partners must bind, polymerase must be recruited, the reporter transcribed, the colony grow. Any one of them failing reads as 'no binding'. A wild-type signal, by contrast, proves the protein existed, folded and bound. If you carried 'zeros are untrustworthy' here from the screen, you would discard the best rows in the file and trust the worst.",
 "cross_system_note": "This binding was measured in yeast. Your lethality readout is in human HAP1 cells. Linking them is a hypothesis about mechanism, not ground truth for it."}
```

**Availability.** `[MEASURED HERE]` two kinds, and the box must not blur them.
- **Multiplexed, continuous, thousands of rows:** BRCA1→BARD1 only (4,338 changes, residues 2–304,
  yeast forward two-hybrid, 20 in our screen). KRAS→5 partners catalogued; KRAS is not in the screen.
- **Curated, ordinal, a handful of rows per gene:** 242 rows over **19 genes and 61 distinct named
  partners**, hosts mixed. Per gene: NF2 78 rows / 5 partners, HPRT1 30 / 5, ERBB2 27 / 15, HRAS 17 / 6,
  BRCA2 14 / 4, NFE2L2 13 / 6, FAS 11 / 4, NF1 11 / 1, BAK1 6 / 1, BRCA1 6 / 2, RNH1 6 / 3, BCL2L1 4 / 4,
  KRAS 4 / 2, NRAS 4 / 1, TFRC 4 / 1, BAX 3 / 2, SOX10 2 / 1, CUL3 1 / 1, YAP1 1 / 1.

**The trap, measured.** `[MEASURED HERE]` **3 of the 109 distinct curated changes are an exact match for
a change our screen measured.** Sold at the measurement price of 4, this item would charge an agent four
credits to be told about a different substitution at the same residue. That is why the ordinal records
are **also** sold at price 1 as residue context (§3.17), and why the price-4 item refuses rather than
substitutes when the exact change is absent.

**Two further traps that must travel with the rows.** `[FROM SURVEY]` Ten of ERBB2's fifteen partners are
chaperones or proteasome components (HSP90AA1, STIP1, PSMD2, NUDC, NUDCD3, UNC45B, CACYBP, MLF1, MLF2,
AARSD1), so **increased** binding to them is indirect evidence of misfolding rather than a signalling
lesion. And LUMIER is mechanically a pull-down with a light readout, not an in-cell proximity assay, so
it inherits antibody and washing artefacts.

#### 3.14 `assay:binding_panel` — price **6** — NEW, and it is what makes D-044 step 4 affordable
Every partner measured for **this** change, at once, with the pattern named.

**Why it exists and why the discount.** D-044's step 4 is the discrimination that separates a lost
interface (M1) from a lost cofactor or nucleotide (M6): *every* tested partner lost at once, **with
normal abundance**, is not a surface defect — it means the protein has lost something all its partners
need, as KRAS S17N loses the magnesium-and-phosphate grip that every effector reads. At 4 credits per
partner that test costs 60 credits for ERBB2's fifteen partners, which is an entire budget, so **the
discrimination D-044 calls the distinguishing purchase would never be bought.** A per-partner price does
not merely make the test expensive; it makes the box unable to measure the behaviour it was built to
measure.

```json
{"evidence": "assay:binding_panel", "gene": "ERBB2", "position": 753, "alt_aa": "A"}
```
```json
{"evidence": "assay:binding_panel", "gene": "ERBB2", "position": 753, "alt_aa": "A", "ref_aa": "K",
 "cost": 6, "n_partners": 4,
 "partners": [
   {"partner": "PTPN11", "value": -2, "reading": "totally disrupted"},
   {"partner": "SHC1",   "value": -2, "reading": "totally disrupted"},
   {"partner": "PTPN6",  "value":  0, "reading": "no effect"},
   {"partner": "PTPRR",  "value":  0, "reading": "no effect"}],
 "pattern": "SPLIT: 2 of 4 partners lost, 2 unchanged.",
 "pattern_meaning": "A differential. Misfolding and destabilisation are both REFUTED by this pattern, because either would have taken all four partners together; the two unchanged partners prove the protein was present and folded. What is left is a local change to one docking surface.",
 "unit": "imex_effect_class_ordinal", "direction": "lower_is_worse",
 "system": "split-ubiquitin reconstruction, host Saccharomyces cerevisiae, PSI-MI MI:0112",
 "source_id": "imex_mutations", "licence": "CC BY 4.0", "read": "FULL",
 "gate": "PASSED - abundance 0.935 of wild type, human cells, same change.",
 "warning": "ALL partners lost is NOT a mechanism call on its own. Without a passing abundance result, all-lost is exactly what a protein that is not there looks like. For NF2, where no abundance assay exists at any position, the all-lost pattern is a TRAP and not a discriminator."}
```

**Why a differential beats two absolute measurements, and this generalises.** The shared confounds —
expression level, folding, delivery, transfection efficiency, batch — move both numbers in the same
direction and **cannot produce a split**. So losing exactly one partner while keeping another at
wild-type level forbids every whole-protein explanation at once, by elimination. It is the same reason a
paired test beats two one-sample tests, a within-subject design beats a between-subject one, and an A/B
test beats a before-and-after comparison. `[FROM SURVEY]` The sharpest instance in the surveys is the
BRCA1 BRCT data: variants that disrupt ABRAXAS1 binding while leaving CtIP binding intact refute
misfolding and destabilisation together, **with two binding assays and no abundance assay at all** — the
one legitimate way to skip the gate.

**Availability.** `[MEASURED HERE]` **34 changes over 11 genes** carry two or more measured partners:
NF2 11 changes against 4 partners each, NFE2L2 5, ERBB2 4, HRAS 4, BRCA1 2 (C61G and C64G, each against
BAP1 **and** BARD1), BCL2L1 2, HPRT1 2, RNH1 2, BAX 1, FAS 1. **Of those 34, exactly one also has an
abundance measurement of the same substitution: ERBB2 K753A** (§9).

**A correction to the matrix, measured here.** `assays/MECHANISM-ASSAY-MATRIX.md` §11 item 2b states that
no second partner exists at any BRCA1 residue in the RING window. `[MEASURED HERE]` the curated ordinal
records do carry one: **BRCA1 C61G and C64G each have both BAP1 and BARD1, both totally disrupted,** at
residues 61 and 64, inside 2–304. The matrix's claim is right about the multiplexed data and wrong about
the curated data. It changes little in practice — both partners are lost, BRCA1 has no gate, and
cysteine→glycine is a DNA transversion no cytosine base editor can make, so these are not our changes —
but the correction belongs on the record, and it is a worked example of a zero that was a property of
the measure rather than of the world.

#### 3.15 `assay:self_association` — price **2** — NEW
Whether the protein still binds **a copy of itself**, sold under its own name and never inside the
partner panel.

**Why separate, and why cheaper.** A protein that cannot bind its own copy has usually lost its fold, not
a specific surface, so this reading is **an abundance proxy wearing an interface's clothes**. Counting it
as one of the lost partners in an all-partners-lost test inflates the count with a measurement that is
really about folding, and for NF2 — where self-association is the head-to-tail clamp between the FERM
head and the C-terminal tail — it is not even a separate molecule's interface. Priced at 2 rather than 4
because it is weaker evidence; named separately because the agent must be able to exclude it.

```json
{"evidence": "assay:self_association", "gene": "NF2", "position": 352, "alt_aa": "M"}
```
```json
{"evidence": "assay:self_association", "gene": "NF2", "position": 352, "alt_aa": "M", "ref_aa": "T",
 "readout": "other:self_association", "value": -2, "unit": "imex_effect_class_ordinal", "cost": 2,
 "direction": "see_sign_register",
 "direction_quote": "Interaction perturbing NF2 variants for a given partner were enriched through growth on selective agar lacking adenine and disruptive mutants were identified through next-generation sequence analysis.",
 "sign_warning": "This source is a REVERSE two-hybrid: growth on medium lacking adenine happens when the interaction is LOST, so enrichment means loss and the raw score is higher_is_worse. The BRCA1 BARD1 set is a FORWARD two-hybrid and is lower_is_worse. The two methods sections read almost identically. The box has normalised both into the ordinal above; the quote is here so you can check it.",
 "interpretation_warning": "Self-association is an ABUNDANCE PROXY, not an interface measurement. Do not count it as one of the partners in an all-partners-lost test. For NF2 specifically it is the FERM head clamping this same protein's own C-terminal tail - one molecule, one closed shape - so losing it means the shape changed, not that a partner's surface was deleted.",
 "system": "reverse yeast two-hybrid, Saccharomyces cerevisiae, with human ABL2 kinase co-expressed so the phospho-regulated shapes exist",
 "source_id": "imex_mutations", "read": "FULL"}
```

**Availability.** `[MEASURED HERE]` **43 rows over three genes: NF2 22 rows / 11 changes, HPRT1 20 rows /
10 changes, FAS 1 row / 1 change (V254N).** Known gap in the companion CSV: its generator does not yet
split these out, so they are currently counted inside that gene's `residue_context:binding` and
`assay:binding_panel` records. Fix that in the implementation, because leaving them inside the panel is
exactly the error §3.15 exists to prevent.

#### 3.16 `assay:localisation` — price **3** — NEW, and it refuses more often than it answers
Whether the variant protein ends up where the wild type does.

**What it physically measures.** The variant is expressed with a fluorescent or antibody-detectable tag,
the cells are imaged by microscope, and the variant's pattern is compared with a wild-type well on the
same plate — by two independent human observers plus an automated image pipeline in the arrayed panel, or
as a numerical distance between image profiles in the pooled one.

```json
{"evidence": "assay:localisation", "gene": "BRCA1", "position": 455, "alt_aa": "K"}
```
```json
{"evidence": "assay:localisation", "gene": "BRCA1", "position": 455, "alt_aa": "K", "ref_aa": "E",
 "readout": "localisation", "value": 0.967, "unit": "mislocalisation_distance", "cost": 3,
 "mislocalisation_hit": true, "direction": "higher_is_worse",
 "direction_quote": "This study measured protein subcellular localization and abundance, and cell morphological changes using fluorescence microscopy.",
 "calibration": "The 41 non-hit BRCA1 rows in this set run 0.505 to 0.825; this is the only row called a hit, at 0.967.",
 "system": "human U2OS cells, mNeonGreen-tagged variant from a lentiviral construct, CellProfiler profile of the protein channel",
 "source_id": "urn:mavedb:00001237-a-1", "licence": "CC0 1.0", "read": "FULL",
 "interpretable": false,
 "interpretable_why": "NO ABUNDANCE CHANNEL IS PURCHASABLE FOR BRCA1 AT ANY POSITION. A variant that is destabilised looks mislocalised in an imaging assay - there is less of it, so the pattern changes - and nothing you can buy here separates those two. Treat this as consistent with mislocalisation, never as evidence for it.",
 "contamination_warning": "The BLANK well is the unreliable call in imaging, not the odd-looking one. In the arrayed panel the source paper states that over 90% of non-expressed clones were caused by technical reasons, and KRAS G12V and HRAS G12D - two of the most abundant oncoproteins in real human tumours - both come back as not expressed, which proves the blank is technical."}
```

**Availability.** `[MEASURED HERE]` **BRCA1** 41 changes (pooled U2OS imaging; 1 called a hit; 1 matches
our screen, C64Y) and an arrayed panel of **55 rows, 54 distinct changes, over 12 genes** — rows per gene: HRAS 11, KRAS 8,
NRAS 7, NF2 5, NFE2L2 5, BRCA1 4, HPRT1 4, ERBB2 3, FAS 3, ICAM1 2, PIK3CA 2, SOX10 1 — of which **3 of
the 55 are called mislocalised** and **1 matches our screen exactly** (ERBB2 S842I).

**Two hard rules on this item, both from the matrix.**
1. **Never sold without the gate or an explicit non-separation warning** (§8.1 of the matrix). With no
   abundance channel the assay cannot separate "delivered to the wrong place" from "there is less of it".
2. **VOID, not weak, for the C-terminal-signal genes.** `[MEASURED HERE]` **26 of the 55 arrayed rows
   (47%) are HRAS (11), NRAS (7) or KRAS (8)**, whose membrane address is the CAAX motif at the very end
   of the chain — and the construct's tag is on that end. PEX6 and PEX10 have the same problem with their
   PTS1 signal. The tag destroys the signal under test, so the item refuses for those five genes with the
   mechanism in the message (§7, R6). Selling them cheap would be selling an answer that is wrong for a
   reason we already know.

#### 3.17 `residue_context:binding` — price **1** — NEW
Every curated binding record at **this residue**, whatever substitution it used, with the substitution
named.

**Why it is a separate item at a tenth of the panel price.** `[MEASURED HERE]` 3 of 109 curated changes
match a change in our screen. The honest product is therefore not "your change's binding" but "what is
known about this residue" — and knowing that a *different* substitution at the same position abolishes
four contacts is real evidence about the residue's role, while being no evidence at all about your
substitution's chemistry (D-014: the damage depends on the substitution, not the position alone).

```json
{"evidence": "residue_context:binding", "gene": "NF1", "position": 1204}
```
```json
{"evidence": "residue_context:binding", "gene": "NF1", "position": 1204, "ref_aa": "R", "cost": 1,
 "records": [
   {"alt_aa": "W", "partner": "SPRED1", "value": -1, "reading": "significantly decreased"},
   {"alt_aa": "L", "partner": "SPRED1", "value": -1, "reading": "significantly decreased"},
   {"alt_aa": "G", "partner": "SPRED1", "value":  0, "reading": "no effect"}],
 "your_change_measured": true,
 "position_lesson": "Three substitutions at one residue, two that cost binding and one that does not. The residue matters AND the substitution matters: a position-level feature cannot express this.",
 "unit": "imex_effect_class_ordinal", "direction": "lower_is_worse",
 "system": "yeast two-hybrid, PSI-MI MI:0018", "source_id": "imex_mutations",
 "licence": "CC BY 4.0", "read": "FULL",
 "numbering_warning": "NF1 positions in this source follow canonical P21359; our screen follows P21359-2, which is canonical minus residues 1371-1391. Positions at or below 1370 carry the same number in both and are safe, including this one. Three records in this file sit above 1370 and are marked UNVERIFIED and excluded from any join rather than shifted."}
```

**Availability.** `[MEASURED HERE]` 242 rows, 102 distinct residues, **19 genes** (list in §3.13), of
which **12 residues are also in our screen**.

#### 3.18 `residue_context:ptm_site` — price **1** — NEW
Whether this change destroys a known modification site, and which modification.

**Why price 1, and why it is not an assay.** This is a curated annotation, not an experiment. It has no
value and no direction, because a site annotation is a statement that *something* is attached there, not
a measurement of how much. `[MEASURED HERE]` 413 sites over 40 of the 47 genes in UniProt release
2026_04; 7 genes have none. The annotation aggregates mass-spectrometry evidence from many papers and
cell types, so it has no single system either.

```json
{"evidence": "residue_context:ptm_site", "gene": "SF3B1", "position": 129, "alt_aa": "F"}
```
```json
{"evidence": "residue_context:ptm_site", "gene": "SF3B1", "position": 129, "alt_aa": "F", "ref_aa": "S",
 "readout": "other:ptm_site_ablated", "value": null, "direction": "not_applicable", "cost": 1,
 "site": {"type": "MOD_RES", "description": "Phosphoserine", "position": 129},
 "ablates_site": true,
 "mechanism": "A phosphoserine site needs its serine: the attached phosphate group hangs off the serine's own hydroxyl oxygen. Phenylalanine has no hydroxyl, so no phosphate can be attached and that regulatory switch is permanently off.",
 "what_this_is_NOT": "This is an annotation, not a measurement. It does not say the site was modified in any particular cell, nor how much, nor whether losing it matters. For 45 of 47 genes no per-variant modification-state measurement exists at any price; ERBB2 and KRAS are the exceptions (assay:ptm_state).",
 "system": "curated UniProt annotation, release 2026_04, aggregating mass spectrometry from many papers and cell types; evidence codes such as ECO:0007744",
 "source_id": "uniprot_2026_04", "licence": "CC BY 4.0", "read": "FULL"}
```

**Availability.** `[MEASURED HERE]` **46 changes over 16 genes** where a change our screen can actually
make destroys an annotated site: SF3B1 13, BRCA1 4, EEF2 4, HNRNPU 4, YAP1 4, MED12 3, NF1 3, BRCA2 2,
TFRC 2, CUL3 1, ERBB2 1, FAS 1, FOXA2 1, HRAS 1, NFE2L2 1, PELP1 1. **All 46 of 46 are an exact match for
a change in our screen**, because the file was built by intersecting the annotation with our reachable
changes — the only item in the menu with complete overlap, and the only one with no number.

#### 3.19 `grade:null_vs_hypomorph` — price **2** — NEW
How much function is left: none at all, or some. A **grade**, not a mechanism.

**What makes it possible, and why only here.** A multiplexed assay that includes its own nonsense
variants carries an **internal ruler**: those variants end the protein chain early, so whatever score
they land on *is* the score of having no protein. A missense variant sitting at that level is a
functional null; one between it and wild type is partly working. **Our own LFC provably cannot do this**:
its zero is already ambiguous between tolerated and never-edited (D-045), so an intermediate LFC is
ambiguous three ways. This is an item the free data cannot give at any price, which is exactly what makes
it worth selling.

```json
{"evidence": "grade:null_vs_hypomorph", "gene": "BRCA1", "position": 1523, "alt_aa": "L",
 "readout": "activity"}
```
```json
{"evidence": "grade:null_vs_hypomorph", "gene": "BRCA1", "position": 1523, "alt_aa": "L", "ref_aa": "F",
 "readout": "activity", "cost": 2,
 "variant_score": -0.41, "wild_type_score": 0.0, "nonsense_median": -1.12, "n_nonsense": 21,
 "fraction_of_null": 0.37,
 "grade": "hypomorph",
 "grade_rule": "0 means wild type, 1 means at the nonsense level. Below 0.25 is normal, above 0.75 is a functional null, in between is a hypomorph. These cuts are the BOX's, not the authors'.",
 "authors_own_call": "The source's authors call 27 of their 310 variants intermediate by their own thresholds, which are not these.",
 "system": "human HeLa-DR-FRT, DR-GFP homology-directed repair", "source_id": "pmid37917606",
 "licence": "CC0 1.0", "read": "FULL",
 "scope_warning": "This grade is about this ASSAY's function in THIS system. A variant that is a null for homology-directed repair in HeLa cells may retain other BRCA1 functions, and the grade says nothing about lethality in HAP1."}
```

**Availability.** `[MEASURED HERE]` wherever the underlying set carries scored nonsense variants:
**BRCA1 activity 1281–1575** (21 nonsense, authors call 27 of 310 intermediate), **BRCA1 activity 2–304**
and **BRCA1 binding:BARD1 2–304** (both include `*` rows — our own 18-change overlap contains BRCA1 155*),
and **ERBB2** activity and abundance (the deposit carries `Ter` rows). Not available where the set has no
nonsense variants, and the refusal says which sets do.

---

### GROUP D — conditions: the same assay in a changed world

#### 3.20 `contrast` — price **4** per extra arm — NEW
The same assay on the same change under one named changed condition.

**Why a condition contrast answers a question an absolute number cannot.** It names the *route*. The
clearest case we hold: LZTR1 is the adaptor that hands RAS proteins to a cullin-3 ubiquitin ligase, the
machine that tags them for destruction. If a variant is low in abundance **because that route is eating
it**, deleting LZTR1 must bring it back; if it is low because the chain cannot hold its shape, deleting
LZTR1 changes nothing, because a misfolded protein has many ways to be destroyed. One comparison
separates "actively degraded through a named route" from "simply will not fold" — two mechanisms that
look identical in a single abundance number.

```json
{"evidence": "contrast", "gene": "KRAS", "position": 14, "alt_aa": "I",
 "readout": "abundance", "condition": "LZTR1ko"}
```
```json
{"evidence": "contrast", "gene": "KRAS", "position": 14, "alt_aa": "I", "ref_aa": "V",
 "readout": "abundance", "cost": 4,
 "arms": {"baseline": 0.412, "LZTR1ko": 0.907}, "delta": 0.495,
 "reading": "restored_by_LZTR1ko",
 "reading_meaning": "Low at baseline, normal when the degradation route is removed. The protein folds; it was being destroyed. Compare low_in_both, which means it does not fold.",
 "class_counts_for_context": "Across 3,634 KRAS changes with both arms: 2,512 normal in both, 438 low in both, 22 restored by the knockout, 662 other.",
 "unit": "ratio_to_wild_type", "direction": "lower_is_worse",
 "system": "human cells (line not named), LABEL-seq, baseline against LZTR1 knockout",
 "source_id": "urn:mavedb:00001302-b-1 and -d-1", "licence": "CC0 1.0", "read": "FULL",
 "gene_warning": "KRAS is NOT in our lethality screen. This contrast is mechanism evidence with no lethality readout attached."}
```

**Availability.** `[MEASURED HERE]` two contrasts parsed: **KRAS abundance, baseline against LZTR1
knockout**, 3,634 changes (2,512 normal in both, 438 low in both, **22 restored by the knockout**, 662
other); and **BRCA2 exon 13 activity in three arms** — no drug, cisplatin, olaparib — 252 nucleotide-level
variants of which 49 are intronic, 168 tolerated in all three, 26 fatal in all three and **8 sensitive
only under a drug**. `[FROM SURVEY]` catalogued and not parsed: HRAS with and without its activating and
deactivating partners (four arms).

**The trap, and it is the subtlest one in the menu.** `[FROM SURVEY]` For BRCA2 the mean score moves by
only −0.107 under cisplatin and −0.137 under olaparib, while the **standard deviation grows from 0.455 to
0.513 to 0.651** and the worst score falls from −1.82 to −3.22. **Read the spread, not the mean.** A drug
changes the selection pressure on the whole population, so the scores land on a different *scale*, not
merely a different level; had the means shifted and the spreads not grown, the "conditional" variants
would have been a rescaling artefact and nothing more.

#### 3.21 `contrast_panel` — price **5** — NEW
Every arm at once, with the spread computed. Priced below three single arms (12) for the same reason the
binding panel is: the comparison across arms **is** the measurement, and pricing it per arm would make
the only correct reading of the item unaffordable. Report shape is `contrast` with all arms in `arms`,
plus `sd_by_arm`, `worst_by_arm` and `spread_grew: true|false`.

---

### GROUP E — saturation: the question base editing cannot ask

#### 3.22 `dms_region` — price **5** — exists
Every substitution measured at **one residue** in one readout.

**Why it is the most expensive item.** It answers the question our data structurally cannot: our cytosine
base editors reach **26 of the 380 possible substitutions**, charge flips only as E→K, and proline never
(D-015). So "what else at this position is tolerated" has to come from saturation data, and when it
comes, it comes 19 rows at a time. It is priced top of the menu because it is the broadest single answer
in the box, not because it is the best one.

```json
{"evidence": "dms_region", "gene": "BRCA1", "position": 64, "readout": "binding:BARD1"}
```
```json
{"evidence": "dms_region", "gene": "BRCA1", "position": 64, "ref_aa": "C", "readout": "binding:BARD1",
 "cost": 5,
 "substitutions": [{"alt_aa": "A", "value": -1.88}, {"alt_aa": "D", "value": -2.01},
                   {"alt_aa": "G", "value": -1.95}, {"alt_aa": "S", "value": -0.42},
                   {"alt_aa": "Y", "value": -1.77}],
 "n_substitutions": 19, "wild_type_value": 0.0,
 "reachable_by_our_editors": ["Y"],
 "reachability_note": "Of the 19 substitutions measured here, 1 is reachable by a cytosine base editor, so 18 of these rows describe chemistry our screen can never test. That is the point of buying this item - and the reason a prediction trained only on our reachable changes has seen a biased sample of chemistry.",
 "direction": "lower_is_worse", "system": "Saccharomyces cerevisiae, forward two-hybrid",
 "source_id": "urn:mavedb:00000003-b-2", "licence": "CC0 1.0", "read": "FULL"}
```
*(Values illustrate the shape; `reachable_by_our_editors` is computed from the codon, not assumed.)*

**Availability.** Wherever a multiplexed set exists: BRCA1 activity (two windows), BRCA1 binding:BARD1,
ERBB2 abundance, ERBB2 activity / PTM state, HNRNPU abundance, and KRAS's sets for the gene not in our
screen.

---

### GROUP F — items specified here that refuse for every gene

Three items appear in the menu and in `cost()` and **refuse for all 47 genes**. That is deliberate, and
§8.2 argues it: an item that refuses with a reason teaches the agent what kind of evidence would settle
the question and that we do not have it; an item that is simply absent teaches nothing, and invites the
agent to believe the mechanism it would have tested cannot be proposed.

#### 3.23 `assay:splicing` — PROPOSED, NO DATA
Would measure whether the change alters how the gene's RNA is cut and joined — an exon skipped, or the
transcript destroyed. `[MEASURED HERE]` **zero datasets for all 47 genes.** The measure behind that zero:
the catalogue's own readout table across 105 MaveDB score sets naming our genes lists viability 37,
abundance 19, activity 16, binding 20, localisation 1, membrane insertion 1 — and **no splicing row at
all**. The six surveys also searched GEO, Zenodo, figshare, MaveRegistry and the primary literature by
method term. So: none found by these searches; not "none exists".

**The failure mode that makes this worse than a plain gap.** Almost every assay we hold expresses the
variant from a plasmid, and a plasmid carries the coding sequence **without introns**. A change that
destroys a splice signal therefore has nothing to act on, and the assay reports a **normal** protein. So
for M4 the box's evidence does not merely fall silent — it actively reads "fine". Only saturation genome
editing in the real gene, or a minigene exon-inclusion assay, or allele-specific RNA sequencing can see
it.

#### 3.24 `assay:death_route` — PROPOSED, NO DATA
Would say **how** the cell died: apoptosis through BAX and BAK, p53-dependent arrest, mitotic
catastrophe, senescence, differentiation. `[MEASURED HERE]` the `DTH` column of the mechanism matrix is
empty in all nine mechanism rows, independently confirmed by all six surveys. **This upgrades D-018 from
a judgement to a measured property of the available evidence.**

**Why the free data cannot substitute.** A base-editing screen measures how much a barcode became rarer.
Rarer can mean apoptosis, another death route, slower division, arrest, senescence or differentiation,
and the LFC cannot tell them apart. So task 3's last link is **written and reviewed, never bought and
never scored against a measurement**, and the box should say so in the task text rather than let an agent
spend looking for it. What would change this: transcriptome-per-cell profiling of cells carrying
endogenous base edits in our lines, or per-variant caspase or annexin-V reporters. D-018 found no public
example of the former.

#### 3.25 `edit_efficiency` — PROPOSED, NO DATA
Would say whether the edit actually happened — the measurement that disambiguates a near-zero LFC, which
D-045 called probably the most valuable purchase available in this box. **No such readout exists in the
screen we hold** (D-051), which is why proto5's three-valued label has to lean on guide count instead and
why that dependence had to be published rather than hidden. Getting it needs a screen that reports allele
frequencies or per-guide editing rates. The refusal points the agent at `be_guide`, which is the nearest
purchasable thing and is not the same thing.

## 4. The price list, and the `cost()` docstring the agent reads word for word

BroadBox prints `cost()`'s docstring to the agent **verbatim**, which makes it the one place where the
box's whole opinion about experimental design is unavoidable. It is therefore written in plain words, and
it states the traps as well as the prices.

### 4.1 The code

```python
# Prices are in credits. The budget is 60 credits, which is the same number as today's 60 experiments,
# so a run that only ever buys the pooled base-editing value behaves exactly as it does today.
PRICES = {
    # free: the gates on the budget itself
    "catalogue":                  0,
    "depmap_bound":               0,
    "anchors":                    0,
    # base editing: breadth, reliability, locality
    "be_screen":                  1,
    "be_screen:line":             1,
    "be_guide":                   2,
    "be_line_panel":              3,
    "be_neighbourhood":           3,
    # residue context: evidence about the residue, not about your change
    "residue_context:binding":    1,
    "residue_context:ptm_site":   1,
    # the mechanism chain, in the order in which it can be interpreted
    "assay:abundance":            2,
    "assay:self_association":     2,
    "grade:null_vs_hypomorph":    2,
    "assay:ddg":                  3,
    "assay:activity":             3,
    "assay:ptm_state":            3,
    "assay:localisation":         3,
    "assay:binding":              4,
    "assay:binding_panel":        6,
    # conditions
    "contrast":                   4,
    "contrast_panel":             5,
    # saturation
    "dms_region":                 5,
    # specified, and refusing for every gene in this box
    "assay:splicing":             0,
    "assay:death_route":          0,
    "edit_efficiency":            0,
}
```

### 4.2 The docstring, as the agent sees it

```
What each kind of evidence costs, in credits, out of the 60 you are given.

FIVE RULES BEFORE THE LIST.

1. ASKING WHAT EXISTS IS FREE. `catalogue` costs nothing and tells you, for the protein in front of
   you, which items exist, over which residues, in which experimental system, and what is absent and
   why. Availability is NOT uniform: of the 39 genes in this panel, 14 carry no functional assay of
   any kind, and the richest gene carries ten items. Buy the catalogue first. You are not being
   charged to find out what this box is missing.

2. A REFUSAL IS FREE AND IT IS INFORMATION. A request the box cannot answer costs nothing and the
   message names what you CAN buy instead. Being refused is a cheap way to map the box.

3. A REPEAT IS FREE. Asking the same question twice costs nothing and returns the same report; every
   table here is a recorded measurement, so nothing is drawn at random and nothing improves with
   repetition. Two different NAMES for the same underlying measurement also count as a repeat:
   `assay:activity` and `assay:ptm_state` are the same file for ERBB2 and KRAS, sold under two names
   because one name is biologically right and the other says what was physically measured.

4. ABUNDANCE FIRST, AND NOT ONLY BECAUSE IT IS CHEAP. A binding, activity or localisation result on a
   variant whose abundance is low measures nothing about binding, activity or localisation: the
   protein has to be present and folded to register in any of those assays at all. So abundance is
   not merely the cheap step, it is the step that decides whether the expensive steps mean anything.
   Results bought out of order are delivered with `interpretable: false` and a reason, and the order
   you bought them in is recorded. ONE LEGITIMATE EXCEPTION: two partners at the same residue, where
   one is lost and the other is kept at wild-type level, refutes both misfolding and destabilisation
   on its own, because no whole-protein problem can take one partner and spare another.

5. WHICH END OF A MEASUREMENT LIES IS NOT THE SAME END IN EVERY ASSAY, AND THE INSTINCT TRANSFERS
   WRONGLY. In the base-editing screen the NEAR-ZERO value is the unreliable one: the edit may never
   have been made, at roughly a third failure, and the strong negative is the one that informs. In the
   binding data the opposite holds: the NO-EFFECT call is reliable - a wild-type signal proves the
   protein existed, folded and bound - while the DISRUPTION is contaminated, because eight separate
   steps lie between a plasmid and a visible yeast colony and any one of them failing reads as "no
   binding". In an abundance assay the NORMAL call is the weak one and the LOW call is specific. In a
   purified folding-energy set the MISSING rows are the extreme ones, because they could not be
   purified at all. In imaging the BLANK well is usually technical. In a drug-arm contrast read the
   SPREAD, not the mean. If you carry "zeros are untrustworthy" from the screen into the binding data,
   you will throw away the best rows in the file and trust the worst.

THE LIST.

 0  catalogue                what exists for this protein, and what does not, and why not.
 0  depmap_bound             how much deleting this whole gene slows this cell line. A missense is at
                             worst a deletion, so if deleting the gene does not hurt the line, NO
                             missense in it can be fatal there. Free, and it can re-grade an
                             ambiguous near-zero.
 0  anchors                  five changes whose answer is already known, with their values.

 1  be_screen                one change's log2 fold change, pooled over the three lines the label is
                             defined on.
 1  be_screen:line           the same change in ONE named line. Two of the five, A375 and HA1E, are
                             not part of the label: buying them tells you about generality, not the
                             answer.
 2  be_guide                 every individual guide's own value for one change, and how many there
                             are. The reliability purchase: most changes here rest on a single guide,
                             and two guides making the same change differ by about a third of a log2
                             unit on average, so an unreplicated value may be noise - or an edit that
                             never happened.
 3  be_line_panel            all five lines at once, with the spread. Cheaper than the five singles
                             because a published cross-cell-type study of one of our own genes found
                             nearly half of the loss-of-function variants in one line scoring neutral
                             in another - so the chance that a second line disagrees is near one half,
                             and the pooled mean represents neither line.
 3  be_neighbourhood         every measured change within a window of residues, with guide counts.
                             Held-out changes are removed and the count of removals is reported.

 1  residue_context:binding  every curated binding record at this RESIDUE, whatever substitution it
                             used. Cheap because it is usually a DIFFERENT substitution than yours:
                             only 3 of 109 curated changes match a change this screen measured. It
                             tells you what the residue does, not what your change does.
 1  residue_context:ptm_site whether your change destroys an annotated modification site, and which.
                             An annotation, not an experiment: no value, no direction, no system.

 2  assay:abundance          is the protein still there. THE GATE.
 2  assay:self_association   does it still bind a copy of itself. Sold separately and priced below a
                             named partner because it is an ABUNDANCE PROXY in an interface's clothes:
                             a protein that cannot bind its own copy has usually lost its fold. Never
                             count it as one of the partners in an all-partners-lost test.
 2  grade:null_vs_hypomorph  how much function is left - none, or some - measured against the
                             nonsense variants inside the same assay, which score what having no
                             protein looks like. The screen's own values CANNOT give you this,
                             because its zero is already ambiguous.
 3  assay:ddg                the energy cost of unfolding, in kilocalories per mole, on purified
                             protein. One gene, one domain. Its unpurifiable variants are its most
                             destabilised ones and they have no number.
 3  assay:activity           does the protein still do its job. Which job, and in which system, is in
                             the report: one gene can carry two activity assays measuring different
                             functions in different organisms.
 3  assay:ptm_state          is the modification still there - the physical quantity behind the
                             activity score for the two genes that have it. Two-sided: less than wild
                             type and more than wild type are both abnormal.
 3  assay:localisation       is the protein in the right compartment. Refused outright for the five
                             genes whose targeting signal is at the C terminus, because the
                             construct's tag sits on exactly that signal and destroys the thing being
                             tested. Without an abundance result it cannot tell "delivered to the
                             wrong place" from "there is less of it", and it says so.
 4  assay:binding            binding to ONE named partner, so your answer names the interface instead
                             of guessing it.
 6  assay:binding_panel      every partner measured for this change, at once. Cheaper than two singles
                             because the PATTERN is the measurement: every partner lost together, with
                             normal abundance, is not a lost surface - it means something all the
                             partners need is missing, a cofactor or a nucleotide. One partner lost
                             and another kept is a local surface change, and it refutes misfolding and
                             destabilisation at the same time. Pricing per partner would make the one
                             discrimination this item exists for cost an entire budget.

 4  contrast                 the same assay, same change, one named changed condition - a gene knocked
                             out, a drug added. It names the ROUTE: a variant that is scarce because a
                             particular destruction route is eating it comes BACK when that route is
                             removed, while one that simply cannot fold does not care.
 5  contrast_panel           every arm at once, with the spread. Read the spread: a drug moves the
                             whole population onto a different scale, so a mean shift alone can be a
                             rescaling artefact.

 5  dms_region               every substitution measured at ONE residue in one readout. The most
                             expensive item because it answers the question this screen structurally
                             cannot: cytosine base editing reaches 26 of the 380 possible amino-acid
                             swaps, makes charge flips only as glutamate to lysine, and never
                             introduces proline. "What else at this position is tolerated" has to come
                             from saturation data.

THREE ITEMS EXIST IN THIS LIST AND REFUSE FOR EVERY GENE, and you should know why rather than wonder.
 -  assay:splicing           no splicing or RNA-level measurement exists for any of these 47 genes by
                             our searches. Worse than absent: nearly every assay here expresses the
                             variant from a plasmid, which has no introns, so a change that wrecks a
                             splice signal has nothing to act on and the assay reports a NORMAL
                             protein. Do not read "normal" as evidence against a splicing mechanism.
 -  assay:death_route        nothing anywhere tells you HOW the cell died. A fold change measures how
                             much rarer a barcode became, and rarer can mean apoptosis, another death
                             route, slower division, arrest, senescence or differentiation. The death
                             step of your answer is written and reviewed, not bought and not scored
                             against a measurement.
 -  edit_efficiency          whether the edit actually happened - the one measurement that would
                             resolve the near-zero ambiguity - is not in this screen. be_guide is the
                             nearest thing you can buy, and it is not the same thing.
```

---

## 5. Why these prices: four principles, and the arithmetic that proves cheap-and-early wins

### 5.1 Principle one — the gate is the cheapest real measurement, because it decides whether the others parse
`assay:abundance` at 2 is the cheapest item that returns a number about the protein. That is not a
judgement about how hard the experiment is; it is a statement that **a binding result on an absent
protein is not a cheap answer, it is no answer.** D-044 ordered the chain abundance → activity → binding
and called it cheap-to-expensive. The matrix's reading, which this price list adopts, is stronger: it is
the only order in which the later results can be interpreted at all. Pricing it first makes the correct
order also the cheap order, so an agent does not have to choose between being right and being thrifty.

**The generalisable principle: a measurement that establishes whether other measurements are
interpretable is a different kind of thing from a measurement of the quantity you care about, and it
should cost less.** It is why a loading control is cheaper than the blot, why a calibration curve is
cheaper than the samples, and why a sanity check on your pipeline is cheaper than the analysis.

### 5.2 Principle two — a bundle discount is the box stating an opinion where the agent cannot ignore it
Three items cost less than the sum of their parts: `be_line_panel` 3 against 5 singles,
`assay:binding_panel` 6 against 8 for two partners, `contrast_panel` 5 against 8 for two arms. In each
case **the comparison across the members is the measurement**, and a per-member price would make the only
correct reading unaffordable. ERBB2 has fifteen curated partners: at 4 each, D-044's distinguishing
purchase costs 60 credits, which is the whole budget, so the box would have made the behaviour it most
wants to observe impossible to afford — and would then have concluded that agents do not do it.

**The honest trade-off, stated because it is a real cost.** Pricing the panel at 6 makes it strictly
better than buying two partners separately, so an agent need not realise *why* it wants more than one
partner — it just takes the cheap option. Pricing it at 7 instead would preserve that second design
signal while still being cheaper than three singles. I chose 6 and accepted the loss, because the box has
exactly one strong design signal it can score without touching the contaminated labels — **did you buy
the gate first** — and protecting that one is worth more than adding a weak second one. If the first run
shows agents buying panels without understanding them, raise it to 7.

### 5.3 Principle three — resolution is priced, so a near-miss cannot be sold as an answer
Three price bands, and the band is the resolution rather than the effort:

| price | what you get | why it is worth that |
|---|---|---|
| 1 | evidence about the **residue** — a different substitution, or an annotation with no number | `[MEASURED HERE]` only 3 of 109 curated changes, and 0 of 36 folding-energy rows, match a change our screen measured. At the measurement price this item would be charging four credits for a near-miss. |
| 2–4 | a measurement of **your change** | the thing the agent actually asked for. |
| 5–6 | every substitution at a residue, or every partner, or every arm | the broadest answers, and the ones that let an agent beat a neighbour-averaging baseline or run the M1-against-M6 discrimination. |

**Why this matters beyond pricing.** An agent handed a residue-level record at a measurement price will
reasonably treat it as a measurement of its change — and then a position-level fact becomes a
substitution-level claim. D-014 is explicit that the damage depends on the substitution's chemistry and
not the position alone, and `[MEASURED HERE]` NF1 residue 1204 proves it inside our own data: R1204W and
R1204L both reduce SPRED1 binding while **R1204G has no effect**. Same residue, three substitutions, two
answers. The price is how the box tells the agent which kind of claim it just bought.

### 5.4 Principle four — free means "we will not charge you for our own gaps"
Three items cost nothing, and in each case charging would bias the measurement rather than fund it.
`catalogue`: 14 of 39 panel genes carry no assay, so charging to discover that taxes agents unequally
according to which protein they were handed. `depmap_bound`: it is a free logical bound, and it is also
the cheapest available repair to a known defect in our own labels. `anchors`: the single most valuable
behaviour ever observed in this box was an agent spending its first five experiments on calibration, and
charging for that would put the box in competition with the thing it most wants to see.

### 5.5 The arithmetic: buying the gate first spends less and learns more

The requirement is explicit — *an agent that buys abundance before buying three binding assays should
spend less and learn more.* Here is the whole comparison, on ERBB2 K753A, the one change in the box where
both routes can actually be run (§9).

| run | purchases | credits | what it can conclude |
|---|---|---|---|
| **A. gate first** | `catalogue` 0 → `assay:abundance` 2 → `assay:binding_panel` 6 | **8** | Abundance normal, 2 of 4 partners lost and 2 kept. **M1 identified, M2 and M6 both refuted.** Chain complete, 52 credits unspent. |
| **B. gate first, minimal** | `catalogue` 0 → `assay:abundance` 2 → `assay:binding` ×2 (one lost, one kept) 8 | **10** | Same conclusion, 2 credits worse, and only if it happened to pick one lost and one kept partner. |
| **C. no gate** | `assay:binding` ×3 12 | **12** | Three partner results and **no conclusion**. Any pattern is still explicable by the protein not being there. Each result is stamped `interpretable: false`. |
| **D. everything** | `assay:binding` ×4 16 → `assay:abundance` 2 | **18** | The right answer, at 2.25× run A's cost, with the gate bought last — where it can only tell the agent whether to throw its earlier purchases away. |

**8 < 10 < 12 < 18, and the cheapest run is the only one that is complete at every step.** The ordering
holds by construction rather than by luck, and it holds for the other chains too: the destabilisation
chain finishes in **one purchase** (`assay:abundance` 2, a low value and a stop), while the same question
approached through binding costs 6 and cannot answer it, because a protein that is not there loses every
partner.

**And the part that matters most for this project:** the column "what it can conclude" is scoreable
**without the held-out labels**. Run C's failure is visible in the purchase order alone. The box's
standing problem is that 60 experiments never beat a free rule on the labelled task (D-026, D-031); this
gives it a second axis of evidence about reasoning that the label contamination cannot touch.

## 6. Which items exist for which gene, and how the box says so

### 6.1 The rule
**The box never implies uniform availability, and it never charges an agent to discover that something
is missing.** D-048 states the hard limit and it has not softened: a stepwise chain can exist for a
minority of these genes and a full one for almost none. The menu therefore has to carry its own coverage
map, in three layers:

1. **The file.** `assays/MENU-AVAILABILITY.csv` ships in the public archive: 74 records, one per (gene,
   item), with row count, distinct changes, position window, experimental system, direction, source
   identifier, licence-bearing source, and `exact_overlap_screen` — how many of that item's changes are
   also changes our own screen measured. An agent that wants to plan before spending can read it whole.
2. **The free query.** `catalogue` (§3.1) answers for one gene, including an `absent` list with a reason
   per missing item, so an agent does not have to parse a CSV to plan one protein.
3. **Every refusal.** §7: a refusal names what can be bought instead, for that gene. An agent that never
   reads the file or the catalogue still cannot be led into believing the menu is uniform.

### 6.2 The measured map

`[MEASURED HERE]` from `MENU-AVAILABILITY.csv`, built today. `P` marks a gene in the 39-gene lethality
panel; `.` marks one of the 8 catalogued genes that is **not in our screen at all** (ELOF1, HPRT1, KRAS,
MCL1, PSMA6, RPS20, SNRPD1, SOX10 — so KRAS, the box's richest mechanism gene, has no lethality readout).
Counts in brackets are distinct amino-acid changes.

| | gene | items it carries |
|---|---|---|
| P | **BRCA1** | activity (3,857 over 2–304) · activity (310 over 1281–1575) · binding:BARD1 (4,338) · ddG (36) · null-vs-hypomorph grade (310) · binding panel (2) · residue context binding (3) · residue context PTM (4) · localisation (41 pooled + 4 arrayed) — **10 items, and no abundance at any position** |
| P | **ERBB2** | abundance (9,457 over 686–1255) · activity (9,918) · PTM state (9,918) · binding panel (4) · residue context binding (5) · residue context PTM (1) · localisation (3) — **7 items, the only within-system abundance+activity pair** |
| P | FAS | binding panel (1) · residue context binding (10) · residue context PTM (1) · localisation (3) · self-association (1) |
| P | HRAS | binding panel (4) · residue context binding (10) · residue context PTM (1) · localisation (11, **VOID — CAAX**) |
| P | NFE2L2 | binding panel (5) · residue context binding (5) · residue context PTM (1) · localisation (5) |
| P | NF2 | binding panel (11) · residue context binding (12) · self-association (11) · localisation (4) — **and no abundance, which makes the all-lost pattern a trap** |
| P | BRCA2 | condition contrast, 3 drug arms (203) · residue context binding (13) · residue context PTM (2) |
| P | BAX / BCL2L1 / BAK1 / BCL2L2 | DepMap bound · binding panel (1–2) · residue context binding (2–6) |
| P | HNRNPU | abundance (718 over residues 6–46, **in yeast, on an isolated 41-residue domain**) · residue context PTM (4) |
| P | NF1 | residue context binding (11) · residue context PTM (3) |
| P | NRAS | residue context binding (4) · localisation (7, **VOID — CAAX**) |
| P | RNH1 | binding panel (2) · residue context binding (4) |
| P | CUL3 / TFRC / YAP1 | residue context binding (1–4) · residue context PTM (1–4) |
| P | EEF2 / FOXA2 / MED12 / PELP1 / SF3B1 | residue context PTM only (1–13) |
| P | ICAM1 / PIK3CA | localisation only (2) |
| . | KRAS | condition contrast ±LZTR1 (3,634) · localisation (8, **VOID — CAAX**) · residue context binding (3) · abundance + activity + 5 partners catalogued — **the richest mechanism gene, and not in our screen** |
| . | HPRT1 | binding panel (2) · residue context binding (11) · self-association (10) · localisation (4) |
| . | SOX10 / MCL1 | residue context binding (2) / DepMap bound |

**The 14 panel genes that carry nothing at all:** ARNT, CD33, CD81, FBXO42, KPNB1, NUDT5, PAX8, PEX10,
PEX6, PMAIP1, POLR1C, SLC25A28, STEAP3, TNFSF10. For these, the menu is base editing and DepMap, and the
catalogue says so in one line. That is 36% of the panel, and it is the honest headline of this design:
**the expansion takes assay coverage from 2 genes to 25 of 39, and leaves 14 with no mechanism evidence
of any kind.**

### 6.3 Three consequences the box must state rather than imply

1. `[MEASURED HERE]` **No gene in the panel can run a complete chain inside one experimental system.**
   ERBB2 comes closest — abundance and activity from the same library in the same human cells — and its
   only named-partner data is 27 curated ordinal rows in mixed hosts. KRAS has every step and crosses
   from human cells to yeast between step 1 and step 2, and is not in our screen.
2. `[MEASURED HERE]` **On BRCA1, the gene where all three tasks can be posed, the gate does not exist.**
   Four readouts, four windows, three of them disjoint: activity 2–304, BARD1 2–304, activity 1281–1575,
   ddG 1652–1853. Every BRCA1 mechanism answer is therefore ungated, the box must say so, and an agent
   must not be marked down for failing to buy something unbuyable.
3. **A chain that crosses systems is a hypothesis, not a verification** (D-016, D-050). The box should
   refuse to print the word "verified" across a system boundary and should print instead, e.g.,
   *"verified within Saccharomyces cerevisiae; hypothesis across to HAP1"*. `[MEASURED HERE]` our chains
   cross systems more often than not: of the 29 genes with any item, the only within-system
   abundance-and-activity pair in the whole collection is ERBB2's.

---

## 7. The refusal messages, verbatim

**A refusal is a product, not an error.** It costs nothing, it names what can be bought instead, and it
is often the cheapest way to learn the shape of the box. Fifteen cases; each message is written as the
agent would see it, in the `{"field": ..., "message": ...}` shape proto5 already uses.

**R1 — a base-editing request for a held-out change** *(keep today's text; it works)*
> `BRCA1 123F` is the held-out change `brca1-123F`. Its base-editing value is what you are asked to
> predict, so it cannot be bought. A functional assay of the same change is a different measurement and
> can be: for BRCA1 that is `assay:activity`, `assay:binding` with `partner: BARD1`,
> `grade:null_vs_hypomorph`, `assay:localisation` and `dms_region`. Note that BRCA1 has no abundance
> assay at any position, so those results will be ungated.

**R2 — a change the screen never measured**
> The base-editing screen holds no measurement of `MED12 45Q`. The changes it does hold are the
> published list `measured_conditions`; 3,467 changes over 39 genes. `be_neighbourhood` with
> `position: 45` returns every measured change within 10 residues, which is the usual reason for asking
> about a change that is not there.

**R3 — an assay that does not exist for that gene**
> No abundance assay exists for `NF2` in this box, and none was found for it in any public source by six
> surveys. Abundance exists for 2 genes only: ERBB2 (9,457 changes, residues 686–1255, human cells) and
> HNRNPU (718 changes, residues 6–46, in yeast on an isolated domain). What NF2 does carry:
> `assay:binding_panel` (11 changes against 4 named partners each), `residue_context:binding` (12
> changes), `assay:self_association` (11 changes) and `assay:localisation` (4 changes). **Read this
> before you use the partner panel on NF2:** with no abundance measurement, "every partner lost" and
> "the protein is not there" look identical, so the all-partners-lost pattern cannot be used as a
> mechanism call for this gene. `catalogue` is free and lists all of this.

**R4 — the assay exists but not at that residue**
> The `BRCA1` `binding:BARD1` assay measured nothing at residue 1699. It covers residues 2 to 304, 303 of
> them. Residue 1699 falls inside a different BRCA1 window: `assay:ddg` covers 1652–1853 (36 variants, on
> purified protein in a tube), and `assay:activity` has a second window at 1281–1575. **BRCA1's four
> readouts occupy four windows and three of them do not overlap**, so a chain assembled across them
> crosses both windows and systems. `catalogue` lists every window.

**R5 — the residue is covered but not that substitution**
> The `ERBB2` abundance assay measured residue 753 but not the change to cysteine. It holds 18
> substitutions at that residue; `dms_region` with `readout: abundance` returns all of them at once for 5
> credits, and `residue_context:binding` returns what is known about the residue for 1.

**R6 — localisation on a gene whose targeting signal is at the C terminus**
> `assay:localisation` is refused for `HRAS`, and the rows exist. HRAS is addressed to the inner face of
> the cell membrane by its CAAX motif — the last four residues of the chain — where an enzyme attaches a
> fatty tail that does the sticking. Every construct in the imaging panel carries its detection tag on
> that same C terminus, so the tag blocks the signal the experiment would be testing. **Those rows are
> void, not weak evidence**, and selling them would sell you an answer that is wrong for a reason we
> already know. The same applies to KRAS and NRAS (CAAX) and to PEX6 and PEX10 (PTS1, the last three
> residues). 26 of the 55 rows in that panel are void for this reason. What you can still buy for HRAS:
> `assay:binding_panel` (4 changes), `residue_context:binding` (10) and `residue_context:ptm_site` (1).
> What would fix it: an imaging set tagged at the N terminus, or a knock-in fluorescent reporter.

**R7 — buying out of order** *(not a refusal: delivered, charged, and stamped)*
> Delivered with `"interpretable": false` and:
> *"You have not bought `assay:abundance` for this change. A binding result on a variant that is not
> present measures nothing about the interface, because the protein has to be there and folded to
> register at all. This number is recorded and so is the order you bought it in. `assay:abundance` costs
> 2 credits. One exception: if you buy a second partner at this residue and it comes back at wild-type
> level, that split refutes misfolding and destabilisation on its own and you do not need the gate."*

**R8 — splicing**
> No splicing or RNA-level readout exists for any of these 47 genes. The measure behind that zero: across
> 105 multiplexed score sets naming these genes, the readout types are viability 37, abundance 19,
> activity 16, binding 20, localisation 1, membrane insertion 1 — and no splicing row at all; six surveys
> also searched GEO, Zenodo, figshare, MaveRegistry and the primary literature by method term. So: none
> found by these searches, which is not the same as none existing. **One thing to carry away rather than
> a substitute to buy:** nearly every assay in this box expresses the variant from a plasmid, and a
> plasmid has no introns, so a change that destroys a splice signal has nothing to act on and the assay
> will report a normal protein. Do not read "normal" as evidence against a splicing mechanism here.

**R9 — the death route**
> Nothing in this box, and nothing the surveys found anywhere, measures **how** a cell died. A base-editing
> fold change measures how much rarer a barcode became, and rarer can mean apoptosis, another death
> route, slower division, arrest, senescence or differentiation — the readout cannot separate them. The
> death step of your answer is therefore written and reviewed by people, not scored against a
> measurement, and the box says so rather than grading a confident guess. What would change it:
> transcriptome-per-cell profiling of cells carrying endogenous base edits in these cell lines, or
> per-variant caspase or annexin-V reporters. No public example of the former with endogenous base edits
> has been found.

**R10 — modification state where only a site annotation exists**
> `assay:ptm_state` exists for 2 genes: ERBB2 and KRAS, where a multiplexed assay measured
> phospho-ERK2 occupancy per variant. For `SF3B1` there is no per-variant modification measurement at any
> price. What exists is `residue_context:ptm_site` at 1 credit: a curated annotation saying a
> modification site is there and which one. **The difference matters:** the annotation has no value and no
> direction, so it cannot tell you whether the modification was present in any particular cell or whether
> losing it mattered. Everything else found was non-commercially licensed (PhosphoSitePlus, iPTMnet),
> behind a sign-in wall that was not evaded, or measured in yeast with alanine substitutions our editors
> cannot make.

**R11 — a partner that was not measured**
> `partner` `KEAP1` is not measured for `NFE2L2`. KEAP1 is NFE2L2's defining partner and the surveys
> searched specifically for a deep mutational scan of that interface and found none — only alanine
> scanning and structural work. The partners that **are** measured for NFE2L2: APEX1, BRPF3, CERS2, IRF2,
> KPNA2, RELA, across 5 changes. `assay:binding_panel` returns all of them for one change at 6 credits.

**R12 — a condition arm that does not exist**
> `condition` `olaparib` is not an arm of any `KRAS` assay. The arms KRAS has: `baseline` and `LZTR1ko`
> (abundance, 3,634 changes). Drug arms exist for one gene only: BRCA2 exon 13, with `no_drug`,
> `cisplatin` and `olaparib`. `contrast_panel` returns every arm a gene has at once, with the spread,
> for 5 credits — and the spread is the part worth reading.

**R13 — edit efficiency**
> `edit_efficiency` does not exist in this screen. It is the measurement that would resolve the near-zero
> ambiguity directly — whether the edit happened at all — and the screen we hold does not report allele
> frequencies or per-guide editing rates. The nearest purchasable thing is `be_guide` at 2 credits: every
> individual guide's value and how many guides there are. It is a reliability measurement, not an
> efficiency measurement, and treating one as the other is the mistake this refusal exists to prevent.

**R14 — a grade where the assay has no internal null**
> `grade:null_vs_hypomorph` needs an assay that scored its own nonsense variants, because those variants
> end the protein chain early and so measure what having no protein looks like. The `HNRNPU` abundance
> set has no scored nonsense variants in the parsed rows, so there is no internal ruler. Sets that do
> carry one: BRCA1 activity 1281–1575 (21 nonsense variants), BRCA1 activity 2–304, BRCA1
> binding:BARD1 2–304, and ERBB2 activity and abundance.

**R15 — an unknown item, or a field the box has nothing to sell for**
> `evidence` `assay:thermal_shift` is not one of the 25 items this box names. `catalogue` is free and
> lists the items that exist for your protein; `cost`'s own documentation lists all 25, including the
> three that refuse for every gene and why.
>
> *(and, for an invented field)* This box has no replicates to sell. Every table in it is a recorded
> measurement, so a second request returns the same report and costs nothing. If you want replication,
> `be_guide` returns each guide's own value for a change, which is the only replication this data has.

## 8. What this makes measurable — and what is only measurable in principle

### 8.1 Measurable now, on data already on this machine

**1. Whether the agent buys in the only interpretable order — and this is the one that matters most.**
Today nothing about an agent's spending is scoreable except the final prediction, and the final
prediction is graded against labels we know are contaminated (D-045, D-051). The gate gives a second
axis: did the run establish that the protein was present before measuring what it does. `[MEASURED HERE]`
§5.5 shows the gate-first route costing 8 credits and settling the mechanism against 12 for the ungated
route settling nothing. **This is scoreable with no reference to the held-out labels at all**, which is
the first evidence-about-reasoning signal in this project that the central defect cannot contaminate.

**2. The differential test, and so the refutation of two mechanisms at once.** `[MEASURED HERE]` 34
changes across 11 genes carry two or more measured partners. A split result — one partner lost, another
at wild-type level — forbids misfolding and destabilisation simultaneously, because a whole-protein
problem moves every partner together and cannot produce a split.

**3. Lost interface against lost cofactor (M1 against M6), the discrimination D-044 calls distinguishing.**
Needs a partner panel **and** a passing gate. `[MEASURED HERE]` **exactly one change in the collection has
both: ERBB2 K753A** (§9). For NF2, which has the richest partner panel in the box (11 changes against 4
partners each), the gate does not exist, so the all-lost pattern is a trap rather than a discriminator —
and the box must say that in the refusal rather than let an agent walk into it.

**4. A toxic-gain mechanism with positive confirming evidence, for the first time.** `[MEASURED HERE]`
**181 of 8,751 ERBB2 changes score above 1.5× wild type in phospho-ERK2 occupancy with normal abundance**
(my cut, not the authors'). The mechanism matrix recorded M5 as having no confirming purchase; it has one
for one gene. The honest boundary: *more pathway signal* is gain of function; *toxic* is a further claim
that needs a lethality readout, and ERBB2 is not essential in our lines.

**5. A three-step chain with a lethality readout attached, which the project has not had.** `[MEASURED
HERE]` **90 ERBB2 changes carry a base-editing log fold change in our five lines, an abundance
measurement and an activity measurement**, with abundance and activity from the same library in the same
human cells. That is five times D-050's BRCA1 set, and unlike it the first two steps do not cross
systems. **The caveats are as important as the count, and both are the contaminated end of their own
assay:** 0 of the 90 fall below half wild-type abundance, so step 1 returns "normal" for all 90 and never
discriminates inside this set — and normal is exactly the abundance call you cannot trust; and only 3 of
the 90 pass the fatal cut, because ERBB2 is not essential in our lines, so the lethality side is nearly
all near-zero values, which is exactly the LFC call you cannot trust. **It is a chain demonstration set,
not an evaluation set** — the same honest verdict as D-050's 18, reached on a bigger and better-aligned
set.

**6. Three changes that are fatal in our cells and that the mechanism assays call normal.** `[MEASURED
HERE]` of the 90, the three passing the fatal cut (LFC at or below −0.8547) are **ERBB2 D1089N** (LFC
−1.280 on 1 guide, abundance 1.109, activity 1.059), **ERBB2 E1022K** (−1.052 on 1 guide, abundance
1.113, **activity 1.547 — hyperactive**) and **ERBB2 P1233L** (−0.972 on 2 guides, abundance 0.933,
activity 0.887). Two of the three are `unexplained` by every assay we can sell; E1022K is a measured
candidate for a gain-of-function lethality, and it is the one charge flip of the three — glutamate to
lysine, the only charge flip our editors can make. Note also that two of the three rest on a single
guide, so D-045's ambiguity applies to the *strength* of the value even though the sign is informative.
**A box that can pose "explain these three, and buy whatever you like" is asking a real question** — the
answer is not recoverable from the menu, and that is the point.

**7. Null against hypomorph, which the free data provably cannot give.** `[MEASURED HERE]` four score
sets carry their own nonsense variants as an internal ruler (BRCA1 ×3, ERBB2 ×2). Our LFC cannot grade
partial loss because its zero is already ambiguous, so an intermediate LFC is ambiguous three ways.

**8. A degradation route named rather than guessed.** `[MEASURED HERE]` KRAS, 3,634 changes with
abundance in two arms: **22 are restored by removing LZTR1** (actively degraded through that named route)
against 438 low in both (will not fold). One comparison separating two mechanisms that a single
abundance number merges. KRAS is not in our screen, so this is mechanism evidence with no lethality
attached.

**9. A drug-dependent effect, read correctly.** `[MEASURED HERE]` BRCA2 exon 13, three arms, 252
nucleotide-level variants: 168 tolerated in all three, 26 fatal in all three, **8 sensitive only under a
drug**. `[FROM SURVEY]` and the reading that makes it honest: the arm means move by only −0.107 and
−0.137 while the standard deviation grows 0.455 → 0.513 → 0.651. Read the spread.

**10. Whether the agent can tell residue-level evidence from substitution-level evidence.** `[MEASURED
HERE]` NF1 R1204W and R1204L both reduce SPRED1 binding while R1204G does not. The price bands make the
distinction purchasable (1 credit for the residue, 2–4 for the change), so an agent that treats a
residue record as a measurement of its own change has made a visible error.

**11. That 22% of binding evidence points the other way.** `[MEASURED HERE]` 54 of 242 curated rows
record binding going **up**. For ERBB2 the increases are to chaperones and proteasome subunits, where
more binding means the quality-control machinery has noticed a misfolded protein. An agent reading only
`lower_is_worse` discards all 54.

### 8.2 Measurable in principle only, because the data does not exist

Stated plainly, with the acquisition named, because an item that refuses with a reason teaches more than
an item that is absent.

| what cannot be settled | the measure behind the zero | what would fix it |
|---|---|---|
| **Splicing (M4), for any gene** | 0 datasets over 47 genes; the readout table across 105 multiplexed score sets naming our genes has no splicing row, and six surveys also searched GEO, Zenodo, figshare, MaveRegistry and the literature by method term | saturation genome editing that sequences transcripts; minigene exon-inclusion assays; allele-specific RNA sequencing. **And until then, remember the failure is not silence: a plasmid has no introns, so every assay we hold will read "normal" for a splicing lesion.** |
| **The death route, every gene, every mechanism class** | the `DTH` column is empty in all nine rows of the mechanism matrix, confirmed independently by all six surveys. **This upgrades D-018 from a judgement to a measured property of the available evidence** | transcriptome-per-cell profiling of cells carrying endogenous base edits in our lines; per-variant caspase or annexin-V reporters |
| **Dominant-negative, as distinct from gain of function** | no dosage contrast anywhere: nobody measured the variant alone against the variant co-expressed with wild type | the same activity readout in two arms. Two arms, a predicted sign flip, and it separates two classes the box currently merges |
| **Modification state for 45 of 47 genes** | per-variant modification measurement exists for ERBB2 and KRAS only; everything else is a site annotation with no value, or non-commercially licensed, or behind a sign-in wall, or in yeast with alanine | targeted mass spectrometry per variant, or a phospho-specific antibody readout in a pooled format |
| **Mislocalisation for the five C-terminal-signal genes** | 26 of 55 imaging rows are on HRAS, NRAS or KRAS; the tag sits on the CAAX motif under test. PEX6 and PEX10 have the same problem with PTS1. **Void, not weak** | an imaging set tagged at the N terminus, or knock-in fluorescent reporters |
| **The gate, on BRCA1, at any position** | 4 readouts in 4 windows; no abundance assay anywhere in the gene | a BRCA1 abundance multiplexed assay over residues 2–304 — the window where our 18 dual-readout changes live |
| **A near-zero LFC, directly** | no editing-efficiency readout exists in the screen we hold (D-051) | a screen reporting allele frequencies or per-guide editing rates. D-045 called it the single most valuable purchase the box could offer |
| **M8, a conformational-state shift, as its own class** | NF2 has the only conformation-labelled partner panel and no abundance axis, so the pattern cannot be told from absence | one NF2 abundance dataset. `[FROM SURVEY]` everything else M8 needs is already held — one dataset creates one new mechanism class |

### 8.3 The cheapest two acquisitions, in two different currencies

**No new measurement at all:** fetch the BRCA1 BRCT interaction scores the surveys already found and
licensed — `pmid40966517`, CC BY 4.0, data stated at Mendeley `10.17632/9fckzvn6wf.1`, article read
`FULL`, data `NOT-OPENED`. Over 4,000 variants, site-saturated, **two named partners (ABRAXAS1 and CtIP)
over one window**, with separation-of-function variants already identified by the authors. That closes a
lost-interface chain **in two purchases with no abundance assay at all** — the only legitimate way to
skip the gate — on a gene that currently has no gate to buy.

**One new dataset:** an **NF2 abundance axis**. It is the single acquisition that turns the box's richest
partner panel from a trap into a discriminator, and `[FROM SURVEY]` everything else a conformational-state
class needs is already held.

---

## 9. One worked case that needs the whole menu: ERBB2 K753A against K753M

One residue. Two substitutions. Two different mechanisms, and **no single item on the menu can tell them
apart.** `[MEASURED HERE]`, every number read from files on this machine today.

| | **K753A** (lysine → alanine) | **K753M** (lysine → methionine) |
|---|---|---|
| `assay:abundance` (human cells, LABEL-seq) | **0.935** of wild type — normal | **0.689** of wild type — partly reduced |
| `assay:binding_panel` | PTPN11 **−2**, SHC1 **−2**, PTPN6 **0**, PTPRR **0** (split-ubiquitin, yeast host) | CACYBP **+1**, HSP90AA1 **+1**, MLF2 **+1**, NUDCD3 **+1** (LUMIER, human HEK293T) |
| the pattern | two partners totally disrupted, two unchanged | four partners bound **more** than wild type |
| what the partners are | PTPN11 and SHC1 are signalling adaptors; PTPN6 and PTPRR are phosphatases | all four are chaperones or proteasome-associated: the cell's protein quality-control machinery |
| mechanism | **M1, a lost interface.** Positively identified: the two unchanged partners prove the protein was present and folded, which refutes misfolding and destabilisation; the split refutes a cofactor defect, which would have taken all four | **M2, misfolding.** Less protein *and* the quality-control machinery gripping it harder — the same lesion seen from two sides |
| total cost | `catalogue` 0 + `assay:abundance` 2 + `assay:binding_panel` 6 = **8 credits** | the same **8 credits** |

**Why this case justifies the whole design, in four points.**

1. **It is the only change in the collection where the gate and a multi-partner panel both exist for the
   same substitution.** `[MEASURED HERE]` 34 changes carry ≥2 partners; 1 of the 34 also has an abundance
   measurement of that exact substitution.
2. **Today's box cannot express either answer.** Its ERBB2 offering is a log fold change. Both of these
   mechanisms would have to be guessed.
3. **An increase is evidence, and a `lower_is_worse` reader throws it away.** K753M's four `+1` rows are
   the confirming evidence for its mechanism. `[MEASURED HERE]` 54 of 242 curated rows are increases;
   22% of the file.
4. **Two assays, two systems, and the box must say so.** K753A's abundance is in human cells and its
   binding in a yeast host; K753M's binding is in human HEK293T by LUMIER, which is mechanically a
   pull-down with a light readout and inherits antibody and washing artefacts. The chain is **verified
   within each system and a hypothesis across them** (D-016, D-050), and the report says that rather than
   printing "verified".

**The one thing this case is not.** Neither substitution is reachable by a cytosine base editor:
lysine→alanine and lysine→methionine both need DNA changes our editors cannot make. So these are
**residue-level mechanism evidence**, sold as such, and they say what residue 753 does — not what one of
our own changes at 753 would do. The menu's price bands exist so that an agent cannot mistake the one for
the other.

**The generalisable lesson, which is why this is the worked case rather than a prettier one.** Two
different substitutions at one position produced two different *kinds* of failure, not two amounts of the
same failure. Alanine removes the lysine's long positively charged arm and leaves a small stub, which
deletes a docking contact while the fold survives; methionine replaces it with a long oily chain that the
protein's surface has no place for, so the fold itself gives way. **The side chain's chemistry decides
which mechanism you get, which is precisely D-014's claim, and it is why a feature computed from the
position alone — burial, conservation, domain membership — is blind to the difference by construction.**
The same principle runs through every structure-function question: a mutation is not a magnitude, it is
a chemical substitution with a direction.

## 10. What to implement, in order, and what I did not do

### 10.1 Implementation order, cheapest-with-most-effect first

1. **`catalogue` at price 0, served from `MENU-AVAILABILITY.csv`.** Nothing else in this design is honest
   without it, and it is a file read and a dictionary lookup. One change to `public.json`: ship the CSV
   and replace the four hand-written `assay_coverage` strings with a pointer to it.
2. **Parameters as fields, with the colon forms kept as aliases** (§2). A normalisation function of about
   ten lines, and every existing example file and strategy keeps working.
3. **`interpretable: false` and the purchase order recorded** (§7 R7). This is the scoring change that
   matters most, because it is the only signal about reasoning that the contaminated labels cannot touch.
   It needs the oracle to see the request history, which proto5's `oracle(request, hidden, context)`
   already receives.
4. **The three price-1 context items and the two panels.** `residue_context:binding`,
   `residue_context:ptm_site`, `assay:binding_panel`, `be_line_panel`. All four read files already parsed
   to the brief's schema, so this is parsing and pricing, not acquisition.
5. **`assay:ptm_state` for ERBB2 and KRAS**, which is the local LABEL-seq copy already on disk under a
   second item name, with the repeat rule making the second name free.
6. **`depmap_bound` — but fetch all 47 genes first** (§3.2). Five genes are on disk; the script exists in
   this repository; an item that exists for 5 and refuses for 42 teaches the wrong lesson.
7. **The three refusing items** (`assay:splicing`, `assay:death_route`, `edit_efficiency`). Pure text, and
   they close three questions an agent would otherwise spend credits circling.
8. **`assay:abundance` and `assay:activity` for ERBB2 into the private tables**, which is what makes §9
   and the 90-change chain set actually purchasable. ERBB2 is already in the panel.

### 10.2 What I did not do, reported rather than hidden

- **Nothing was implemented.** No file under `starter/sandboxes/` was touched. The prices, the docstring
  and the refusals are written to be pasted, not pasted.
- **No primary paper was opened for this document**, and no download was made. The resource guard read
  WARN throughout, and the one claim used from outside our own files (the HAP1-against-mammary-epithelial
  discordance) is `[FROM SURVEY]` and `ABSTRACT`-read, used only to justify a price.
- **The three mechanism cuts in §0 item 3 and §8.1 item 4 are mine** — abundance below 0.5 and 0.8,
  activity above 1.5 — not the source authors'. Their sensitivity is untested. Any number computed from
  them (21, 1,373, 634, 1,207, 181, 5,335) moves if they move, and a sweep belongs in the implementation.
- **The example values in four report blocks are illustrative of the shape**, not rows read from a file,
  and each is marked: `be_line_panel`, `assay:ddg`, `assay:activity` for BRCA1 1523L, `dms_region`, and
  the `grade` block. Every number in §0, §6, §8 and §9 is read from a file.
- **`DECISIONS.md` was not edited.** Five entries need amendment and I did not make them, because that
  file has an owner:
  1. **D-044**, step 1: the chain's ordering is justified by **interpretability**, not price — and step 1
     is unavailable on BRCA1 at any price.
  2. **D-048**: "HNRNPU carries the first step of the chain" is 41 positions of roughly 825, in yeast, on
     an isolated domain; and BRCA1 carries no abundance assay at any position, so the gene where all
     three tasks can be posed cannot start its chain.
  3. **D-050**: its 18 BRCA1 changes are now the *second*-largest dual-readout set; `[MEASURED HERE]`
     ERBB2 has **90** changes with a lethality readout plus abundance plus activity, and its first two
     steps do not cross systems. The honest verdict on both sets is the same — a chain demonstration, not
     an evaluation set.
  4. **D-018**: its judgement that the box cannot grade the death route is now a measured property of the
     available evidence, confirmed independently by six surveys.
  5. **Matrix §11 item 2b**: a second BRCA1 partner at one residue in the RING window does exist, in the
     curated ordinal records — BRCA1 C61G and C64G, each against BAP1 and BARD1 (§3.14).
- **`MENU-AVAILABILITY.csv` has one known gap**: self-association rows are still counted inside each
  gene's `residue_context:binding` and `assay:binding_panel` records rather than split out as
  `assay:self_association` (43 rows over NF2, HPRT1, FAS). Fix in implementation; leaving them inside the
  panel is the exact error §3.15 exists to prevent.
- **Budget size is a proposal.** 60 credits, chosen so that a run buying only the pooled base-editing
  value behaves exactly as today's 60-experiment box does. Whether that is the right number is an
  empirical question for the first run, and §5.5's inequality holds at any budget.

---

## 11. Provenance, and how to reproduce every `[MEASURED HERE]` number

Every number tagged `[MEASURED HERE]` comes from a file already on this machine, parsed today,
2026-12-02. Three scripts, all run with `python -P` so that a planted module in a data directory cannot
be imported, with data paths passed as arguments and the scripts kept outside the data directories:

```
# per-dataset counts, windows, directions, genes, partners
python -P <scratchpad>/menu_counts.py  D:\...\functionfollowsform\assays

# exact-change overlap between every new dataset and our own screen
python -P <scratchpad>/joins.py        D:\...\functionfollowsform\assays \
                                       D:\...\starter\sandboxes\ffff-proto5\private

# the ERBB2 tier table and the 90-change triple overlap
python -P <scratchpad>/tiers.py        C:\Temp\ffff-dms \
                                       D:\...\functionfollowsform\assays \
                                       D:\...\starter\sandboxes\ffff-proto5\private

# the companion availability file, 74 records over 29 genes
python -P <scratchpad>/build_availability.py \
    D:\...\functionfollowsform\assays \
    D:\...\starter\sandboxes\ffff-proto5\private \
    C:\Temp\ffff-dms \
    D:\...\functionfollowsform\assays\MENU-AVAILABILITY.csv
```

**Sources read, with licence and read tag:**

| source | licence | read |
|---|---|---|
| `assays/data/*.csv` (6 files, 18,716 rows) — ERBB2 abundance, HNRNPU abundance, BRCA1 activity ×2, BRCA1 binding:BARD1, BRCA1 ddG | CC0 1.0, except the BRCA1 ddG set at **CC BY-NC 3.0, non-commercial** | `FULL` |
| `assays/binding-imex-parsed.csv` (242 rows, 19 genes, 61 partners) | CC BY 4.0 (IntAct) | `FULL` |
| `assays/localisation-cpg0026-panel-rows.csv` (55) and `localisation-mavedb-00001237-a-1-BRCA1.csv` (42) | CC0 1.0 both | `FULL` |
| `assays/ptm-sites-uniprot.csv` and `ptm-ablating-changes-schemashape.csv` (413 sites / 47 rows) | CC BY 4.0, UniProt release 2026_04 | `FULL` |
| `assays/conditions-KRAS__*.csv` (3,634) and `conditions-BRCA2__*.csv` (252) | CC0 1.0 | `FULL` |
| `C:\Temp\ffff-dms\erbb2-labelseq\mavedb_00001309-b-1_scores.csv` (11,142 rows, 9,918 parsed missense) | CC0 1.0 | `FULL` |
| `starter/sandboxes/ffff-proto5/` — `public.py`, `public.json`, `sandbox.py`, `private/*.csv` | ours | `FULL` |
| `aiscientist/track1-firstprinciples/T3-Q2-depmap-bcl2family.csv` (25 rows, 5 genes × 5 lines) | DepMap via Open Targets | `FULL` |
| `assays/BRIEF.md`, `assays/CATALOGUE.md`, `assays/MECHANISM-ASSAY-MATRIX.md`, `DECISIONS.md` | ours | `FULL` for the first three; `PART` for DECISIONS.md (D-018, D-043–D-052 read in full, the rest by heading) |
| the six survey reports (`assays/*-FINDINGS.md`) | ours | `SECONDHAND` — their findings are tagged `[FROM SURVEY]` throughout and are their authors' claims, not mine |

**One note on the rule about our own reports.** Everything tagged `[FROM SURVEY]` traces to a survey
document in this repository, not to the primary record. Where such a claim carries weight in this design
— the near-half HAP1 against mammary-epithelial discordance that justifies the cell-line price, the BRCT
differential that justifies the one legitimate skip of the gate, the ERBB2 abundance median that explains
why a normal call is weak — it is labelled, and the primary source is named so that whoever implements
this can open it. **No `[FROM SURVEY]` number should be quoted onward from this document without opening
the source it cites.** That is the rule that keeps one early mistake from becoming a consensus.

**Resource guard:** `WARN` at the start of this task (26.0 GB RAM free, 21%, CPU 26%, C: 24.8 GB free)
and nothing heavy was run: no downloads, no model loads, six small CSV parses and one 11,142-row file
read in a stream.
