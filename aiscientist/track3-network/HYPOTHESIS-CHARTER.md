# The hypothesis admission charter

**Written and committed 2026-12-02, BEFORE a single hypothesis was generated.** That ordering is this
deliverable's main safeguard and it is the reason this file has its own date and its own commit. Track 3
queen Q6, question: *what would make a generated hypothesis about a route to apoptosis testable in this
box?* Part B of Q6 — the scoped generation run — is in `GENERATION.md` and
`data/generated_routes.csv`, and it was produced only after this file was committed.

Nothing in this file was chosen after seeing a survivor count. If a later reader wants to check that,
the git history of this file against `data/generated_routes.csv` is the record.

---

## Words spelled out, because this document is read alone

Every abbreviation is expanded at first use here even where an earlier report expanded it, because a
document that is read by itself cannot borrow a definition from another one.

- A **missense change** swaps one amino acid in a protein for a different amino acid. A **stop-gain**
  (also called nonsense) puts a stop signal in the middle, so the protein is cut short. A **silent**
  change alters the DNA letter but leaves the amino acid the same.
- **Log fold change, LFC**: how much the population of cells carrying one edit grew or shrank over the
  screen, on a doubling (log base 2) scale. Minus one means roughly half as many cells as the controls.
- A **guide RNA** (ribonucleic acid; also written sgRNA, single guide RNA) is a short RNA that
  base-pairs with one strand of the DNA and so tells the editor protein where to work.
- A **cytosine base editor, CBE**, is the Cas9 protein (the DNA-finding part of CRISPR, clustered
  regularly interspaced short palindromic repeats), disabled so it does not cut both strands, fused to
  a **cytidine deaminase** — an enzyme that strips the amine group (−NH₂) off carbon 4 of cytosine's
  ring and leaves uracil behind. When the DNA is next copied, the machinery reads that uracil as
  thymine. So a C·G base pair becomes a T·A base pair. **BE3** and **BE4** are two such editors; both
  of ours use rat APOBEC1 as the deaminase. **Our screens use cytosine editors only**, so the only
  chemistry available to us is C→T (read as G→A on the other strand). There is no adenine editor in
  our data.
- **Intrinsic apoptosis** is the cell's internal suicide route. Two pore-forming proteins, **BAX** and
  **BAK** (gene `BAK1`), punch holes in the outer membrane of the mitochondrion; **cytochrome c**, a
  small electron-carrying protein normally held between the two mitochondrial membranes, leaks into the
  cytoplasm; it binds **APAF1** to build a wheel-shaped complex called the **apoptosome**; that
  activates **caspase-9**, a protein-cutting enzyme, which activates **caspase-3**, which dismantles
  the cell. **BCL-xL** (gene `BCL2L1`), **MCL1** and **BCL-w** (gene `BCL2L2`) are brakes that hold BAX
  and BAK shut by binding their pore-forming helices. **NOXA** (gene `PMAIP1`) is one of the levers
  that pulls a brake off.
- **Extrinsic apoptosis**: a death ligand outside the cell — **TRAIL** (gene `TNFSF10`) or FASLG —
  binds a death receptor in the membrane (**FAS**, or a TRAIL receptor); the receptor's tail recruits
  adaptor proteins into a **death-inducing signalling complex**; **caspase-8** activates there.
- A cell is **primed** for apoptosis when BAX and BAK are already poised and only a brake is holding
  them. Take the brake away and the cell dies. An unprimed cell survives losing the brake.
- **p53** (gene `TP53`) is the damage-sensing transcription factor that, when phosphorylated by
  damage-sensing kinases, raises NOXA and PUMA (which free BAX and BAK) or raises p21 (which stops the
  cell cycle instead of killing).
- **Reactome** is a curated, peer-reviewed database of human biological reactions. Its data is released
  under **CC0** (Creative Commons Public Domain Dedication: copy, modify and redistribute, even
  commercially, no permission needed, attribution encouraged but not required). Read FULL from
  `https://reactome.org/license`, section 1(c) "Data", on 2026-12-02.
- **HGNC**, the HUGO Gene Nomenclature Committee, is the body that assigns official human gene symbols.
- **MCC, Matthews correlation coefficient**, scores a yes/no prediction using all four cells of the
  confusion matrix, so it sits near zero for any constant answer. This project never quotes plain
  accuracy, because answering "nothing is fatal" scores about 0.85 here while discovering nothing.

---

## The problem this charter exists to prevent

The scientist asked for exhaustive hypothesis generation over the proteome. The brief's instruction is
to do that **last and scoped**, and the reason is measured rather than stylistic. This project has
retracted nine confident conclusions (`DECISIONS.md` D-036 through D-040), and the failure mode in all
of them was the same: a result was produced first and its denominator examined afterwards. The sharpest
case is D-036. Five per-gene quality gates were intersected over 47 genes; two genes survived; that
near-empty intersection was read as a biological finding about the panel's properties being mutually
exclusive. It was arithmetic. Two of the five gates passed at 27.7% each, so intersecting five gates
with two that narrow yields about 1.5 genes **by construction** — and the measured mean pairwise phi
coefficient across the gates was −0.041, meaning no systematic association at all. The observed 2
slightly *exceeded* the 1.47 that independence predicts.

A hypothesis generator over 19,413 protein-coding genes is the same machine with a bigger input. So the
charter is written first, its tests are written as code before they are run, and **Part B reports a
funnel with denominators and an explicit comparison against what independence predicts** rather than a
survivor list.

---

## What "testable in this box" means, mechanically

The box is `ffff-proto5`. An agent in it can do exactly two things: read the public task text, and spend
a budget on `experiment` calls. Each call names an `evidence` type. That menu — seven items, from
`PROTO5-SPEC.md` section 2, itself from `DECISIONS.md` D-043 and D-044 — is the complete list of
physical facts the box can return:

| evidence type | what comes back | the physical quantity behind it |
|---|---|---|
| `be_screen` | one amino-acid change's LFC in **one named cell line** | relative abundance of a DNA barcode in a pooled population, start versus end |
| `be_guide` | one **individual guide's** value for that change | the same quantity, before averaging across guides |
| `edit_efficiency` | evidence the edit actually occurred, where it exists | fraction of sequencing reads carrying the edited base |
| `assay:abundance` | is the protein still present | steady-state protein level, from a multiplexed abundance assay |
| `assay:activity` | does the protein still do its job | a function-coupled selection or reporter |
| `assay:binding:<PARTNER>` | does it still bind one named partner | a two-hybrid or display selection against that partner |
| `dms_region` | saturation data around a position | the same assay types, at every amino acid in a window |

Three consequences follow directly, and they are what the five criteria below encode.

**First, the readout for lethality counts barcodes, not deaths.** A pooled screen measures how much of
the population carries a given edit at the end relative to the start. A cell that died, a cell that
stopped dividing, a cell that senesced, a cell that differentiated and a cell that merely divides at
90% of the control rate all lose barcode share. Nothing in the seven items above separates them
(`DECISIONS.md` D-018). That is why criterion C4 exists and why it is the hard one.

**Second, the assay is one-sided.** What the table annotates is the edit a guide was *predicted* to
make. A cytosine base editor has to be delivered, expressed, and then its deaminase has to catch the
target cytosine inside the short single-stranded bubble that opens when the guide pairs with the
opposite strand, within a window a few bases from the protospacer adjacent motif (the short DNA
sequence Cas9 must find before it will bind). If the cytosine sits badly in that window, or the guide
is poorly expressed, the cell keeps two wild-type copies and grows normally — and the table records LFC
≈ 0 for a change **that was never made**. The measured editing-failure rate looks like roughly a third
(D-045). So a strong negative is informative and a near-zero is ambiguous, which is why criterion C5
demands not merely a chemically reachable substitution but one that our own scorability table calls
`measured`.

**Third, the chemistry is narrow.** Of the 380 ordered amino-acid substitutions (stops excluded), our
cytosine editors reach **26, which is 7%** (D-015 addendum, recomputed from the standard genetic code by
`analysis/codon_reach.py` in this unit). Of the eight possible charge flips, exactly one — glutamate to
lysine, E→K — is reachable; the other seven need an adenine editor or codon-level saturation. Proline is
**never introduced**, in 0 of 19,578 missense rows, and the reason is mechanical rather than statistical:
every proline codon is CCN, and a C→T editor cannot *create* a cytosine (D-306). A hypothesis whose
initiating change is not in the 26 is not merely hard to test here. It is **permanently unfalsifiable in
this box**, and admitting it would manufacture work that can never close.

---

## The five criteria

Each criterion is a function a script can apply, returning pass or fail with a reason string. The
reference implementation is specified in the worker spec at the end of this file; the curated lookup
tables it needs are listed with each criterion.

### C1 — A molecule at every step

**Rule.** The hypothesis is an ordered list of at least two steps. Each step has a `from_molecule`, a
`to_molecule` and a `relation`. Every molecule resolves to an identifier in a controlled namespace:
an HGNC approved gene symbol, a UniProt accession, a ChEBI identifier (the chemical-entities ontology,
for small molecules such as cytochrome c's haem or a lipid peroxide), or a Reactome stable identifier
for a named complex. Every relation comes from a closed vocabulary.

**Pass/fail test, scriptable.**
1. `len(steps) >= 2`.
2. For every step, `from_molecule` and `to_molecule` each match one of:
   `^[A-Z0-9orf-]{1,12}$` present in `T3-Q6-hgnc_protein_coding.csv`; or `^[OPQ][0-9][A-Z0-9]{3}[0-9](-[0-9]+)?$`
   (UniProt); or `^CHEBI:[0-9]+$`; or `^R-HSA-[0-9]+$`.
3. For every step, `relation ∈ {binds, releases, cleaves, phosphorylates, ubiquitinates, oligomerises,
   translocates, transcribes, degrades, permeabilises, sequesters, activates_by_proteolysis}`.
4. No molecule field contains a token from the **banned-placeholder list**:
   `pathway, signalling, signaling, stress, damage, dysfunction, apoptosis, death, cell, response,
   complex, machinery, axis, cascade, programme, program`.

Criterion 4 is the one that does the work. "Misfolded protein → cellular stress → apoptosis" passes a
reader's eye and names no molecule at two of its three nodes. **Note what this test does not cover:**
it checks that each node is *a* molecule, not that the arrow between two real molecules is true. A step
can name two real proteins and assert a relation nobody has observed. C1 is a grammar check, not a
truth check; the truth check is the per-arrow source and read method that Q3's route bank requires.

### C2 — At least one step measurable in this box, or purchasable from its menu

**Rule.** At least one step of the hypothesis maps onto one of the seven menu items above, for an entity
the box actually holds data for.

**Pass/fail test, scriptable.** Look the step's gene up in `T3-Q6-menu_coverage.csv`, whose rows are
(gene, evidence_type, available, n_rows, source). PASS iff at least one step yields a row with
`available == True`. In practice this resolves to:
- `be_screen`, `be_guide`, `edit_efficiency`, `dms_region`: the gene must be one of the **47 panel
  genes** in `C:\Temp\ffff\curated\per_gene_summary.csv`. The box holds no base-editing row for any
  other gene, so the purchase would be refused.
- `assay:abundance`, `assay:activity`, `assay:binding:<PARTNER>`: the gene must be one of the **9 genes
  with a held multiplexed-assay score set** (`assays/catalogue.json`, `genes_with_score_set`, retrieved
  2026-12-01: BRCA1, BRCA2, ELOF1, ERBB2, HNRNPU, HRAS, KRAS, NF2, YAP1 — of which NF2 has no usable
  rows). For `assay:binding`, the named partner must be one the held score set actually contains, not
  any partner the hypothesis would like.

**What this does not cover.** A gene passing C2 means *a* step is purchasable, not that the purchase
answers the hypothesis's own question. Buying BAX's LFC tells you whether damaging BAX changed the
population; it does not tell you whether BAX oligomerised.

### C3 — A named cell line whose switch permits the route

**Rule.** The hypothesis names at least one of HAP1, MELJUSO, OVCAR8, HA1E and A375, and that line's
measured-or-cited switch permits the route's class.

**Pass/fail test, scriptable.** Join to `data/cell_line_switch.csv` (Q2's deliverable) on `cell_line`:
- route class `intrinsic` or any route whose terminal step is BAX/BAK pore formation → column
  `bax_bak_route_permitted` must read `yes`;
- route class `p53_dependent` → column `p53_route_permitted` must read `yes`;
- `unknown` is **not** a pass. A line where the switch is unestablished cannot license a hypothesis.

As Q2 stands, `bax_bak_route_permitted` is `yes` for all five lines, and `p53_route_permitted` is `yes`
for A375 only, `unknown` for MELJUSO, and `no` for HAP1, OVCAR8 and HA1E (HA1E provisionally, on the
SV40 large T antigen integration). **What this does not cover, and it matters:** Q2's own conclusion is
that our screen cannot resolve a per-line difference at all once each line's own dynamic range is
divided out — the between-line stop-gain ratios all overlap — so this switch rests on **cited** DepMap
CRISPR-knockout gene-effect values, not on our own measurement. A hypothesis passing C3 is licensed by a
citation, and the charter requires that the pass be labelled `cited` wherever `switch_rests_on` says so.

### C4 — An observable that distinguishes the route from the look-alikes, and it must be purchasable

**Rule.** The hypothesis names an observable whose value differs between this route and **each** of the
three look-alikes — senescence, differentiation, and simply dividing more slowly — and that observable
maps to one of the seven menu items.

**Pass/fail test, scriptable.** The hypothesis's `distinguishing_observable` field must match a row of
`T3-Q6-observable_matrix.csv` with `separates_senescence == True` and `separates_differentiation ==
True` and `separates_slower_division == True` and `purchasable_in_proto5 == True`.

This is the criterion the charter expects almost nothing to survive, and the expectation is written down
*before* the run so that the result cannot be presented as a surprise. The reason is mechanical: six of
the seven menu items are either barcode-share readouts (`be_screen`, `be_guide`, `dms_region` when the
underlying assay is a growth selection) or protein-level readouts of the damaged protein itself
(`assay:abundance`, `assay:activity`, `assay:binding`), and the seventh (`edit_efficiency`) reports
whether the edit happened. **None of the seven reports anything downstream of the damaged protein.**
Cytochrome c release, caspase-3 cleavage, phosphatidylserine on the outer face of the plasma membrane,
a senescence-associated beta-galactosidase stain, a transcriptome — none is on the menu. So the honest
answer for nearly every generated route is that the box cannot tell its outcome from a cell that simply
divides more slowly, and C4 is where that is recorded rather than glossed.

**What C4 does not cover.** It is a statement about *this* box's menu on this date. Adding one menu item
— the transcriptome of the perturbed cells, which is what Q5's Perturb-seq survey went looking for —
would flip C4 for a large class of routes at once. C4 is therefore a measure of the instrument, not of
biology, and the funnel must say so in the same sentence as the count.

### C5 — A substitution our editors can actually make, and that we actually measured

**Rule.** The hypothesis's initiating change is a specific (gene, position, reference amino acid,
substituted amino acid), its reference→substituted pair is one of the 26 cytosine-editor-reachable
ordered substitutions, and our own instrument model calls at least one (line, change) row `measured`.

**Pass/fail test, scriptable.**
1. `(ref_aa, alt_aa)` ∈ `T3-Q6-reachable_substitutions.csv` (26 rows, computed from the standard
   genetic code; **computed, not observed**).
2. A row exists in `data/scorability.csv` (Q1's deliverable) for that (gene, position, ref_aa, alt_aa)
   with `verdict == measured` in at least one line that passed C3.

Step 2 is the one that does the real work, and it is stricter than chemistry. Chemistry says E→K is
reachable; the scorability table says whether a guide in this library actually makes that change at that
position without a bystander edit confounding it. A hypothesis that clears step 1 and fails step 2 is
testable in principle and untestable with the library we have.

**What C5 does not cover.** `verdict == measured` rests on `n_edits`, which counts **predicted** edits.
No editing-efficiency readout exists in the underlying screen (D-051), so `measured` means
*attributable to one annotated change*, never *observed to have occurred*.

---

## The decision rule, in one sentence

A generated hypothesis is **admitted** only if C1 ∧ C2 ∧ C3 ∧ C4 ∧ C5. Anything failing one criterion is
recorded with the criterion it failed and the reason string, and stays in
`data/generated_routes.csv` — the rejects are the funnel, and deleting them would destroy the only
evidence that the funnel is honest.

## The three things the funnel report must contain, or it does not count

1. **Every stage's denominator**, not just its numerator.
2. **The comparison against independence.** Multiply the five marginal pass rates by the candidate count
   and print the expected survivor count beside the observed one. If the observed count is close to the
   expected, the funnel has found arithmetic and must say so (D-036).
3. **The measured dependence between the gates**, as a pairwise phi coefficient matrix over the
   candidate space. Independence is the wrong null when two gates share an input — panel membership (C2)
   and a measured reachable substitution (C5) both derive from the same guide library, so they cannot
   be independent, and the arithmetic above is an upper bound on how surprising a small survivor count
   should be. Two gates built from one library are one gate wearing two hats, which is D-034's rule
   about agreeing estimates applied to filters instead of to measurements.

## The kill criterion, stated in advance

If only a handful of hypotheses survive, **that is the result**: exhaustive generation over the proteome
yields almost nothing testable in this box, and the funnel shows at which criterion it stops and why.
That statement, with its denominators, is worth more than a thousand rows nothing can check. It is also
falsifiable and actionable in a way a row count is not: it names the single menu item whose absence
causes the collapse.
