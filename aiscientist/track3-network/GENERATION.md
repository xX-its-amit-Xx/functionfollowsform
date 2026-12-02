# GENERATION: the scoped run, and the funnel that explains it

Track 3 queen Q6, part B, 2026-12-02. The charter in `HYPOTHESIS-CHARTER.md` was committed **first**,
in commit `ec74898`, before any of the work below was run. Nothing in the charter was changed
afterwards; the git history of the two files is the proof.

**The headline, stated before the detail, because the detail is long.** Of 19,413 human protein-coding
genes, **0 carry a route to apoptosis that this box can test to the charter's standard.** The funnel does
not collapse where anyone would expect. It does not collapse on chemistry (our editors can make a
suitable change in every gene that got that far), and it does not collapse on the cell lines (every route
class we generated is permitted in at least one of our five lines). It collapses at **one** criterion:
**the box cannot buy a single observable that separates "the cell died by this route" from "the cell
divided more slowly"** — 0 of 17 candidate observables pass, and the reason is a property of the
seven-item experiment menu, not of biology. Add one menu item, the transcriptome of the perturbed cells,
and a whole class of hypotheses becomes admissible at once.

---

## Words spelled out, because this document is read alone

- **Missense change**: one amino acid in a protein is swapped for a different one. **Stop-gain** (also
  nonsense): a stop signal appears mid-protein, so it is cut short. **Silent**: the DNA letter changes
  and the amino acid does not.
- **Log fold change, LFC**: how much the population carrying one edit grew or shrank over the screen, on
  a doubling (log base 2) scale. −1 means roughly half as many cells as the controls.
- **Cytosine base editor, CBE**: the Cas9 protein (the DNA-finding part of CRISPR, clustered regularly
  interspaced short palindromic repeats), disabled so it does not cut both strands, fused to a
  **cytidine deaminase** — an enzyme that strips the amine group (−NH₂) from carbon 4 of cytosine's ring
  and leaves uracil. The next round of DNA copying reads that uracil as thymine, so a C·G base pair
  becomes T·A. **BE3** and **BE4** are two such editors; both of ours use rat APOBEC1. Our screens have
  no adenine editor, so the only chemistry available is C→T (G→A read on the other strand).
- **Editing window**: when the guide RNA (ribonucleic acid) pairs with one DNA strand, the other strand
  is pushed out as a single-stranded bubble roughly five bases wide. The deaminase works on that bubble.
  **Every cytosine inside it is a substrate**, which is why two neighbouring cytosines are often
  converted together — see the correction below.
- **HGNC**: the HUGO Gene Nomenclature Committee, which assigns official human gene symbols.
- **Reactome**: a curated, peer-reviewed database of human biological reactions. Data licensed **CC0**
  (Creative Commons Public Domain Dedication — copy, modify, redistribute, even commercially, no
  permission needed). Read FULL from `https://reactome.org/license` section 1(c) on 2026-12-02.
- **Intrinsic apoptosis**: **BAX** and **BAK** (gene `BAK1`) punch holes in the outer mitochondrial
  membrane; **cytochrome c** (gene `CYCS`) leaks out; it binds **APAF1** to form the wheel-shaped
  **apoptosome**; that activates **caspase-9** (`CASP9`), a protein-cutting enzyme, which activates
  **caspase-3** (`CASP3`), which dismantles the cell. **BCL-xL** (`BCL2L1`), **MCL1** and **BCL-w**
  (`BCL2L2`) are brakes holding BAX and BAK shut; **NOXA** (`PMAIP1`) is a lever that pulls a brake off.
- **Extrinsic apoptosis**: **TRAIL** (`TNFSF10`) or FASLG binds a death receptor (**FAS** or a TRAIL
  receptor); the receptor's tail recruits **FADD**; **caspase-8** (`CASP8`) activates there.
- **Necroptosis**: `RIPK1` and `RIPK3` build a fibril, RIPK3 phosphorylates **MLKL**, MLKL oligomerises
  and binds membrane lipids, and the plasma membrane ruptures.
- **Pyroptosis**: **caspase-1** (`CASP1`) cleaves **gasdermin D** (`GSDMD`), whose freed N-terminal half
  forms a pore in the plasma membrane.
- **phi coefficient**: the correlation between two yes/no variables, from −1 to +1. 0 means independent.
- **MCC, Matthews correlation coefficient**: a yes/no prediction score using all four cells of the
  confusion matrix, so a constant answer scores near zero. Not used in this document, because nothing
  here is a predictor — but named because the project's other numbers are in those units.

---

## The candidate space, and its licence

Not 20,000 free-text guesses. A defined space, built from one public resource, with its licence
recorded.

**The space**: every protein that Reactome curates as a participant in a reaction under
**Programmed Cell Death** (`R-HSA-5357801`). Retrieved 2026-12-02 from the Reactome ContentService
(`/data/eventsHierarchy/9606`, `/data/participants/<stId>`, `/data/query/enhanced/<stId>`), **read FULL
by script** — the JSON records were parsed in full, not skimmed.

| what | count | measure |
|---|---|---|
| events under Programmed Cell Death | 237 nodes | 41 sub-pathways, 161 reactions, 32 black-box events, 2 polymerisations |
| distinct reactions (leaves) | 194 | each one's participants fetched individually, so gene→reaction is exact by UniProt accession, not a string match on a display name |
| distinct UniProt-referenced gene symbols | **202** | `displayName` of each `refEntities` entry whose `stId` begins `uniprot:` |
| of those, matching an HGNC approved protein-coding symbol | **198** | the 4 that do not are viral: `MC159L`, `NS`, `ORF71`, `RIR1` — Reactome curates viral apoptosis inhibitors, which are not human genes and so cannot be candidates here |
| route classes | 6 | extrinsic 28 genes, intrinsic 55, apoptotic execution 52, regulation of apoptosis 40, RIPK1-mediated necroptosis 34, pyroptosis 27 |

**What this candidate space does not cover, and it matters more than the counts.** Reactome's
*Programmed Cell Death* branch contains **no ferroptosis and no autophagic death** — they are curated
elsewhere or not at all. And two of the five canonical BCL-2-family brakes, **MCL1 and BCL2L2, are not
participants in any reaction under Programmed Cell Death**. This is not a slip in my parsing: I tested it
a second way, by querying Reactome's own search endpoint, which returns `MCL1` as a protein
(`R-HSA-5661490`) whose reactions are all under STAT3-driven gene expression, not under cell death. So
the zero is a property of **Reactome's curation boundary**, not of biology — MCL1 is beyond dispute a
BCL-2-family brake in the primary literature. Track 3's king listed eight apoptosis genes in the 47-gene
panel by annotation and recall (BAX, BAK1, BCL2L1, BCL2L2, MCL1, PMAIP1, FAS, TNFSF10); Reactome's
curated reactions give a **different** eight (BAX, BAK1, BCL2L1, FAS, PMAIP1, TNFSF10, plus **KPNB1** and
**PSMA6**, which the king's list omitted). The two lists agree on six and disagree on two each way. Any
funnel built on one resource inherits that resource's boundary, and a count from it is a statement about
the resource as much as about the proteome.

---

## The funnel, with denominators

Gate order is the brief's order. Counts are **genes**, de-duplicated across route classes, so a gene in
two routes is counted once. `scripts` column names the table a reader can re-check.

| stage | criterion | genes surviving | denominator | pass rate | re-checkable in |
|---|---|---|---|---|---|
| S0 | protein-coding genes considered | **19,413** | 19,413 | 100% | `T3-Q6-hgnc_protein_coding.csv` |
| S1 | **C1** a curated route with a molecule named at every step and every relation sourced | **186** | 19,413 | **0.96%** | `T3-Q6-candidate_space.csv` |
| S1b | **C1-strict** and no arrow resting on a reaction Reactome itself marks `omitted` | 119 | 186 | 64.0% | `T3-Q6-generated_routes.csv` |
| S2 | **C2** at least one step purchasable from the proto5 menu | **8** | 186 | **4.30%** | `T3-Q6-menu_coverage.csv` |
| S3 | **C5** a cytosine-editor-reachable substitution our own table calls `measured` | **8** | 8 | **100%** | `T3-Q6-reachable_substitutions.csv` |
| S4 | **C3** a cell line whose switch permits the route | **8** | 8 | **100%** | `data/cell_line_switch.csv` |
| S5 | **C4** an observable that distinguishes the route from the look-alikes AND is purchasable | **0** | 8 | **0.00%** | `T3-Q6-observable_matrix.csv` |

At hypothesis level rather than gene level: **233 hypotheses generated** (one per gene × route class),
206 pass C1, 128 pass C1-strict, **8 reach C4**, **0 admitted**. First criterion failed: **C1 for 27, C2
for 198, C4 for 8**. The 27 C1 failures are the honest part of the grammar check: 4 are the viral entries
and 23 are hypotheses whose entry arrow had no verb that could be sourced from Reactome's own `category`
field or reaction name, so the relation came back `relation_unmapped` and the hypothesis was rejected
rather than given a plausible-sounding verb.

The eight genes that reach the last gate, each with the most depleted reachable measured change the
instrument actually has for it:

| gene | route class | entry reaction (Reactome) | change | mean LFC | lines permitted | C1 / C1-strict |
|---|---|---|---|---|---|---|
| BAK1 | intrinsic | Oligomerization of BAK at the mitochondrial membrane | R207K | −1.486 | all five | pass / pass |
| BAX | intrinsic | Translocation of activated BAX to the mitochondria | M20I | −1.286 | all five | pass / pass |
| BCL2L1 | intrinsic | BH3 only proteins associate with and inactivate anti-apoptotic BCL-XL | G227S | −1.257 | all five | pass / pass |
| FAS | necroptosis | FLIP(S) and procaspase-8 form heterodimer | R38K | −1.349 | all five | pass / pass |
| FAS | extrinsic | Caspase-8 processing in the DISC | R38K | −1.349 | all five | **fails C1 outright** — `category=omitted` and no verb sourceable, so the relation came back `relation_unmapped` |
| KPNB1 | execution | Association of DFF with alpha:beta importin | E290K | **−4.230** | all five | pass / pass |
| PMAIP1 | intrinsic (p53-dependent) | TP53 stimulates PMAIP1 (NOXA) expression | S47F | −1.328 | **A375 only** | pass / **fail** (`R-HSA-140214` is `omitted`) |
| PSMA6 | regulation | Proteasome mediated degradation of PAK-2p34 | G8N | −1.705 | all five | pass / **fail** (`R-HSA-211715` is `omitted`) |
| TNFSF10 | necroptosis | FLIP(S) and procaspase-8 form heterodimer | S241F | −1.524 | all five | pass / pass |
| TNFSF10 | extrinsic | Caspase-8 processing in the DISC | S241F | −1.524 | all five | **fails C1 outright** — same reaction, same reason |

Two details a careful reader should not have to reconstruct. **BAX and BAK1 have no separate entry
arrow**: they *are* the first molecule of the intrinsic chain, so their hypothesis is the chain itself and
nothing was mechanically appended. And `entry_relation_provenance` in the CSV records, per row, whether the
entry arrow's relation came from Reactome's own `category` field (`binding`, `dissociation`), from a
keyword in the reaction's name, or from nothing — the last case fails C1 on purpose, which is what
removed `FAS|extrinsic` and `TNFSF10|extrinsic`. The generator is not allowed to invent a verb.

---

## Compare the final count against what independence predicts — because that is how D-036 went wrong

This is the check the charter demanded in advance, and it is worth reading in full, because it comes out
the **opposite** way to the case that taught this project the lesson. In D-036, five per-gene gates were
intersected over 47 genes, two survived, and the near-empty intersection was read as a biological
finding; the measured mean pairwise phi was −0.041, the gates were effectively independent, and the
observed 2 against an expected 1.47 meant the intersection was **arithmetic**.

Here, over the 202-gene candidate space:

| gate | marginal pass count | marginal rate |
|---|---|---|
| C1 (steps named and relations sourced) | 186 / 202 | 92.1% |
| C2 (a purchasable step) | 8 / 202 | 4.0% |
| C5 (reachable measured substitution) | 8 / 202 | 4.0% |
| C3 (a permitting cell line) | 202 / 202 | 100% |
| C4 (distinguishing purchasable observable) | **0 / 202** | **0%** |

**The five-gate product is degenerate and tells you nothing.** One factor is exactly zero, so the
product is zero whatever the other four are. Reporting "expected 0.0000, observed 0" as a confirmation
would be a sleight of hand: a product with a zero factor cannot distinguish "five filters happened to
miss each other" from "one filter is a brick wall". So the comparison has to be done where it carries
information — at **S4**, the last stage where anything survives, over the four non-degenerate gates:

- Expected under independence: (186/202)(8/202)(8/202)(202/202) × 202 = **0.292 genes**.
- Observed: **8 genes**.
- Ratio: **27.4× more than independence predicts.**

That excess is not luck, and the measured phi matrix says exactly where it comes from:

| pair | phi |
|---|---|
| C2, C5 | **+1.000** |
| C1, C2 | +0.060 |
| C1, C5 | +0.060 |
| any pair involving C3 or C4 | undefined — the gate is constant (100% or 0%), so no correlation exists to measure |

**phi(C2, C5) = +1.000 means C2 and C5 are not two gates. They are one gate wearing two hats.** C2 asks
whether the box holds data for the gene, and the box's base-editing data is the 47-gene panel of the
guide library; C5 asks whether that library made a reachable change at a residue of that gene. Both
questions are answered by the same library, so a gene passes both or neither — and in this candidate
space there is no exception, hence +1.000 exactly. Collapse them into one gate and the arithmetic lands
where it should: expected 7.37, observed 8, ratio **1.09×**.

So the honest statement is three-part, and all three parts are needed:

1. **The eight-gene survival at S4 is not surprising**; it is what the arithmetic predicts once you stop
   double-counting the guide library. 27.4× becomes 1.09× when the duplicate gate is removed. This is
   D-034's rule — two agreeing estimates built the same way are one estimate — applied to **filters**
   instead of to measurements, and it is the first time this project has needed it in that form.
2. **The final zero is NOT arithmetic.** It is a single gate at exactly 0%, which is a different kind of
   object from five narrow gates missing each other. A product of probabilities gets you a small number;
   a brick wall gets you zero, and names itself.
3. **C3 at 100% and C4 at 0% are both non-informative as filters** and must not be reported as findings.
   A criterion that fires on everything, and a criterion that fires on nothing, each tell you about the
   criterion. C3 passes universally because at least one of our five lines permits every route class we
   generated — not because the lines were checked and found permissive in an interesting way.

---

## Where it actually collapses: the observable, and the one near-miss

Seventeen observables were curated (`T3-Q6-observable_matrix.csv`), each with the physical quantity it
measures, whether it separates the route from senescence, from differentiation and from merely dividing
more slowly, and whether proto5 can sell it.

**Seven are purchasable and separate nothing.** `be_screen` and `be_guide` return barcode share: the
relative abundance of one DNA barcode, start versus end. A cell that died, a cell that arrested, a cell
that senesced, a cell that differentiated and a cell dividing at 90% of control rate all lose barcode
share, so the quantity is blind to the difference by construction. `assay:abundance`, `assay:activity`,
`assay:binding:<PARTNER>` and `dms_region` are readouts of the **damaged protein itself**: they tell you
the lesion, which is upstream of the fate, and say nothing about which fate followed.

**Nine separate the fates and are not purchasable.** Cytochrome c in the cytosol; cleaved caspase-3;
annexin V bound to phosphatidylserine on the outer face of the plasma membrane; BH3-profiling
depolarisation; senescence-associated beta-galactosidase; lactate dehydrogenase released into the
medium; interleukin-1 beta released into the medium; DNA-content distribution by flow cytometry; and the
transcriptome of the perturbed cells. Every one of them reads the **cell's state after the lesion**, and
the menu's only readouts are the lesion itself (abundance, activity, binding of the damaged protein) and
the population's barcode share, which is the one quantity all five fates share. **No menu item reads the
cell's state between the lesion and the barcode count.** That single sentence is the mechanism of the
collapse.

**The one near-miss, and why it still fails.** There is a purchasable comparison that looks as though it
should work: buy `be_screen` for the same change in **two cell lines whose Q2 switch differs**. A route
that needs functional p53 should kill in A375, where p53 is functionally competent, and not in HAP1,
OVCAR8 or HA1E, where it is not. That contrast is real, it costs two menu purchases, and 13 generated
hypotheses have it available (`PMAIP1`, `TP53`, `TP63`, `TP73`, `BBC3`/PUMA, `E2F1`, `TFDP1`, `TFDP2`,
`PPP1R13B`, `TP53BP2`, `GSDME` — of which **only PMAIP1 also passes C2**). It fails C4 anyway, and the
reason is worth stating precisely because it is the kind of thing a confident write-up would miss:
**p53 drives arrest and senescence as well as death.** p53 raises p21 and the cell stops dividing; p53
also drives senescence. So a change that kills in A375 and is tolerated in HAP1 is evidence that the
effect **requires p53**, not evidence that the cell **died**. The contrast discriminates the switch, not
the fate, so it separates none of the three look-alikes and C4 rejects it. It is recorded in
`generated_routes.csv` as `C4_weak_switch_contrast_available`, with that limit attached, because it is
the best the box can currently do and someone will otherwise reinvent it and believe it.

---

## A correction this run produced, which the project should take up

The run's own consistency check found a number in the project's established facts that is slightly
wrong, and the mechanism is instructive.

**The claim**: our cytosine editors reach **26 of 380** ordered amino-acid substitutions (D-015
addendum, repeated in `HIERARCHY.md`, the Track 3 king's plan and this task's brief).

**The check**: the 26 was computed by allowing **one** nucleotide change per codon. I re-derived it from
the standard genetic code and got 26, matching exactly. Then I asked what the screen actually contains:
13,856 measured missense rows in `data/scorability.csv`, carrying **28 distinct (reference → substituted)
pairs** — of which **three are outside the 26**: **P→F (635 rows), G→K (605 rows), G→N (210 rows)**,
1,450 rows in all, **10.5%**. And 1,025 of those 1,450 rows are annotated as a **single** edit.

**The mechanism.** A cytosine base editor's deaminase does not act on one chosen cytosine; it acts on the
single-stranded bubble, and **every cytosine in that five-base window is a substrate**. Two adjacent
cytosines are therefore converted together — the classic tandem CC→TT. Proline's codon is CCN, so
CCN→TTN is P→F in one editing event. On the other strand, GGA and GGG read as TCC and CCC, so a tandem
conversion makes GGA→AAA (glycine→lysine) and GGT/GGC→AAT/AAC (glycine→asparagine). All three
"impossible" substitutions are one tandem event each.

**The corrected number**: allowing an adjacent run of one to three same-strand targets inside a codon,
the cytosine-editor reach is **29 of 380 (7.6%)**, not 26 (6.8%). Allowing non-adjacent targets in the
same window adds nothing further. The three added are exactly the three observed, and the agreement is a
real check rather than a circular one, because the two estimates do not share an input: one is a
computation over the genetic code, the other is the screen's own annotation of what it made. Of the
corrected 29, **28 are observed and one — A→V — never occurs in the screen**, which is a measure
property worth stating: a reachable substitution can still be absent because no guide in this library
targets a position where it would arise.

**Nothing that rested on the 26 changes direction.** Still exactly **one** charge flip, E→K; still
**zero** substitutions that *introduce* proline, and the reason is unchanged and mechanical — every
proline codon is CCN, and a C→T editor cannot *create* a cytosine. The 26→29 correction widens the
testable space by three substitutions and leaves every conclusion built on it standing. It is logged
here rather than quietly fixed, because a number repeated in four documents should be corrected in the
open. Table: `T3-Q6-reachable_substitutions.csv`, with all three measures side by side so any funnel can
be re-run under either.

---

## The kill criterion, which has fired

The charter said in advance: *if only a handful survive, that is the result.* Zero survive. The statement
the brief asked for, with its funnel:

> **Exhaustive hypothesis generation over the proteome yields nothing testable in this box.** Of 19,413
> protein-coding genes, 186 (0.96%) have a curated route with a molecule named at every step; 8 of those
> 186 (4.3%) have any step this box can measure or sell, and the number is 8 because the box's data *is*
> a 47-gene guide library and only 8 of those 47 genes are Reactome cell-death participants; all 8 clear
> both the chemistry gate and the cell-line gate; and **0 of 8 have an observable that separates their
> route from a cell that merely divides more slowly, because 0 of the 7 menu items reads the cell's state
> between the lesion and the barcode count.**

Two things follow for the project, and they are the deliverable's actual value.

**First, the bottleneck is one purchasable measurement, named.** Not more genes, not better generation,
not a bigger pathway database. Adding **one** menu item — the transcriptome of the perturbed cells, which
is exactly what Q5's Perturb-seq survey went looking for — would move C4's pass rate from 0% to
something non-zero for every route with a distinct transcriptional signature, and would turn the same
eight genes from untestable into testable without a single new hypothesis being generated. That is a
concrete, costed next step rather than a complaint.

**Second, a bank of eight curated real routes beats this run, and the funnel says why.** The eight genes
above already have their routes curated in Reactome, with reaction identifiers, and the instrument
already holds a reachable measured change for each. Q3's route bank is the right deliverable and this run
is the evidence for that ordering: generation added 225 hypotheses that no part of this box can touch, and
the 8 it did reach were the 8 anyone would have reached by intersecting the panel with a cell-death gene
list on the first morning.

---

## Files

| file | what it is |
|---|---|
| `HYPOTHESIS-CHARTER.md` | part A, committed first (commit `ec74898`) |
| `data/generated_routes.csv` | 233 hypotheses, every criterion's pass/fail and reason string, rejects kept |
| `aiscientist/track1-firstprinciples/T3-Q6-candidate_space.csv` | the 202 Reactome cell-death genes, route classes, licence |
| `aiscientist/track1-firstprinciples/T3-Q6-hgnc_protein_coding.csv` | the 19,413-gene denominator |
| `aiscientist/track1-firstprinciples/T3-Q6-reachable_substitutions.csv` | the 26 / 29 / observed-28 substitution reach, three measures |
| `aiscientist/track1-firstprinciples/T3-Q6-menu_coverage.csv` | gene × evidence type availability, 47 panel + 9 assay genes |
| `aiscientist/track1-firstprinciples/T3-Q6-observable_matrix.csv` | 17 observables × what each separates × purchasability |
| `aiscientist/track1-firstprinciples/T3-Q6-funnel.csv`, `.json` | the funnel, the independence arithmetic, the phi matrix |
| `aiscientist/track1-firstprinciples/T3-Q6-SOURCES.md` | every column's origin and read method, and what the data cannot support |
| `aiscientist/track1-firstprinciples/T3-Q6-SPEC.md` | the worker specification |
