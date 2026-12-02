# Track 3 king's plan: the instrument and the route to death

King of Track 3, 2026-12-02. Track 3 owns two things no other track can phrase: **did we actually
measure this change**, and **by what named molecular steps does this particular cell die**. This file
sets six queen questions, each ending in a file rather than an essay, and the three skills the track
will deliver.

## How the sources behind this file were read

- `aiscientist/HIERARCHY.md` FULL, `aiscientist/AGENDA.md` FULL, `aiscientist/BACKLOG.md` FULL,
  `aiscientist/LOOP.md` FULL.
- `DECISIONS.md` PART — entries D-013, D-014, D-015 and its addendum, D-016, D-017, D-018, D-020,
  D-023, D-030, D-036, D-038, D-040, D-043, D-044, D-045, D-046, D-047, D-048, D-049, D-050, D-051,
  D-052, D-053, D-204, D-213, D-300, D-305, D-306. Not the other 66.
- `features/residue_annotation.csv` header FULL, first 4 data rows FULL; `features/residue_features.csv`
  header FULL; `features/interface_residues.csv` FULL by script (3,552 rows counted, not read by eye).
- `C:\Temp\ffff\curated\guide_lfc.csv` FULL by script (230,156 rows counted, not read by eye);
  `C:\Temp\ffff\curated\per_gene_summary.csv` gene column FULL.
- `C:\Temp\ffff\zenodo4\4_HannaClinVarGenes2021.zip` — file listing FULL, and the header plus first
  three rows of `BRCA1_be3_panlethal_HAP1_neg_control.tsv` FULL.
- `C:\Temp\ffff\zen5\README.md` PART (the file table and the screen table).
- `research/u1-base-editing.json` PART (the depth-1 and depth-2 summaries and the source list). Note
  from that file: **Hanna 2021 was read at ABSTRACT level only** in this project so far. No claim in
  this plan rests on its contents.
- No external record was opened in this unit. Five numbers in this file are **my own computation from
  local files, run in this unit**, and each is marked `[computed here]` with its measure.

## Words used here, plain first

Every abbreviation is spelled out, including ones a reader may already know, because a document is read
alone.

- A **missense change** swaps one amino acid for another; a **stop-gain** (also called nonsense) cuts
  the protein short; a **silent** change alters the DNA but leaves the amino acid the same.
- **Log fold change (LFC)** is how much a cell population carrying one change shrank or grew across the
  screen, on a doubling scale. Minus one means roughly half as many cells as the controls.
- **Matthews correlation coefficient (MCC)** scores a yes/no prediction using all four cells of the
  confusion matrix — true positives, true negatives, false positives, false negatives — so it sits near
  zero for any constant answer. Plain accuracy does not: calling nothing fatal scores about 0.80 here,
  which is why this project never quotes accuracy (`features/baseline_results.md` via D-017).
- A **guide RNA** (short for guide ribonucleic acid, also written sgRNA for single guide RNA) is a short
  RNA that pairs with one strand of DNA and so tells the editor protein where to act.
- A **cytosine base editor (CBE)** is a DNA-binding protein (Cas9, disabled so it does not cut both
  strands) fused to a **cytidine deaminase**, an enzyme that strips the amine group (-NH2) off carbon 4
  of cytosine's ring and leaves uracil. The replication machinery then reads that uracil as thymine, so
  a C-G base pair becomes a T-A base pair. **BE3** and **BE4** are two such editors; both use rat
  APOBEC1 as the deaminase. Our screens use only cytosine editors, so the chemistry available to us is
  C-to-T (read as G-to-A on the other strand) and nothing else (D-015 addendum).
- The **protospacer adjacent motif (PAM)** is the short DNA sequence Cas9 must find next to its target
  before it will bind. Position inside the **editing window** is measured relative to it.
- A **bystander edit** is a second cytosine in the same window that the deaminase also converts, so one
  guide makes more than one change and the measured LFC cannot be attributed to one of them alone.
- **Relative solvent accessibility (RSA)** is the fraction of a residue's surface still touching water
  once the protein is folded; below about 0.25 we call it buried.
- **pLDDT** is AlphaFold's own per-residue confidence in a **predicted** structure, 0 to 100.
- **Intrinsic apoptosis** is the cell's internal suicide route: BAX and BAK, two pore-forming proteins,
  punch holes in the outer membrane of the mitochondrion, cytochrome c leaks out, and a protein complex
  called the apoptosome activates the protein-cutting enzymes (caspases) that dismantle the cell.
  **BCL-xL** (the protein the gene `BCL2L1` encodes), **MCL1** and **BCL-w** (`BCL2L2`) are brakes that
  hold BAX and BAK shut. **NOXA** (`PMAIP1`) is one of the levers that releases them.
- A cell is **primed** for apoptosis when BAX and BAK are already poised and only a brake is holding
  them. Remove the brake and the cell dies. An unprimed cell survives losing the brake.

---

## Depth one: the plan in one line

Track 3's score-moving deliverable is not a better prediction but an honest statement of **which rows
the instrument actually measured**; its discovery deliverable is a bank of named routes to death whose
switch is **the cell line's own measured dependence on the apoptosis brakes**, read from our own screen
rather than recalled from memory.

## Depth two: the plan in a paragraph

Two facts settle what this track should build. First, the thing the agenda assumed we could compute —
an editing-propensity model from the guide sequence — **cannot be built from the data we hold**, because
no local copy of the screen contains a guide sequence at all `[computed here, F1]`. What *is* computable
today is the other half of the measurement problem: 28.4% of mutation-bearing guide rows carry more than
one predicted edit `[computed here, F5]`, so their LFC is not attributable to the annotated change; and
10,716 silent guide rows give a per-gene, per-cell-line noise floor that is matched for library,
delivery and guide composition `[computed here, F5]`. Second, the panel we are scored on **is itself the
apoptosis machinery**: of its 47 genes, eight (BAX, BAK1, BCL2L1, BCL2L2, MCL1, PMAIP1, FAS, TNFSF10)
are intrinsic or extrinsic apoptosis components `[computed here, F2]`, and their per-cell-line LFC gives
a measured priming switch — BCL2L1 damage depletes HAP1 at mean LFC -0.260 and OVCAR8 at -0.302 but
A375 at +0.013 `[computed here, F3]`. Meanwhile the obvious propagation plan is nearly dead on arrival:
residue-resolved experimentally observed interfaces cover 406 of 3,552 measured positions panel-wide,
and only 30 of 528 on the test box's three targets `[computed here, F4]`. So the six queens below are
ordered by what the data can actually carry, not by what sounds most like network biology.

---

## What I measured myself in this unit, with the measure stated

These five facts are new to the project. Each is my own computation from the local files named above,
run in this unit, and each is **computed, not observed**.

**F1. No local copy of the screen contains a guide sequence. The agenda's first deliverable is not
buildable as written.**
Measure: the only guide-level table we hold is `C:\Temp\ffff\curated\guide_lfc.csv`, 230,156 rows, whose
columns are `gene, guide_id, screen, editor, library, cell_line, category, mutation_list,
first_edit_pos, first_edit_ref, first_edit_alt, n_edits, LFC`. `guide_id` takes the values 0, 1, 2, …
within each gene — an integer index, not a nucleotide sequence. Upstream, the per-screen files inside
`4_HannaClinVarGenes2021.zip` carry six columns only: `ID, Gene, Mutation_list, Mutation_type,
Mutation_Category, sgRNA_score` (header read FULL from `BRCA1_be3_panlethal_HAP1_neg_control.tsv`,
914 rows).
Consequence, stated plainly: of the agenda's three candidate editing-propensity inputs, **two are not
computable from local data** — the target cytosine's position inside the editing window relative to the
PAM, and the guide's expression-related properties, both of which need the guide sequence. The third,
the nucleotide immediately 5' of the target cytosine, **is** computable without the guide, because it is
a property of the genome: the coding sequence plus the annotated codon change fixes it. What this does
not cover: Hanna 2021's supplementary tables may publish the library's guide sequences; nobody on this
project has opened them (`research/u1-base-editing.json` records Hanna 2021 as ABSTRACT). That is Q1's
first job, and it is a fetch, not an inference.

**F2. The panel is the apoptosis machinery, so route nodes are measured in the same instrument.**
Measure: the 47 gene symbols in `C:\Temp\ffff\curated\per_gene_summary.csv`. Eight are apoptosis
components — BAX and BAK1 (the pore formers), BCL2L1, BCL2L2 and MCL1 (the brakes), PMAIP1 (NOXA, a
lever), FAS (a death receptor) and TNFSF10 (TRAIL, a death-receptor ligand) — alongside STEAP3 (a
p53-induced gene), NFE2L2 and CUL3 (an oxidative-stress pair) and PMAIP1's own p53 link. What this does
not cover: membership of a gene list is not evidence that a route runs; it is evidence that the route's
nodes are **measurable in our instrument, in our five cell lines, with the same library and the same
delivery**. No other track has that.

**F3. A measured apoptotic-priming switch, from our own screen, per cell line.**
Measure: unweighted mean of guide-level LFC over all rows with `category != 'No Mutation'`, BE3 screens
only, in `guide_lfc.csv`. The same guides appear in every cell line, so guide composition is matched
across the comparison.

| gene (protein) | guides | HAP1 | OVCAR8 | MELJUSO | HA1E | A375 |
|---|---|---|---|---|---|---|
| BCL2L1 (BCL-xL, a brake) | 65 | **-0.260** | **-0.302** | -0.104 | -0.108 | +0.013 |
| MCL1 (a brake) | 108 | +0.016 | +0.043 | +0.037 | +0.011 | +0.054 |
| BCL2L2 (BCL-w, a brake) | 61 | +0.149 | +0.103 | +0.140 | +0.108 | +0.109 |
| BAX (a pore former) | 95 | -0.029 | +0.018 | +0.016 | -0.024 | -0.103 |
| BAK1 (a pore former) | 50 | +0.069 | +0.042 | +0.045 | +0.037 | -0.010 |
| FAS (death receptor) | 50 | -0.198 | -0.244 | -0.181 | -0.152 | -0.258 |
| TNFSF10 (TRAIL) | 48 | -0.299 | -0.292 | -0.339 | -0.251 | -0.297 |
| EEF2 (indispensable, positive control) | 326 | -0.331 | -0.227 | -0.233 | -0.150 | -0.078 |
| CD81 (dispensable, negative control) | 80 | +0.047 | +0.007 | +0.010 | +0.025 | -0.012 |

Hypothesis this supports, **not** established by it: HAP1 and OVCAR8 depend on BCL-xL and are therefore
primed — their BAX and BAK are poised and BCL-xL is the brake holding them — while A375 shows no such
dependency, so a route that kills by releasing BAX and BAK should be weaker in A375.
What this measure does **not** cover, and every one of these must travel with the table: (1) the mean
pools silent, missense, stop-gain, intron, splice and UTR guides together, so it is a gene-level
depletion summary, not a mechanism; (2) A375 is the only line with a BE4 screen, so for A375 cell line
and editor are partly confounded — the BE3 column is quoted above for exactly that reason; (3) EEF2's
own gradient across lines (-0.331 in HAP1 to -0.078 in A375) shows the lines differ in overall screen
sensitivity, so the BCL2L1 contrast must be normalised against a per-line scale before it is believed,
and that normalisation is Q2's first task; (4) nothing here distinguishes apoptosis from arrest or slow
growth, because the readout cannot (D-018); (5) the mean is not a fatal-rate and has no threshold, so no
MCC is implied.

**F4. Residue-resolved experimental interfaces are thin, and thinnest exactly where we are scored.**
Measure: rows of `features/interface_residues.csv` with `at_biological_interface == True`, over all
3,552 measured positions in that file. Evidence field reads "PDBe experimental structures" with
in-file read method "FULL (PDBe Graph API record read by script)".
- Panel-wide: **406 of 3,552 positions, 11.4%**, naming 195 distinct partners; the commonest partner
  (phosphatidylinositol 3-kinase regulatory subunit alpha) names 19 residues, and one bucket labelled
  "Other" names 25.
- 38 of 47 genes have at least one such residue.
- On the **test box's three targets**: BRCA1 5 of 141, HNRNPU **0 of 87**, MED12 25 of 300 — **30 of
  528, 5.7%**.
Consequence: a propagation skill built on observed residue-level contacts must abstain on about 94% of
test-box rows. It is not the track's score-mover, and anyone who plans a day's work on it should know
that before starting. This is consistent with D-305 (the interface column is fillable, names the
partner, and does not rescue the baseline) and D-306 (interfaces at 1.15x enrichment among fatal
missense against 2.29x for a buried polar group).

**F5. The attributability problem is computable today, and there is a matched internal null.**
Measure: `n_edits` over the 41,028 rows of `guide_lfc.csv` with `category != 'No Mutation'`, pooling all
five cell lines and both editors, so one guide is counted once per screen it appears in.
- `n_edits == 1`: 26,050 rows (63.5%). `n_edits == 2`: 11,035 (26.9%). `n_edits == 3`: 612 (1.5%).
  So **28.4% of mutation-bearing guide rows make more than one edit**, and their LFC cannot be
  attributed to the annotated change alone.
- `n_edits == 0` yet a mutation category: 3,331 rows (8.1%). An anomaly to resolve, not to assume —
  probably the intron, UTR and splice-site categories, which carry no amino-acid edit. Q1 resolves it by
  cross-tabulation, and must not quietly drop the rows.
- Categories: Missense 24,070, Silent 10,716, Nonsense 2,911, Intron 2,196, Splice Site 888, UTR 247.
Consequence: the **10,716 silent guide rows** are a background matched on library, delivery, cell line
and guide composition — the matched background the agenda demands for every enrichment, and the one this
project has never used. A silent change should not kill a cell. Where a silent guide does deplete, the
cause is a bystander edit, a splice effect, or guide toxicity — all three instrument properties, all
three Track 3's territory.
What this does not cover: `n_edits` counts **predicted** edits, not observed ones. A guide predicted to
make two edits may in fact have made none. So this measures attributability, not occurrence; occurrence
needs an editing-efficiency readout, which does not exist in Hanna 2021 (D-051).

---

## The scoring arithmetic that decides what is worth building

Three rules together say what can and cannot move the number, and a queen who ignores them will build
something that cannot be shown to have helped.

1. **Track 3's contribution is scored with its per-gene mean removed; only within-gene variance
   counts** (agenda, from D-013 and D-023). A network score that is constant within a gene is gene
   essentiality wearing a residue's clothes. It will look excellent pooled and discover nothing.
2. **MCC is computed at a fixed fatal budget** — the cut is set so a predictor calls exactly as many
   changes fatal as truly are. So a rule that fires on few rows and is nearly always right moves the
   score; a rule that nudges every row does not. **Moving the budget off rows the instrument did not
   measure, onto rows it did, raises the score with no new biology.** That is a measurement correction
   and must be reported as one, never as discovery.
3. **The three-valued label of proto5 is entangled with guide count**: "fatal if and only if one guide"
   scores MCC +0.8662 with zero false positives, because `undetermined` is defined by resting on one
   guide and reading near zero (D-051). So any Track 3 mask must be checked against guide count. **If
   the mask predicts the label, it is leakage, not measurement.** This is the single prespecified test
   that decides whether skill 1 is honest.

---

## Input register (mandatory; a disagreement is information only if the inputs differ)

| input | what it is | who else uses it | shared? |
|---|---|---|---|
| `C:\Temp\ffff\curated\guide_lfc.csv` | guide-level LFC, 230,156 rows | all three tracks (as labels) | **shared**; Track 3 uses the *instrument* columns (`category`, `n_edits`, `n_guides`, `cell_line`) that the others do not |
| `features/interface_residues.csv` | PDBe-observed contacts, partner names | Track 1 forbidden to score interfaces as a class; Track 3 owns | Track 3 only |
| `features/residue_annotation.csv` (RSA, pLDDT, phi/psi) | AlphaFold-**predicted** structure | Track 1 primarily; Track 2 for structural context | **shared — declare before any three-way vote** |
| per-cell-line LFC of the eight apoptosis genes | priming switch `[F3]` | Track 3 only | Track 3 only |
| primary literature on apoptosis routes | Q3's curation | Track 3 only | Track 3 only |
| DepMap or equivalent external essentiality | partner essentiality for Q4 | Track 3 only | Track 3 only, licence to be checked |
| UniProt annotation | feature types | all three | **shared** |

The two shared inputs are the predicted structures and UniProt. When Track 3 agrees with Track 1 on a
row whose only Track 3 evidence came from the predicted structure, that agreement is one witness
speaking twice and must be declared as such.

---

## The six queen questions

Each queen owns one question, does real curation, and ends in a named file with a schema. Each carries
its prespecified test and its **kill criterion** — the result at which the queen writes "this does not
work" and stops, which is a valid and valuable outcome.

### Q1 — The instrument: which rows did we actually measure, and is the answer anything other than guide count?

**Question.** For every (gene, position, reference amino acid, substituted amino acid, cell line) row in
the screen, produce a **scorability verdict** — measured, unattributable, or unmeasured — computed from
instrument properties alone, and demonstrate that the verdict is not a restatement of guide count.

**What to curate.**
1. **Fetch the Hanna 2021 library's guide sequences** if they exist in the paper's supplementary tables
   (Hanna RE, Hegde M, Fagre CR, … Doench JG, *Cell* 2021, doi 10.1016/j.cell.2021.01.012, PMID
   33606977). Report the read method honestly. If the sequences are published, the window position
   relative to the PAM becomes computable and F1's verdict is overturned — say so loudly. If they are
   not, state that the source has no field for the fact, which is silence, not evidence (and then the
   window-position input is dead for this box, permanently).
2. **Read the BE3 and BE4 primary papers for the deaminase's sequence preference**, tagging each read:
   Komor AC et al., *Nature* 2016 (BE3) and Komor AC et al., *Science Advances* 2017 (BE4). The specific
   question: does the record state rat APOBEC1's preference for the nucleotide 5' of the target
   cytosine, and in what form — a rate ratio, a bar chart, a sentence? If it is not stated in the form
   we need, say so; do not infer a number from a figure caption.
3. **Derive the 5' nucleotide from the coding sequence** for every annotated edit, which F1 shows is
   possible without the guide. Needs the gene's coding sequence (Ensembl or RefSeq) joined to
   `first_edit_pos` and the codon change. The four genes that are not UniProt canonical must be handled
   explicitly: BRCA1 is P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396 (D-300).
4. **Resolve the 3,331 rows with `n_edits == 0` and a mutation category** `[F5]` by cross-tabulating
   `n_edits` against `category`. Do not drop them silently.
5. **Build the silent-guide null** per gene and per cell line from the 10,716 silent rows `[F5]`: mean,
   standard deviation, and the fraction crossing the fatal cut. This is the matched background.

**Deliverable.** `aiscientist/track3-network/data/scorability.csv`, one row per
(gene, position, ref_aa, alt_aa, cell_line), with columns: `verdict` (measured / unattributable /
unmeasured), `n_edits_max`, `n_edits_min`, `bystander_aa_changes` (the other amino-acid changes the same
guide makes), `motif_5prime_nt` and `motif_class` (favourable / neutral / disfavoured, with the source
and read method in a sidecar), `silent_null_mean` and `silent_null_sd` for that gene and line,
`propensity_computed` (a number, labelled computed), and `evidence_note`. Plus
`aiscientist/track3-network/SCORABILITY.md` stating what each verdict does and does not mean.

**Prespecified tests, all three to be reported whatever they say.**
- **The leakage test (decides whether the skill ships).** Spearman correlation of `propensity_computed`
  with `n_guides`, and the MCC of the mask used *alone* as a fatal/tolerated classifier, missense-only,
  per gene. If the mask alone scores materially above zero, it is reading the label through guide count
  (D-051) and must be rebuilt without that input.
- **The internal-positive-control test.** Among stop-gain changes in genes whose stop-gains deplete at
  all, the fraction reading fatal should be **higher** for favourable-motif rows than for disfavoured
  ones. State the denominator for each group and the confidence interval. This is the only test that can
  show the propensity model tracks real editing rather than noise.
- **The matched-background test.** Report every enrichment against the silent-guide null for the same
  gene and the same cell line, never against a panel-wide mean.

**How this queen will most likely fool herself.** By building a mask that is guide count in disguise and
celebrating the MCC rise; and by reporting "the motif has no effect" from a sample too small for an
effect to be detectable. Every zero carries its power calculation and names what the measure would miss
(D-040, D-213: PEX10's exclusion missed significance by one change at P(zero) = 0.0509).

**Kill criterion.** If the guide sequences are unavailable **and** the motif derived from the coding
sequence shows no difference in the stop-gain control test at adequate power, then the propensity half
of the model is dead; ship the **attributability** half alone (bystanders and the silent null), which
stands on `n_edits` and needs no motif. Say which half shipped.

---

### Q2 — The cell-line switch, measured in our own instrument and then checked against primary records

**Question.** For each of HAP1, MELJUSO, OVCAR8, HA1E and A375, which routes to death can physically
run? Specifically: is the line primed for intrinsic apoptosis, does it have functional p53, and what is
its BCL2-family dependency — answered **first** from our own screen, **then** cross-checked against
primary records.

**Why this order, and it is the opposite of the agenda's.** The agenda asks for the p53 and BCL2-family
status of the five lines from primary records. That is still required, but our own screen measures the
dependency directly, in the same cells, with the same library, and that is a stronger kind of evidence
than a cited genotype — a line can carry wild-type p53 and still not use it. F3 shows the measurement
is there and that it varies: BCL2L1 damage depletes HAP1 (-0.260) and OVCAR8 (-0.302) but not A375
(+0.013). Two independent routes to the same answer, and they do **not** share an input, so if they
agree that is real corroboration.

**What to curate.**
1. **Normalise F3 properly.** F3's raw means are confounded by per-line screen sensitivity (EEF2 runs
   from -0.331 in HAP1 to -0.078 in A375). Build a per-line scale from the non-targeting controls and
   the silent guides, then re-express each apoptosis gene's depletion in units of that scale. Restrict
   to missense rows and report stop-gains separately (D-024's standing check: stop-gains have confounded
   three separate results).
2. **Per primary record, per line, with the read method**: p53 (TP53) mutation status, p53 pathway
   functionality, BAX and BAK1 status, and the BCL2-family dependency reported by any published BH3
   profiling or dependency screen. Sources to try, each tagged: the Cellosaurus entry for each line
   (HAP1 CVCL_Y019, A375 CVCL_0132, MEL-JUSO CVCL_1403, OVCAR-8 CVCL_1629, HA1E CVCL_WS52); the Cancer
   Cell Line Encyclopedia and DepMap portal records, with licence checked; and the original paper for
   each line. Stop at any login or bot check and tag it NOT-OPENED.
3. **Note what HA1E is.** HA1E is not a tumour line — it is immortalised human kidney epithelium
   (HA1E's construction involves SV40 large T antigen, which inactivates p53 and RB). If that is what
   the primary record says, then **p53-dependent routes cannot run in HA1E**, and that single fact
   vetoes a whole class of route in one of our five lines. Verify it; do not assume it from the name.

**Deliverable.** `aiscientist/track3-network/data/cell_line_switch.csv`: one row per cell line, columns
`p53_status`, `p53_source`, `p53_read_method`, `bax_bak_status`, `bcl2_family_dependency_measured`
(from our screen, with its scale), `bcl2_family_dependency_cited`, `primed_verdict`, `routes_enabled`,
`routes_vetoed`, and `disagreement_between_measured_and_cited`. The last column is the interesting one:
where our screen and the literature disagree about a line, that disagreement is a finding.

**Prespecified test.** If a line is primed by our measure, then changes that kill in that line should be
enriched for routes that end in BAX/BAK release relative to a line that is not primed — testable only
once Q3's route bank exists, so Q2 states the prediction and Q3 tests it. Also: BAX and BAK1 damage
should be **neutral or enriching** in a proliferation screen, because losing a suicide effector does not
kill. F3's BAX and BAK1 columns are indeed near zero, which is a weak consistency check that the switch
measure is reading something real, not noise.

**How this queen will most likely fool herself.** By reading a per-line difference as biology when it is
screen depth; by taking a p53 status from a source with no field for it (D-040's rule, and the three
errors a second reader caught in one poster set); and by treating a cited genotype and a measured
dependency as two estimates when a dependency database and a genotype database may share an upstream
annotation.

**Kill criterion.** If the per-line contrast disappears once normalised against the silent and
non-targeting nulls, say so: the switch then rests on citation alone, and must be labelled as such.

---

### Q3 — The route bank, from primary sources, including the routes that are not death at all

**Question.** What are the real, named molecular routes from a damaged protein to a cell that disappears
from a pooled screen — and which of them are not death?

**What to curate.** One route per file, every arrow a claim with a primary source and a read method, and
a cell-line switch naming which of our five lines can run it. The required set, from the brief:
1. **Intrinsic apoptosis** — BAX and BAK oligomerise in the outer mitochondrial membrane, cytochrome c
   leaves, the apoptosome forms with APAF1, caspase-9 activates caspase-3.
2. **Extrinsic apoptosis** — a death ligand (TRAIL, encoded by `TNFSF10`, or FASLG) binds a death
   receptor (FAS, encoded by `FAS`, or TRAIL-R), the death-inducing signalling complex assembles,
   caspase-8 activates.
3. **p53-dependent arrest** — damage-sensing kinases phosphorylate p53, p53 raises PUMA and NOXA
   (`PMAIP1`), which free BAX and BAK; or p53 raises p21 and the cell arrests instead.
4. **Mitotic catastrophe** — a cell that enters mitosis with unrepaired damage or a broken spindle
   checkpoint.
5. **Necroptosis** — RIPK1, RIPK3 and MLKL, when caspase-8 is blocked.
6. **Pyroptosis** — inflammasome, caspase-1, gasdermin D.
7. **Ferroptosis** — iron-dependent lipid peroxidation; note that `SLC25A28`, `STEAP3`, `TFRC`,
   `NFE2L2` and `CUL3` in our panel all touch iron handling or oxidative stress, so this route has
   measured nodes here too.
8. **Autophagic death.**
9. **The look-alikes, and this group is the point of the exercise** — senescence, differentiation, and
   simply dividing more slowly. A pooled screen counts barcodes. A cell that divides at 90% of the
   control rate loses the same barcode share as a cell that dies, and **our readout cannot tell them
   apart** (D-018). This is why the box cannot grade a mechanism, and the bank must say so on its face
   rather than in a footnote.

For each route: the steps, the molecules, the primary source and read method per arrow, the cell-line
switch (from Q2), **the observable that would distinguish it from the look-alikes**, and whether we can
buy that observable in this box (mostly: no).

**Deliverable.** `aiscientist/track3-network/routes/*.json`, one file per route against a schema in
`aiscientist/track3-network/routes/SCHEMA.md`, plus `ROUTES.md` as the human-readable index. Schema
fields per step: `step_id`, `from_molecule`, `to_molecule`, `relation`, `source`, `read_method`,
`cell_lines_capable`, `distinguishing_observable`, `purchasable_in_box` (true/false, with the menu item
if true).

**Prespecified test.** The bank is not MCC-scorable, and pretending otherwise would be the project's
tenth retraction. Its two honest tests are: (a) **completeness against an independent list** — compare
the route set against a controlled vocabulary of cell-death modes compiled by the Nomenclature
Committee on Cell Death (Galluzzi L et al., *Cell Death and Differentiation* 2018), and report what we
missed, with the read method; (b) **the look-alike audit** — for each route, does the bank name an
observable that separates it from slower division? Count the routes where the answer is no. That count
is the honest measure of how much of task 3 this box can grade.

**How this queen will most likely fool herself.** By generating a route that sounds mechanistic and
calling it curated. Every arrow needs a source; an arrow sourced to a review is SECONDHAND and must say
so. And by writing "no route exists" from a database that was silent on the question (D-213's rule).

**Kill criterion.** None — this deliverable is worth having even if nothing else in the track works, and
the brief names it as the thing a bank of real routes beats a pile of guesses at.

---

### Q4 — Propagation: from one residue to a sub-interactome to a named cell line, with abstention

**Question.** Given one changed residue, which contacts does it sit in, which partners do those contacts
serve, is this cell line dependent on those partners, and does a route in the bank connect that
dependency to death — and on how many rows can that chain actually be stated?

**Read F4 before planning a single hour of this.** Residue-resolved observed interfaces cover 406 of
3,552 measured positions panel-wide and **30 of 528 on the test box's targets, with HNRNPU at 0 of 87**.
So this queen's honest output is a thin, high-precision score with explicit abstention on about 94% of
test-box rows. That is still worth building — at a fixed fatal budget a rule that fires rarely and is
nearly always right moves the score — but it is not the track's score-mover, and a queen who plans for
broad coverage will produce a score that is really protein length.

**What to curate.**
1. **Partner essentiality per cell line.** For each of the 195 named partners in
   `features/interface_residues.csv`, the partner's essentiality in HAP1, MELJUSO, OVCAR8, HA1E and
   A375. Check the licence of whatever source is used (DepMap's CRISPR gene-effect data is the obvious
   one) and record it. Where a partner is itself in our 47-gene panel, prefer **our own screen** — same
   instrument, no licence question, and it makes the estimate independent of the external database.
2. **Whether coverage can be widened honestly.** Two options, both to be reported with their cost: a
   predicted complex (AlphaFold-Multimer or equivalent), which must be labelled **predicted** with its
   confidence every time it is quoted; or domain-level rather than residue-level assignment, which
   raises coverage but risks becoming constant within a domain and so within a gene. Measure the
   within-gene variance of any widened score before using it.
3. **The chain.** Join: residue → observed contact → partner → partner's essentiality in this line →
   a route from Q3 that the line's switch permits → fatal or not.

**Deliverable.** `aiscientist/track3-network/data/propagation.csv`: one row per
(gene, position, ref_aa, alt_aa, cell_line) that the chain can reach, with `partner`,
`partner_evidence` and `partner_read_method`, `partner_essentiality_in_line` and its source,
`route_id` from Q3, `propagation_score`, `abstain` (true for every row the chain cannot reach), and
`score_minus_gene_mean`. The last column is the only one that may be scored.

**Prespecified tests.**
- **Within-gene only.** Partial correlation of `score_minus_gene_mean` with LFC, missense-only,
  controlling for protein length, because every per-gene criterion this project built turned out to be
  downstream of length at rho +0.844 (D-038).
- **The shuffled-partner null.** Re-run with partner essentiality shuffled across partners. If the real
  score does not beat the shuffled one, the signal was the interface annotation alone, which D-305 and
  D-306 already measured as weak (1.15x).
- **No per-pair maximum is quoted without that pair's fatal-call count beside it** (the YAP1 trap:
  +0.586 from 3 fatal calls in 150 replicate pairs, withdrawn, D-308).

**How this queen will most likely fool herself.** By producing a score that is flat within a gene — cell
3 of the agenda's disagreement matrix, the gene-reputation leak appearing for the third time. The
mechanical catch: subtract the per-gene mean and see whether anything is left. If nothing is, say so and
stop.

**Kill criterion.** If `score_minus_gene_mean` shows no within-gene association with LFC at adequate
power on the validation box, the propagation skill does not ship as a predictor. It still ships as a
**mechanism annotator** for task 3 and as the veto in cell 2 of the disagreement matrix, which is a
different and honest use.

---

### Q5 — Does an orthogonal mechanism readout exist at all? The Perturb-seq re-survey

**Question.** Is there any public dataset that could grade a death route — and in particular, does any
carry endogenous base edits rather than knockdowns, in one of our five cell lines?

**Why it is a dedicated queen.** D-018 names an orthogonal readout as the main piece of future work:
Perturb-seq reads the whole transcriptome of each perturbed cell, so an apoptotic signature, a p53
response or an arrest signature is visible in a way LFC is not. Two earlier searches found no public
Perturb-seq with endogenous base edits (recorded as a weak negative, u6, BACKLOG.md). **A negative
result is the easiest kind to get by accident**, so this one is re-tested a second way, by a different
measure, which is this project's standing rule.

**What to curate.** A dataset register, each row with: consortium or author, accession, publication and
read method, perturbation type (CRISPR interference, CRISPR knockout, **base editing**, overexpression),
cell lines, number of perturbations, single-cell readout, licence and redistribution terms, and whether
any perturbation is an endogenous single-amino-acid change. Search at minimum: the Gene Expression
Omnibus and ArrayExpress by perturbation keyword; the Broad Institute's and Weissman laboratory's
Perturb-seq releases; the Joint Undertaking in Morphological Profiling and the Human Cell Atlas
perturbation efforts; and bioRxiv for the last twelve months. **State the exact query strings**, so the
zero, if it is a zero, has a measure.

**Deliverable.** `aiscientist/track3-network/data/perturbseq_register.csv` plus
`PERTURBSEQ.md`, which must contain: the queries run verbatim, the number of records each returned, and
the second, differently-measured test of the negative. If the answer is again none, the file says
"0 datasets with endogenous base edits in HAP1, MELJUSO, OVCAR8, HA1E or A375, by these N queries over
these M databases on this date, and here is what these queries would miss" — a zero with its measure,
which is a result.

**Kill criterion.** None; the honest zero is the deliverable. But if a knockdown-based Perturb-seq in one
of our lines exists, say what it could and could not grade: a knockdown removes the whole protein, so it
can calibrate a route's transcriptional signature but cannot say which **residue change** triggers it.

---

### Q6 — The testability charter, and only then a scoped generation run

**Question.** What would make a *generated* hypothesis about a route to apoptosis testable in this box —
and, under that charter, which of the roughly 20,000 protein-coding genes carry a plausible route that
we could actually check?

**The order is the whole point, and it is the brief's instruction.** The charter is written and committed
**before** a single hypothesis is generated. A large set of unfalsifiable guesses is worth less than a
small bank of curated real routes, and generating first and filtering later produces exactly the
confident-and-wrong output this project has retracted nine times (D-040).

**What to curate — part A, the charter.** A hypothesis is admitted only if it states: the molecule at
every step; at least one step that is **measurable in this box or purchasable from its menu** (D-043,
D-044); which of the five cell lines it can run in and why (Q2's switch); an observable that
distinguishes it from the look-alikes of Q3 item 9; and a substitution that our editors can actually
make — because **26 of 380 ordered substitutions are reachable by our cytosine editors** and a
hypothesis resting on an unreachable one is permanently unfalsifiable here (D-015 addendum). Each
criterion gets a pass/fail test a script can apply.

**What to curate — part B, the scoped run.** Scoped means: not 20,000 free-text guesses. Run the charter
as a filter over a defined candidate space and report how many survive at each step, as a funnel with
denominators. The candidate space should be built from a public interaction or pathway resource with its
licence recorded, and the funnel reported like this: N genes considered → N with a route whose steps are
all named → N with at least one step purchasable → N with a reachable substitution → N in a line whose
switch permits the route → N with a distinguishing observable. **Compare the final count against what
independence predicts**, because filtering on five criteria that each pass at about 28% leaves about
1.5 items by arithmetic, and this project once read exactly that arithmetic as a biological finding
(D-036: mean pairwise phi -0.041, i.e. no systematic association at all).

**Deliverable.** `aiscientist/track3-network/HYPOTHESIS-CHARTER.md` (committed first, with its own
date), then `aiscientist/track3-network/data/generated_routes.csv` with the funnel counts in
`GENERATION.md`.

**How this queen will most likely fool herself.** By reporting a surprisingly small survivor count as a
discovery about biology when it is the product of five filter probabilities; and by generating routes
that read as mechanism but name no molecule at a step.

**Kill criterion.** If fewer than a handful survive the charter, that is the result: say that exhaustive
generation over the proteome yields almost nothing testable in this box, with the funnel that shows why.
That statement is worth more than a thousand rows nothing can check.

---

## The skills Track 3 will deliver

Three skills. Each is a file under `aiscientist/skills/` that runs, each has an adapter the box's agent
can call as a tool, each states what it is grounded in **and what it cannot say**, and each reports its
validation score and its single test score, labelled pooled or within-gene as appropriate (HIERARCHY.md).
All three are developed and tuned on `ffff-val` only. `ffff-proto5` is touched once, at the end, and the
run is recorded in `runs/` with its date.

### Skill 1 — `scorable_mask`: the instrument model (from Q1)

**What it does.** Given (gene, position, reference amino acid, substituted amino acid, cell line), returns
a verdict — `measured`, `unattributable`, `unmeasured` — with the reason, the bystander changes the same
guide makes, the computed editing propensity where a motif is available, and that gene-and-line's
silent-guide null. The agent's intended use is **to decide which rows to answer and which to abstain on**,
and the harness's intended use is the scorable-row mask that Tracks 1 and 2 report their numbers against,
twice (agenda's third hand-off).

**Why it is the track's score-mover.** MCC is scored at a fixed fatal budget, so moving the budget off
rows the instrument did not measure onto rows it did raises the score with no new biology. This is the
mechanism, stated plainly so nobody mistakes it for discovery.

**How we will tell whether it moved anything.** Missense-only MCC per gene, with and without the mask,
on `ffff-val`, against the baseline's +0.091 and the +0.441 pooled ceiling (both from D-030 and D-023),
plus the fraction of rows abstained and the MCC of the mask used alone. **The last number is the one that
decides whether it ships**: if the mask alone predicts the label, it is guide count in disguise (D-051)
and the skill is withdrawn.

**What it cannot say.** It cannot say whether an edit occurred — no editing-efficiency readout exists in
Hanna 2021 (D-051), so every propensity it reports is **computed, never observed**. It cannot rank
changes by severity. It says nothing about mechanism. And if Q1 finds no guide sequences, it cannot use
window position at all, and its propensity rests on a single input, the 5' nucleotide.

### Skill 2 — `route_bank`: the routes and the cell-line switch (from Q2 and Q3)

**What it does.** Given (gene, position, ref_aa, alt_aa, cell_line) and optionally a proximate defect
from Track 1, returns the candidate routes from the bank whose switch the named line permits, each with
its molecular steps, its primary sources and read methods, its distinguishing observable, and the menu
item that would buy the next step. **It also returns the look-alikes** — senescence, differentiation,
slower division — flagged as indistinguishable in this readout, so an agent cannot quietly claim
apoptosis when the instrument cannot see it.

**Why it earns its place even though it cannot be MCC-scored.** It is the only answer the box has for
task 3 (D-018: the LFC table contains no information about which death route was taken, so it cannot
grade task 3 at all), and it supplies the veto in cell 2 of the agenda's disagreement matrix — an
invariant residue with a mild substitution and no route to death in *this* line. No other track can
produce that veto, because essentiality is a property of the cell (D-016).

**How we will tell whether it helped.** Three measures, none of them MCC: the number of fatal changes on
the validation box for which a complete chain can be stated with every arrow sourced; the look-alike
audit count from Q3; and, on BRCA1, whether the chain the bank proposes agrees with the 18 changes that
carry both a lethality readout and a measured mechanism (D-050) — with that entry's caveat travelling
with every one of the 18, that the activity assay is phage display and the binding assay is in yeast
while our lethality is in human cells, so the comparison is a hypothesis, not ground truth.

**What it cannot say.** It cannot distinguish death from arrest, senescence, differentiation or slower
division — the readout cannot, and the skill says so on every call. "Catalytic loss" is untestable here:
0 of 3,537 measured positions touch a UniProt annotated active site (D-020), a zero that is a property
of the annotation and the panel, not of biology. And a route whose switch is cited rather than measured
is labelled as cited.

### Skill 3 — `propagate`: residue to sub-interactome to line-specific route (from Q4)

**What it does.** Given a residue and a cell line, names the observed contacts at that residue, the
partners those contacts serve, whether this line depends on those partners, and the route that connects
the two — **abstaining explicitly** wherever the chain cannot be stated, which F4 says will be about 94%
of test-box rows.

**How we will tell whether it helped.** Within-gene only: partial correlation of its per-gene-mean-removed
score with LFC, missense-only, controlling for protein length, against the shuffled-partner null, on
`ffff-val`. If it does not beat the shuffle, it ships as a task-3 annotator and not as a predictor, and
the write-up says which.

**What it cannot say.** Nothing about residues with no observed contact, which is the large majority; and
nothing at all for HNRNPU, where 0 of 87 measured positions carry one `[F4]`. Any widening to predicted
complexes is labelled **predicted** with its confidence. It must never return a value that is constant
within a gene.

---

## My cross-pollination obligation: reading Track 2 through epidemiology

The agenda assigns Track 3's king to read Track 2's work through **ascertainment bias and the
test-negative design**. The mechanism, plainly: when a case is counted only if somebody tested, the
measured rate is the true rate multiplied by how much testing happened, and the two cannot be separated
from the case counts alone. The structural fix is to draw cases and controls from the population that
**presented and was tested**, so the testing term appears in both groups and cancels. The general
principle is that the analysis set is defined by **who was measured**, never by **who showed an
outcome** — and the same mechanism, turned on our own data, *is* the `undetermined` label: a near-zero
log fold change is an untested individual, not a healthy one.

The agenda says this lens fails if it ends with "the databases are biased". So the required output is a
**redefined analysis set for Track 2's validation, stated as a rule about which rows are admitted, with
its denominators, and the before-and-after numbers on both sets**. The shape it will take, given what we
already measured: Track 2 will want to validate conservation against a clinical variant archive, where
82.2% of the 129 pathogenic overlaps are stop-gains against 0.0% of the 50 benign ones (D-204), so the
admitted set must be missense-only, within one gene and within one cell line at once — because holding
off one confound at a time produced two **opposite** statistically significant answers from the same
rows (D-204). Scheduled after Track 2's first unit exists; recorded in
`aiscientist/crosspollination/lens3-track3-reads-track2.md`.

## Sequencing: what starts now, what is blocked

Nothing in Q1 through Q5 needs the validation box. `features/residue_features.csv`,
`features/residue_annotation.csv`, `features/interface_residues.csv` and
`C:\Temp\ffff\curated\guide_lfc.csv` all exist, so Q1's attributability half, Q2's measured switch, Q3's
curation and Q5's survey can all run today. `ffff-val` blocks only the **scoring** of the three skills
(BACKLOG.md), which is the step after.

Order: Q1 and Q3 first and in parallel — Q1 because it is the score-mover and Q3 because it is the
deliverable the brief names and the one that is worth having regardless. Q2 next, because Q3's switch
column depends on it. Then Q4 and Q5 in parallel. Q6 last, and its charter is committed before any
hypothesis is generated.

The machine was at **WARN** when this plan was written (24.3 GB free random-access memory, 19%; central
processing unit 43%; 57 Claude processes; C: 26.4 GB free), so the standing reduced-mode rule applies: at
most three agents working at once, each unit saved to disk, the guard re-checked between units.

## What a reader can now do that they could not before

Know that the agenda's editing-propensity model **cannot** be built as written, because no local copy of
the screen holds a guide sequence, and know exactly which of its three inputs survives and why (the 5'
nucleotide is a property of the genome, not of the guide). Know that 28.4% of mutation-bearing guide rows
make more than one edit, so attributability is a separate and immediately computable problem from
occurrence. Know that 10,716 silent guide rows are sitting unused as the matched background every
enrichment in this project has needed. Know that the panel contains its own apoptosis machinery, and that
BCL2L1 damage depletes HAP1 and OVCAR8 but not A375, so the cell-line switch can be measured rather than
recalled. And know, before spending a day on it, that residue-resolved observed interfaces cover 5.7% of
the test box's positions and none of HNRNPU's, so propagation is a high-precision abstaining annotator
and not this track's route to a higher score.
