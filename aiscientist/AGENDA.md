# The agenda for the three tracks

Emperor's decision, 2026-12-02. This file sets what each track owns, what it is forbidden to build
because another track owns it, the one thing it must deliver, where the three are allowed to
contradict each other, the outside field each king must read another track through, and the way each
track will most likely fool itself.

**How the sources behind this file were read.** `aiscientist/HIERARCHY.md` FULL,
`aiscientist/BACKLOG.md` FULL, `aiscientist/LOOP.md` FULL, `DECISIONS.md` PART (entries D-013, D-014,
D-015 and its addendum, D-023, D-027, D-028, D-030, D-036, D-038, D-040, D-043, D-044, D-045, D-047,
D-048, D-050, D-051, D-052, and the embedded cross-stream entries D-204, D-213, D-306, D-308),
`features/baseline_results.md` PART (the scoring section, the headline table and the per-cell-line
table). No external record was opened in this unit, so **this file contains no new empirical claim**;
every number in it is carried from a `DECISIONS.md` entry named above, and every mechanism statement
not carried from one is marked as a hypothesis to verify.

**Words used here, plain first.** A *missense change* swaps one amino acid for another; a *stop-gain*
cuts the protein short. *Log fold change* (LFC) is how much a cell population carrying a change shrank
or grew over the screen, on a doubling scale: minus one means roughly half as many cells as the
controls. *Matthews correlation coefficient* (MCC) scores a yes/no prediction using all four cells of
the confusion matrix, so it sits near zero for any constant answer; accuracy does not, which is why we
never quote accuracy (0.80 is available by calling nothing fatal, `features/baseline_results.md`
PART). *Deep mutational scanning* (DMS) measures many changes at one position at once. *Relative
solvent accessibility* (RSA) is the fraction of a residue's surface still touching water once the
protein is folded; below about 0.25 we call it buried. *pLDDT* is AlphaFold's own per-residue
confidence in a **predicted** structure, 0 to 100.

---

## Depth one: the agenda in one line

Track 1 owns the molecule's physics, Track 2 owns the family's history, Track 3 owns the instrument and
the route to death; none of them may build the other's evidence, and the rows where they contradict
each other are the product we are actually making.

## Depth two: the agenda in a paragraph

Our physics baseline scores mean missense MCC **+0.091** against a measured pooled ceiling of
**+0.441**, so it reaches about a fifth of what is achievable and there is roughly five-fold headroom
(D-030, D-023). A track that re-derives charge, side-chain volume, hydrophobicity and burial has
delivered nothing, because that is exactly the +0.091. Each track therefore has a single assignment
that the other two **cannot** produce: Track 1 a backbone-rotation term, because the existing baseline
has no geometry in it at all; Track 2 a score for substitutions our editors can never make, because
only 26 of 380 are reachable (D-015 addendum); Track 3 a model of the instrument and a bank of named
molecular routes to death that is conditional on the cell line, because essentiality is a property of
the cell and no other track can express that. The three then vote separately on the same change, and
their disagreement pattern is a second readout that a single score cannot give — which matters here
because this project has already measured a score of 0.30 produced entirely by recalling which genes
are famously essential, with no experiment contributing anything (D-013).

---

## Track 1 owns the molecule in isolation, and nothing else

**Mandate.** Track 1 answers one question with no perturbation data of any kind: given this amino acid
in this local shape, what does chemistry and geometry say about putting that amino acid there instead?
It owns the forces — electrostatic attraction and repulsion between charged side chains, the energy
cost of burying a polar group away from water, the volume a side chain needs, the hydrogen bonds a
backbone can and cannot make — and above all it owns the one thing the current baseline does not
contain: **what the backbone is physically able to do**. A protein chain rotates about two bonds per
residue, phi (the rotation about the bond from the backbone nitrogen to the central carbon) and psi
(the rotation about the bond from that central carbon to the carbonyl carbon). Which pairs of angles
are allowed is pure steric physics, and it differs by amino acid. Track 1's deliverable lives in
`aiscientist/track1-firstprinciples/` and `aiscientist/skills/`, with an adapter the box's agent can
call as a tool, per HIERARCHY.md.

**What Track 1 must NOT try to do.** It must not use conservation, alignments, family models, or any
statement of the form "this residue is invariant across species" — Track 2 owns every claim that rests
on other sequences, and a physics track that quietly imports a conservation score has made the two
tracks one witness (D-034's rule). It must not use the screen's log fold changes to fit anything: its
whole value is that it is data-free, so its score is an honest out-of-sample number on every box
including the test box. It must not touch cell lines, pathways, essentiality or interaction partners —
Track 3 owns all of those. It must not score a protein-protein interface as a mechanism class beyond
what geometry gives it, because interfaces are measured at only 1.15x enrichment among fatal missense
changes against 2.29x for a buried polar group and 2.15x for buried bulk, over 2,181 fatal and 11,878
non-fatal missense rows (D-306 via D-036). Interfaces are Track 3's territory, where a named partner
can be bought as an assay.

**The single most valuable thing Track 1 could deliver: a backbone-rotation term, stated as an
impossibility rather than a score.** The baseline has charge, volume, hydrophobicity and burial
(`features/baseline_results.md` PART). It has no geometry. Two reachable, high-count classes of change
sit entirely outside what it can express:

- **Glycine removal at a position with positive phi.** Glycine's side chain is a single hydrogen, so
  glycine has no beta carbon — the first carbon of a side chain, the one every other amino acid except
  glycine carries. That absence lets glycine sit at backbone angles where any other residue's beta
  carbon would collide with its own backbone, in particular the left-handed region where phi is around
  +60 degrees. Put a serine or a lysine there and the choice is a steric clash or a local backbone
  rearrangement; the fold pays either way. The substitutions are in our data in volume: G→S and G→K are
  both in the ten commonest substitutions in the screen (D-015, measured over 27,047 edited guide rows,
  first edit per guide only).
- **Proline removal.** Proline is the one amino acid whose side chain loops back and bonds to its own
  backbone nitrogen. Two consequences, both geometric: that nitrogen has no hydrogen left to donate, so
  proline cannot make the backbone hydrogen bond every other residue makes, and phi is locked near -60
  degrees, so proline acts as a rigid kink and a helix terminator. Replace it and you add a hydrogen-bond
  donor and free a hinge — a large change in the backbone with almost no change in charge, volume or
  hydrophobicity, which is precisely why the current baseline is blind to it. P→L is among the ten
  commonest substitutions in the screen (D-015). The reverse direction is closed to us: proline is
  **never introduced**, 0 of 19,578 missense rows, because every proline codon begins with a cytosine
  and a cytosine-to-thymine editor cannot create a cytosine (D-015 addendum, D-306). State that zero
  with its measure every time it is quoted; it is a property of the editor, not of biology.

**The deliverable is shaped as high precision with explicit abstention, not as a better global score.**
MCC is computed at a fixed fatal budget — each predictor's cut is set so it calls exactly as many
changes fatal as truly are (`features/baseline_results.md` PART) — so a rule that fires on few rows and
is nearly always right moves the score, while a rule that nudges every row does not. Track 1's output
must therefore be three-valued: *fatal by physics*, *tolerated by physics*, and *physics has nothing to
say here*. The third value is the part no other track can supply honestly, because it is the only
confidence in the system that does not depend on how deeply the change was measured — and measurement
depth is exactly what contaminates the box's labels (D-051: "fatal if and only if one guide" scores MCC
+0.8662 with zero false positives, which is a fact about guide counts and no biology at all).

**First three queen-level questions.** (1) Count, with the measure stated, how many screen rows remove
a glycine at a position whose predicted backbone phi is positive, and how many remove a proline, per
gene and per cell line; a rule with no rows is not a rule. (2) Decide whether beta-branch introduction
is reachable in volume — valine, isoleucine and threonine branch at the beta carbon and are disfavoured
inside an alpha helix — by counting the reachable branch-introducing substitutions in our data rather
than assuming A→V is common. (3) Sweep every constant in the term before reporting any number, because
the most load-bearing constant in this project's history was never varied until it collapsed (D-038).

---

## Track 2 owns what other sequences say, and nothing else

**Mandate.** Track 2 answers: what does this protein's own design history say it cannot afford to lose,
using no experiment on our cells at all? Its raw material is sequence and structure — the protein's
relatives across species and across the human genome, aligned; the positions that never change; the
pairs of positions that change together; and the structural context those positions sit in. The
mechanism behind a conservation claim is worth stating plainly, because it is the whole justification
for the track: a residue that is invariant across hundreds of millions of years of divergence is
invariant because every organism that changed it left fewer descendants. Conservation is a fossil
record of fitness, measured by nature at a sample size no screen can reach, and it is completely
independent of our instrument. Track 2's second and more interesting material is **covariation**: if
two residues touch, or jointly hold a function, a change at one is tolerated only alongside a
compensating change at the other, so across the family the two positions' identities move together.
That is a statement about pairs, and neither of the other tracks can make it.

**What Track 2 must NOT try to do.** It must not compute charge, volume, hydrophobicity, burial or
backbone geometry and call them its own: Track 1 owns the physics, and a conservation model that
secretly re-expresses burial has produced one estimate wearing two coats. It must not use our screen's
log fold changes, the cell lines, the pathways or the interaction databases — Track 3 owns those, and
Track 2's whole claim to independence is that it never saw a perturbation. It must not validate itself
against ClinVar, the clinical variant archive, and report agreement as corroboration; that comparison
is measured to be a variant-type comparison in disguise (82.2% of the 129 pathogenic overlaps are
stop-gains against 0.0% of the 50 benign ones, D-204), and the missense-only version produced two
**opposite** statistically significant answers from the same rows. It must not describe a predicted
structure as a structure: AlphaFold output is labelled predicted, with its pLDDT, every time
(HIERARCHY.md).

**The single most valuable thing Track 2 could deliver: a score for the 354 substitutions our assay can
never make, with a stated denominator behind every position.** Our cytosine base editors reach **26 of
380** ordered amino-acid substitutions; 52 would be reachable if adenine editors were added, 150 by any
single-nucleotide change, and 230 need codon-level saturation (D-015 addendum, computed from the
standard genetic code). Of the eight possible charge reversals, our data contains exactly one, E→K
(2,579 rows, 9.54% of edited guide rows, D-015). So the box can never test most of the chemistry the
task is about, and no amount of base-editing data will fix it. A family-based model is the only route
to a defensible prior over the unreachable substitutions, and that prior is what bakes inductive bias
into the agent without touching the box we are scored on — which is the stated purpose of this whole
structure (HIERARCHY.md, validation and test split). The second half of the deliverable is the part
this project has learned to demand: **every position's score carries the number of effective sequences
behind it** — the alignment depth after near-duplicate sequences are down-weighted — so a "not
conserved" is reported with its denominator and never as an absence. Seven genes' zero fatal calls were
read as absence of signal when a zero needs at least 16 replicate pairs at the panel fatal rate of
0.173, or at least 11 distinct replicated changes at 0.258 per change, to mean anything at all (D-040,
D-213). A shallow alignment is the same error in a different dataset.

**First three queen-level questions.** (1) Decide honestly, and in writing, whether a sequence-to-
function model can run on this machine at all — the resource guard reported WARN with 24.7 GB free and
57 Claude processes when this agenda was written — or whether a conservation and covariation statistic
computed from alignments is what we can actually build; BACKLOG.md already names this as the decision,
and an honest "proxy, because the model will not run here" is a result. (2) Name the alignment source
and depth per gene, with the read-method tag, and flag the four genes that are not UniProt canonical,
because an alignment keyed to the wrong isoform silently shifts every position: BRCA1 is P38398-7,
HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396 (D-300 via the task brief). (3) For covariation,
state what the method cannot separate: a correlation between two positions can be direct contact,
transitive (both coupled to a third), or phylogenetic (both tracking the species tree), and a method
that does not separate them is reporting the species tree.

---

## Track 3 owns the instrument and the route to death

**Mandate.** Track 3 answers two questions the other tracks cannot even phrase. First: **did we
actually measure this change?** A near-zero log fold change is ambiguous between "the cell tolerated
the change" and "the edit never happened", at an editing-failure rate of roughly a third, found by an
agent inside the box in five experiments (D-045). The mechanism is physical and specific: a cytosine
base editor is a DNA-targeting protein fused to a cytidine deaminase, an enzyme that strips the amine
group off carbon 4 of cytosine's ring and turns it into uracil, which the replication machinery then
reads as thymine. For that to happen the editor must be delivered and expressed, the guide RNA must
pair with the opposite DNA strand to open a single-stranded bubble, and the target cytosine must sit in
the narrow part of that bubble the deaminase can reach. Miss any of those and the cell keeps two
wild-type copies, grows normally, and the table records a log fold change near zero for a change that
was never made. Second: **from this broken protein, by what named molecular steps does this particular
cell die?** Track 3 owns every orthogonal readout — the paired functional assays, interaction networks,
expression, pathway databases — and it owns the fact that essentiality is a property of the cell, not
of the protein (D-016): our screens run in HAP1, MELJUSO, OVCAR8, HA1E and A375, and a change lethal in
one can be tolerated in another.

**What Track 3 must NOT try to do.** It must not produce a per-change number that is constant within a
gene. That is gene essentiality wearing a residue's clothes, and it is the exact failure this project
measured twice: once at the gene level, where holding out whole genes let an agent score 0.30 by
recalling which genes are famously essential while no experiment contributed anything (D-013), and
again at the label level, where the physics baseline's pooled MCC turned out to track the stop-gain
fraction of the fatal set at rho +0.567 — which is just "genes whose truncations are lethal", which is
gene reputation (D-023). **Track 3's contribution is therefore scored after its per-gene mean is
removed; only within-gene variance counts.** It must not compute chemistry or geometry (Track 1) or
conservation (Track 2). It must not build a mechanism class the data cannot test: "catalytic loss" is
untestable in this box because 0 of 3,537 measured positions touch a UniProt annotated active site
(D-020 via the task brief), and quoting that zero without its measure would be the same error in the
other direction.

**The single most valuable thing Track 3 could deliver: a measurement model that tells "never edited"
from "tolerated", computed from the guide sequence.** This is, by the box's own finding, probably the
single most valuable purchase an agent could make (D-045 point 2), and it **does not exist in the
data**: no editing-efficiency or allele-frequency readout is present in Hanna 2021, which is why
`edit_efficiency` could not be built into proto5 (D-051, reported rather than hidden). But the inputs
to a *predicted* editing propensity are present, because the screen knows every guide's sequence and
where the target cytosine sits inside it. Three candidate inputs, each of which the king must verify
from the primary record before using — this agenda states them as hypotheses, tagged **NOT-OPENED** in
this unit: the position of the target cytosine within the editing window relative to the protospacer
adjacent motif, the nucleotide immediately before the target cytosine (rat APOBEC1, the deaminase in
BE3 and BE4, is reported to prefer a thymine there and to disfavour a guanine), and the guide's own
expression-related properties. The output is a **computed, never observed** probability that the edit
occurred, and its use is not to predict lethality at all — it is to decide which rows are scorable.
That directly attacks the structural defect proto5 ships with: because the three-valued label calls a
change *undetermined* when it rests on one guide and reads near zero, `tolerated` can only arise from a
multi-guide change, so the binary task stays entangled with measurement depth, and the clean fix is an
`undetermined` defined by something independent of guide count (D-051, stated in the box). An editing-
propensity model is that something.

**The second deliverable, and the one the backlog names: an apoptosis route bank, curated from primary
sources before any hypothetical route is generated.** A route is only useful if every step names a
molecule. The shape required, using the one gene where all three tasks can be posed on the same protein
(BRCA1, essential in HAP1, carrying activity, BARD1-binding and localisation assays, D-048): the change
weakens BRCA1's binding to BARD1 → the BRCA1–BARD1 pair is what holds BRCA1 in the nucleus and makes it
an active ubiquitin ligase → homologous recombination repair of double-strand breaks fails → breaks
persist and replication forks collapse → damage-sensing kinases phosphorylate p53 → p53 raises the
BH3-only proteins PUMA and NOXA → those free BAX and BAK → BAX and BAK oligomerise in the outer
mitochondrial membrane and open pores → cytochrome c leaves the mitochondrion → it assembles the
apoptosome with APAF1, which activates caspase-9, which activates caspase-3 → the cell dismantles
itself. Each arrow is a claim with a primary source and a read-method tag, and each route carries a
**cell-line switch**: which of our five lines can actually run it. That switch is the queen's first job
and it must come from primary records, not from memory — the p53 status and BCL2-family status of HAP1,
MELJUSO, OVCAR8, HA1E and A375, each cited. A route that requires p53 in a line that has none is not a
route in that line, and that single fact is the kind of thing no other track can supply.

**First three queen-level questions.** (1) Verify the three editing-propensity inputs from the BE3 and
BE4 primary papers, tagging each read, and report honestly if the window position and motif preference
are not stated in the form we need — a source with no field for a fact is silent on it, not evidence
against it. (2) Curate the known apoptosis routes first, from primary sources, before generating a
single hypothetical one (BACKLOG.md). (3) Establish each of the five cell lines' p53 and BCL2-family
status from primary records, since the route bank is worthless without the switch.

---

## The hand-offs, so the tracks compose instead of overlapping

Three deliberate dependencies, each one a place where a track uses another's output as an *input* and
says so, rather than rebuilding it:

- **Track 1 → Track 3.** Track 1 supplies the deaminase's chemical preference — why a cytosine with a
  thymine before it is a better substrate — as an input to Track 3's editing-propensity model. Track 3
  does not re-derive the chemistry; Track 1 does not touch the guide table.
- **Track 2 → Track 1.** Track 2 supplies the family's verdict on the *unreachable* substitutions, which
  Track 1 uses to check whether its physics rules extrapolate off the 26 reachable ones. If the physics
  rule and the family disagree on an unreachable substitution, nothing in our box can settle it, and
  that must be declared as an unfalsifiable region rather than quietly scored.
- **Track 3 → Track 2 and Track 1.** Track 3 supplies the scorable-row mask. Both other tracks report
  their numbers twice: over all rows, and over rows Track 3 says were probably edited. The difference
  between those two numbers is a measurement of how much of each track's score was contaminated
  negatives, and it is a result in its own right.

**The input register is mandatory.** Each track keeps, in its own folder, a list of every input it used.
A disagreement between two tracks is information only if they do not share the input that produced it.
All three will reach for predicted structures, UniProt annotation and the same screen table; where they
do, say so, because two estimates built the same way are one estimate (D-034's rule, and the reason
D-030's ceiling is trusted is that two sessions reached +0.441 and +0.462 by different implementations).

---

## Where the three are allowed to contradict each other, and why that is the whole point

A single score cannot tell a good agent from a lucky one here. The pooled ceiling is MCC +0.441, the
baseline is +0.091, a vanilla agent inside the box scored 0.0268 while producing the best finding of the
project (D-047, D-045), and an agent that ran no experiment at all once scored 0.30 (D-013). Those four
numbers together say that the score is nearly uninformative on its own. **A vote pattern is a second
readout, and it is free.** Five named disagreement cells, each diagnostic of something specific:

**Cell 1. Buried polar introduction at a position the family does not conserve.** Physics says fatal: a
polar group buried away from water pays a desolvation cost, and buried polar introduction is enriched
2.29x among fatal missense changes (D-306 via D-036). Evolution says tolerated: the position varies
freely across the family. Exactly one of two things is wrong, and the disagreement names which. Either
the burial call is wrong — usually because the structure is predicted and that residue's pLDDT is low or
it sits in a disordered segment — or the alignment is too shallow or has pulled in paralogues with a
different packing. Both are checkable in one query. This is the most valuable disagreement because it
is the one that audits an input rather than a conclusion.

**Cell 2. An invariant residue, a chemically mild substitution, and no route to death.** Evolution says
fatal, physics says benign, network says the loss cannot kill *this* cell. Evolution measures selection
on a whole organism over hundreds of millions of years; our readout measures proliferation of one
cancer line over a screen. A residue can be invariant because it matters for a function this cell line
does not need, and that is the commonest honest reason a well-reasoned prediction is wrong in this box.
Only Track 3 can supply the veto, and only because essentiality is line-specific (D-016).

**Cell 3. Network says fatal, the other two say nothing, and the signal is flat within the gene.** This
is the gene-reputation shortcut reappearing for the third time (D-013 at the gene level, D-023 at the
label level). It is caught mechanically: subtract Track 3's per-gene mean and see whether anything is
left. If nothing is left, Track 3 contributed gene essentiality, the pooled number will look good, and
the per-protein number — which is the headline (D-013) — will be worthless.

**Cell 4. All three agree the change is not fatal, for incompatible reasons.** Physics says tolerated,
evolution says tolerated, and Track 3's editing model says the edit probably never happened. The
agreement is the trap: counted as a true negative this row inflates every score, when the honest
handling is to mark it *undetermined* and remove it from scoring (D-045 point 3, D-051). **Agreement
reached by three different routes to three different meanings is the most dangerous output in the whole
design**, and the only reason we will see it is that each track had to log its reason separately.

**Cell 5. A substitution our assay can never make.** All three tracks can score it; our data can never
check it, for 354 of 380 substitutions (D-015 addendum). A disagreement here is permanently unresolved
in this box, and it is declared as an unfalsifiable region of the prediction space rather than scored.
Saying so is worth more than a number, because it is the honest statement of what the box can and
cannot test — which is what this project's whole audit history has been about.

**Two operational consequences, which is how the disagreement earns its place.** First, disagreement is
a free abstention rule: because MCC is scored at a fixed fatal budget, moving the budget off split rows
onto rows where all three agree raises the score with no new biology. Second, disagreement tells the
agent **what to buy**. The priced menu exists precisely so the budget buys different *kinds* of
evidence — another cell line for breadth, another guide for reliability, an assay for mechanism (D-043,
D-044) — and a track split names which kind to buy: cell 1 says buy an assay, cell 2 says buy a second
cell line, cell 4 says buy a second guide. That is a measurable difference in experimental design rather
than in recall, which is the thing this box has never yet been able to measure.

---

## The three cross-pollination lenses, each with the mechanism that must transfer

One lens per track, assigned as a cycle so every track is read by exactly one other: Track 1's king
reads Track 3, Track 2's king reads Track 1, Track 3's king reads Track 2. HIERARCHY.md's rule governs:
name the **mechanism**, not the metaphor. Each lens below states the mechanism, what it should produce
when applied, and what would count as the lens failing — so a later agent can be held to it.

### Lens 1 — Track 1's king reads Track 3's work through insurance underwriting

**The mechanism that must transfer: credibility weighting.** An insurer pricing one factory's fire cover
has two numbers — that factory's own loss history, and the average for its class — and the actuarial
answer is neither. It is a weighted blend, where the weight on the factory's own history rises with its
*exposure*: how many factory-years actually sit behind that history. With one year of data the price is
nearly the class average; with fifty it is nearly the factory's own. The weight is computed from how
much of the total variation is between factories versus within them, which is exactly the quantity this
project has already measured: pooled label reliability is 0.636, between-gene variance accounts for
23.4% of the total, and per-gene reliability runs from 0.009 to 0.946 (D-030, D-308 via D-030).

**What it should produce.** Track 3 hands over per-change measurements of wildly unequal depth — 84% of
changes rest on a single guide, and two guides on the same change differ by 0.349 LFC on average
against control standard deviations of 0.34 to 0.45 (D-030). Underwriting says: do not threshold those
raw values and do not discard the shallow ones. Shrink each change's measured value toward the class
prior, where the class is defined by Track 1's own physics (burial band × substitution type) and the
shrinkage weight comes from that gene's measured reliability. The second transfer is **exposure as a
separate quantity from loss**: an insurer never confuses "no claims" with "not insured", and tracks
exposure-years explicitly. That is precisely the one-sided-data problem (D-045), and underwriting's
answer is to carry exposure as its own field rather than inferring it from the outcome.

**What would count as the lens failing.** If the blended estimate's within-gene performance is no better
than the raw value's, the lens contributed nothing. Credibility weighting is scored within gene, never
pooled, because shrinking toward a per-gene mean would itself import gene reputation (cell 3 above).

### Lens 2 — Track 2's king reads Track 1's work through the law of evidence

**The mechanism that must transfer: the rule against hearsay, with its business-records exception, plus
authentication.** A court does not weigh evidence only by how persuasive it sounds; it first asks how it
was obtained. A statement repeated through intermediaries is excluded, because each retelling can change
it and the original speaker cannot be questioned — unless the record was made at the time, in the
regular course of business, by someone with a duty to record accurately, in which case it comes in with
its provenance attached. Separately, a document must be *authenticated*: shown to be what it claims to
be, through an unbroken chain of custody. The transfer is not "be rigorous". It is the specific operation
of **grading a claim by its chain rather than by its content**, which is already this project's
read-method rule (FULL, PART, SCAN, ABSTRACT, SUMMARY, SECONDHAND, NOT-OPENED) applied to computed
quantities instead of to papers.

**What it should produce.** Track 1's rule chart will rest on predicted structures and published
chemical scales. Under this lens, a physics score computed from a predicted structure built from an
alignment is three retellings of one alignment, and two such scores agreeing is **one witness speaking
twice** — the formal version of D-034's rule, and the reason D-030's ceiling is believed (two sessions,
different implementations, +0.441 and +0.462). The second product is a *best-evidence* demand: where a
published scale is used, cite the record that established it, not a review that quotes it. The third is
authentication, which has a concrete target here: our positions follow four non-canonical isoforms
(BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396), and a structure fetched under
the canonical accession is an unauthenticated document that will silently shift every residue number.

**What would count as the lens failing.** If the exercise produces a document that merely restates
"cite your sources", it failed. The required output is a chain-of-custody table for every input in Track
1's chart, with at least one input reclassified as hearsay — that is, found to be a retelling of another
input already in the table.

### Lens 3 — Track 3's king reads Track 2's work through epidemiology

**The mechanism that must transfer: ascertainment bias and the test-negative design.** When a case is
counted only if somebody tested, the measured rate is the true rate multiplied by how much testing
happened, and the two cannot be separated from the case counts alone. Epidemiology's fix is structural
rather than statistical: the test-negative design draws both cases and controls from the population that
*presented and was tested*, so the testing term appears in both groups and cancels. The general
principle is that the analysis set is defined by **who was measured**, never by **who showed an
outcome**.

**What it should produce.** Track 2's conservation and functional-site claims will be validated against
variant databases, and those databases are ascertainment-biased in exactly this way: variants are
deposited because someone sequenced a patient and someone judged the variant worth depositing. The
measured consequence in our own data is stark — 82.2% of the 129 pathogenic overlaps are stop-gains
against 0.0% of the 50 benign ones (D-204) — so "our conservation score agrees with the clinical
archive" is a statement about variant type and deposition practice. The test-negative transfer gives the
fix: compare pathogenic against benign *within* one variant type, one gene and one cell line, because
three confounds must be held off at once and holding off one at a time produced two opposite significant
results from the same rows (D-204). The same mechanism, applied back to Track 3's own data, is the
`undetermined` label: a near-zero log fold change is an untested individual, not a healthy one.

**What would count as the lens failing.** If the review ends with "the databases are biased", it failed.
The required output is a redefined analysis set for Track 2's validation — stated as a rule about which
rows are admitted, with its denominators — and the before-and-after numbers on both sets.

---

## The honest risk list: how each track will most likely fool itself

Nine confident conclusions were retracted in this project in a single day, and not one pooled result
fell; every correction was a per-gene claim (D-040). The retractions were: a cross-gene task that scored
gene reputation (D-013); a physics bar of +0.120 that was largely a stop-gain detector (D-023); a
ClinVar agreement statistic that was a variant-type comparison, and its own reversal, which was a second
composition confound running the other way (D-204); a BRCA2 assay agreement of "5 of 5" taken from a
table listing only non-functional variants, which is selection on the outcome being tested (D-028); a
YAP1 physics MCC of +0.586 reported as third-best of 135 pairs, from a gene with 3 fatal calls in 150
replicate pairs (D-308); intermediate "63% and 95% of ceiling" figures computed from per-pair ceilings
that are not estimable (D-308); the retraction of CUL3 and POLR1C (D-034); the "anti-correlated axes"
framing, where intersecting five filters each passing at about 28% yields about 1.5 genes by arithmetic
(D-036); and every gene exclusion either stream proposed, all of which rested on arbitrary constants
correlated with protein length at +0.844 plus an assumption that a zero speaks for itself (D-038,
D-040). Each track inherits the subset it is most exposed to.

### Track 1's most likely self-deception: a geometry rule that is really a stop-gain or length detector

The failure mode, concretely: Track 1 adds the backbone-rotation term, the pooled MCC rises, and the
rise is stop-gains. The stop-gain fraction of the *fatal* set correlates with per-pair physics MCC at
rho +0.567 while the stop-gain fraction of *all* changes correlates at +0.035 — so the confound is
invisible unless you split by variant type, and removing stop-gains collapses the dependence to -0.067
(D-023). The second form is length: every per-gene criterion this project built turned out to be
downstream of protein length, which correlates +0.844 with fatal-pair count, because a long protein
offers more targetable residues, which gives more replicated changes, which is what makes anything
measurable (D-038). A glycine or proline rule will fire more often in long multi-domain proteins. The
third form is the YAP1 trap: quoting the best per-pair score out of 135 pairs without checking that the
pair has any reproducible signal at all (+0.586 from 3 fatal calls, withdrawn, D-308). The fourth is the
unswept constant — a positive-phi cut-off, an RSA threshold, a pLDDT floor — chosen once and never
varied, which is exactly how the fatal-pair gate became the most load-bearing number in the design
(D-038).
**Standing guards.** Every Track 1 number is missense-only and reported with the gate that produced it,
because looser gates lower the bar (mean missense MCC 0.057 / 0.091 / 0.097 / 0.075 across gate
settings; +0.091 is the 5-fatal/20-total setting, D-038). No per-pair maximum is quoted without that
pair's fatal-call count beside it. Every constant is swept before the number is reported, and the sweep
is published with it.

### Track 2's most likely self-deception: one witness speaking twice, and a table filtered on the answer

The failure mode, concretely: a conservation score and a structure-derived score, both built from the
same multiple sequence alignment, agree, and the agreement is written up as corroboration. It is one
estimate (D-034's rule). The second form is validation against a clinical archive, which is measured to
be a variant-type comparison here, and which produced two **opposite** significant results from the same
data depending on which single confound was controlled (D-204). The third is selection on the outcome:
taking a paper's table of non-functional variants and reporting agreement, when the table was filtered
on functionality — the exact shape of the withdrawn "5 of 5" (D-028). The fourth, specific to this
track, is the shallow-alignment zero: reporting "this position is not conserved" from an alignment with
too few effective sequences for non-conservation to be detectable, which is the alignment-space version
of the seven genes whose zeros had no power (D-040, D-213).
**Standing guards.** Name the shared upstream input for every pair of agreeing signals before calling it
corroboration. Validate missense-only, within gene, within cell line. Never use a table that was
filtered on the variable being tested, and say how the rows were chosen (D-028's extension of D-024's
standing check). Report every conservation claim with its effective sequence count.

### Track 3's most likely self-deception: a zero with no power, and an enrichment that is composition

The failure mode, concretely: Track 3 looks for a route from a protein to apoptosis, finds none in the
databases it queried, and writes "no route exists". Our own history says what that is worth: seven genes
showed zero fatal calls and not one had the sample size for the zero to mean anything, with PEX10 — the
last surviving exclusion in the panel — missing significance by **one** change at P(zero) = 0.0509
(D-040, D-213). A pathway database's silence is the same kind of zero, and a source with no field for a
fact is silent on it rather than evidence against it. The second form is the enrichment whose background
is not matched: gene sets differ in protein length, expression level and how much attention they have
received, and unmatched enrichment is the composition confound that produced two opposite significant
ClinVar answers (D-204). The third is the near-empty-intersection trap: filter on five criteria that each
pass at about 28% and you get about 1.5 genes by arithmetic, which this project read as "the panel's good
properties are mutually exclusive" before testing it and finding mean pairwise phi of -0.041, i.e. no
systematic association at all (D-036). The fourth, and the one most specific to this track, is the
gene-reputation leak of cell 3: a network score that is flat within a gene looks excellent pooled and
discovers nothing.
**Standing guards.** Every negative carries its power calculation and the measure that produced it, and
names what that measure would miss. Every enrichment carries its background, matched on length and
measurement count first. Every intersection of filters is compared against what independence predicts
before it is interpreted. Every Track 3 score is reported with its per-gene mean removed.

### The risk all three share: three tracks reaching for the same input

All three will want predicted structures, UniProt annotation and the same screen table. If they share
them undeclared, the three-way vote is one vote counted three times, and the disagreement analysis above
becomes theatre. Hence the input register, and hence this rule: **a disagreement counts as information
only when the two tracks do not share the input that produced it.** This is D-034's rule promoted from a
check to an architecture.

---

## Sequencing: what can start now, and what is blocked

**Nothing here requires the validation box to exist.** `ffff-val` is unbuilt and blocks *skill tuning*
(BACKLOG.md), but all three tracks' first units are curation and computation against already-curated
panel-wide data: `features/residue_features.csv` and `features/residue_annotation.csv` exist, and the
physics baseline and its drivers are already measured (`features/baseline_results.md`). So Track 1 can
count its glycine and proline rows today, Track 2 can settle the model-or-proxy question and the
alignment sources today, and Track 3 can curate the route bank and read the two base-editor papers
today. The box is needed only to *score a skill as a tool*, which is the step after.

**The split is absolute.** Every track develops, tunes and compares on the validation box. `ffff-proto5`
is touched once, at the end, and every run against it is recorded in `runs/` with its date, so a second
look is visible rather than hidden (HIERARCHY.md). Reading proto5's `private/` while developing a skill
voids the skill. Each skill's own notes state which box it was tuned on, and each reports **both** its
validation score and its single test score, because the gap between them measures how much of the skill
was the gene set rather than the biology.

**Every deliverable carries four things** (HIERARCHY.md): a file under `aiscientist/skills/` that runs;
an adapter the harness can call so the box's agent can use it as a tool; a statement of what it is
grounded in **and what it is not able to say**; and a measured score against the +0.441 pooled ceiling,
labelled pooled.

---

## What a reader can now do that they could not before

Decide, for any piece of work proposed on this project, which track owns it and which track must not
touch it. Predict where the three will contradict each other, and read that contradiction as a
diagnosis of a named input rather than as noise. Hold a king to a specific transferable mechanism —
credibility weighting, chain of custody, ascertainment — rather than to an analogy. And recognise each
track's characteristic self-deception early, because every one of them has already happened once in
this project and is written down above with the entry that retracted it.
