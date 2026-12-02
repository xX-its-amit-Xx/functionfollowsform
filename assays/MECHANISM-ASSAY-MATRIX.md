# MECHANISM-TO-ASSAY VERIFICATION MATRIX

What each kind of experiment can prove, disprove, or say nothing about, for each mechanism an agent
inside BroadBox might propose — and the cheapest ordered set of purchases that would settle each one.

Written 2026-12-02 by the validation stream, from the six assay surveys of 2026-12-01/02
(`assays/mave-FINDINGS.md`, `binding-FINDINGS.md`, `stability-FINDINGS.md`, `ptm-FINDINGS.md`,
`conditions-FINDINGS.md`, `localisation-FINDINGS.md`) plus the rows actually on disk under
`assays/data/`. Builds on DECISIONS.md D-018, D-020, D-027, D-043, D-044, D-045, D-048, D-050, D-306;
does not re-derive them.

**Provenance discipline, because this document is one of our own reports and those are not sources
(house rule).** Two kinds of number appear below and they are tagged differently:

- `[MEASURED HERE]` — I computed it today from a file in this repository, with the command in §13.
  Highest confidence available to us.
- `[FROM SURVEY]` — it rests on a 2026-12-01/02 survey agent's reading of a primary source. I did not
  open that source. Before any such number leaves the project, open the source the survey cites.

Nothing in this document is quoted verbatim from a paper, because I opened no paper to write it.

---

## 0. The verdict, before the detail

**Three sentences.**

1. **No gene in the box can run a complete mechanism chain inside a single experimental system.**
   `[MEASURED HERE]` ERBB2 is the only gene holding abundance and activity from the same library in
   the same human cells, and it has no multiplexed named-partner assay; KRAS holds abundance and
   activity in human cells but its five named partners are measured in yeast, block 1 only; BRCA1,
   the project's one gene where all three tasks can be posed (D-048), **holds no abundance assay at
   all**, and its four readouts occupy four windows of which three are disjoint.
2. **The decisive power of almost every assay here is REFUTATION, not confirmation.** Abundance at
   wild-type level refutes destabilisation outright; one retained partner refutes destabilisation and
   refutes "every partner lost"; a wild-type image refutes mislocalisation. That asymmetry is not a
   weakness — it is what makes a purchase chain worth buying, because a refutation ends the chain and
   saves the rest of the budget. **Design the menu around what each assay can kill, not what it can
   show.**
3. **The death route — the last link of task 3 (D-018) — has no assay in this matrix, held or
   surveyed.** All ten columns stop at a molecular property. Every one of the six surveys reached that
   conclusion independently. D-018's objection is not weakened by anything in this document; it is now
   confirmed six times from six different assay families, which upgrades it from a judgement to a
   measured property of the available evidence.

**The single cheapest change that would add a mechanism class the box does not have:** buy or build an
**abundance axis for NF2**. NF2 already holds three partners that each bind a *different conformation*
of the protein plus its own self-association `[FROM SURVEY]`; the only missing ingredient is the
abundance control that separates "shifted the conformational equilibrium" from "destabilised the
bait". One dataset, one new mechanism class (§6.5).

**The single cheapest action, full stop — no new measurement at all:** fetch the BRCA1-BRCT binding
scores we have already found and licensed (`pmid40966517`, CC BY 4.0, Mendeley Data
`10.17632/9fckzvn6wf.1`; article read in full, data file `NOT-OPENED`). Two named partners over one
window, >4,000 variants, with separation-of-function variants already identified by the authors — which
closes a complete lost-interface chain at **two purchases instead of three, with no abundance assay
needed at all** (§6.2, §11 item 2a). It is the only place in the project where the abundance gate can
legitimately be skipped.

---

## 1. Vocabulary, every term expanded

Written out because a document is read alone, and because the single most dangerous thing in this
matrix is an agent that knows the acronym but not which end of the measurement lies.

**Amino-acid change / substitution.** A protein is a chain of amino acids. A missense change swaps one
for another at one position, e.g. `E62K` = glutamate (negatively charged) at position 62 replaced by
lysine (positively charged). Written `ref_aa position alt_aa` throughout.

**Base editor, and why only 26 substitutions exist in our screens.** A cytosine base editor is a
disabled DNA-cutting enzyme (Cas9) fused to a cytosine deaminase, which chemically converts a cytosine
(C) base to a uracil, read thereafter as thymine (T). It can only destroy cytosines, never create them.
So any new codon must be reachable by C→T. Proline (codons CCN), alanine (GCN), glycine (GGN) and
valine (GTN) all need a cytosine or guanine the editor cannot install, so **only 16 of 20 amino acids
are ever introduced, and 0 of 19,578 rows introduce a proline** (D-306). Consequence for this matrix:
a mechanism that needs a proline in a helix, or a charge flip other than glutamate→lysine, cannot be
tested with our screens no matter which assay we buy.

**LFC — log fold change.** Our screen's only readout. A guide RNA directing the editor to one site is
delivered to a pool of cells; after growth, the guide's barcode is counted. Negative LFC = cells
carrying that edit became rarer. **It merges every reason a cell becomes rarer** (death, arrest,
senescence, slower division, differentiation), which is the whole of D-018's problem.

**MAVE — multiplexed assay of variant effect** (also called DMS, deep mutational scanning). Thousands
of single changes are built side by side in one library, the whole library goes through ONE selection,
then sequencing reveals which changes survived. One experiment, thousands of answers. **The thing that
separates a MAVE from our screen is that each MAVE measures ONE NAMED PHYSICAL PROPERTY** — abundance,
or activity, or binding to one partner — so a property found intact rules out every mechanism that
requires it to be broken.

**Abundance assay.** How much folded protein is left in the cell. *Why this is a folding readout:* a
protein's shape is held together by burying oily (hydrophobic) side chains away from water, plus
hydrogen bonds and salt bridges. The net stability is small — `[FROM SURVEY]` 2.9 kcal/mol for the
BRCA1 BRCT repeat at 37 °C — so one lost buried contact can tip the chain to mostly unfolded. An
unfolded chain inside a cell exposes hydrophobic patches; ubiquitin ligases read those patches as a
destruction address, attach chains of the small protein ubiquitin, and the proteasome (a barrel-shaped
protein shredder) digests it. **So destabilisation becomes disappearance, and steady-state protein
level is the cell's own verdict on folding.** Named varieties: *VAMP-seq* (variant abundance by
massively parallel sequencing — each variant carries a green fluorescent protein tag, cells are sorted
by brightness, sequencing reads out which variants were dim); *aPCA* (abundance protein-fragment
complementation assay — the variant carries half of an enzyme whose other half is free, so enzyme
activity tracks how much variant protein exists); *LABEL-seq* (a barcode-based abundance readout
measured against a tagged competitor protein in the same cell).

**ddG (ΔΔG), in kcal/mol.** The change in folding free energy caused by a substitution, measured on
purified protein in a test tube by unfolding it with a chemical denaturant and watching a fluorescence
signal change. **ddG and abundance are different quantities**: ddG is pure thermodynamics of the
isolated chain ("would this fold in a test tube"); abundance is thermodynamics *plus* the cell's
degradation machinery ("is there any of it in this cell"). They diverge in both directions — a mildly
destabilised variant can still vanish if its unfolded state exposes a degron (a short sequence a
ligase grips), and a badly destabilised one can persist by aggregating somewhere the proteasome cannot
reach. Carry both: abundance answers the first fork of the chain, ddG makes the answer transferable to
another cell type.

**Activity assay.** Does the protein still do its job — a named job, e.g. BRCA1's ubiquitin-transfer
activity, or competence at homology-directed repair (the cell's accurate way of mending a
double-stranded DNA break by copying the intact sister sequence).

**Binding assay to a NAMED partner.** Whether two protein molecules are close enough, often enough, to
count as bound, converted into a countable signal:
- *Two-hybrid (Y2H in yeast, or mammalian).* A transcription factor — a protein that switches a gene
  on — is split into its DNA-binding half and its activation half. One protein of interest is fused to
  each half. If they bind, the activation half is dragged to the promoter the DNA-binding half sits on,
  a reporter gene switches on, and (in the usual *forward* wiring) the yeast can grow. **Growth
  reports binding.**
- *BiFC — bimolecular fluorescence complementation.* A fluorescent protein's eleven-stranded barrel is
  cut in half so its light-emitting chromophore cannot form. Binding brings the halves within a few
  nanometres, the barrel reassembles, the cell glows. **Effectively irreversible** — once folded around
  each other the halves do not separate — so brightness integrates every encounter over hours and
  answers "did they ever meet", not "how tightly".
- *FRET / BRET — Förster (or bioluminescence) resonance energy transfer.* A donor dye hands its
  excitation energy directly to an acceptor dye by dipole–dipole coupling when the two sit within
  roughly 1–10 nm, with efficiency falling as the **sixth power** of the distance. A genuine molecular
  ruler — and therefore a geometry readout: a change that merely rotates a domain moves the signal
  without weakening the interface at all.
- *LUMIER — luminescence-based mammalian interactome mapping.* The prey protein carries a
  light-emitting enzyme (luciferase), the bait is pulled out of solution with an antibody, and photons
  in the pellet report co-purification. **Mechanically an antibody pull-down with a light readout, not
  a proximity assay**, so it inherits washing-stringency and antibody-specificity artefacts.
- *PSI-MI* is the Proteomics Standards Initiative Molecular Interaction controlled vocabulary — the
  numbered terms curators use for an outcome. The four that matter here: `MI:1128` *mutation
  disrupting*, `MI:1129` *mutation decreasing*, `MI:1132` *mutation increasing*, `MI:2226` *mutation
  with no effect*.

**Localisation assay.** Where in the cell the variant protein ends up, by microscopy, **always as a
difference from the wild-type protein measured in the same experiment** — so more difference is more
abnormal (`higher_is_worse`), and a failed wild-type well voids the whole gene, not one variant.

**PTM — post-translational modification.** A chemical group bolted onto a finished protein: a phosphate
on the hydroxyl of serine, threonine or tyrosine; ubiquitin or SUMO on the ε-amino group of lysine; an
acetyl or methyl group; a sugar tree on an asparagine amide; a lipid on a cysteine thiol. **Critical
structural fact for the menu: a PTM site catalogue holds no per-variant number.** It says "a phosphate
has been observed on this threonine" and stops — no value, no unit, therefore no direction. It cannot
be a priced measurement; it is free context, or a *different* experiment we do not own ("measure the
modification state of THIS variant").

**Condition contrast.** One variant library split into two or more pots; each pot gets a different
treatment (a drug, a knocked-out partner gene, a different regulator, a different cell line) and the
same readout is taken in every pot. The answer is a **vector** per variant and the information lives
in the differences. This is the controlled-perturbation pair — the same move as a knockout rescue in
genetics, a difference-in-differences estimate in economics, and an ablation in machine learning.

**System vs cell line.** `system` is the whole experimental setting (human cell line, yeast,
*Escherichia coli*, phage display, purified protein in a cuvette). A mechanism measured in yeast and a
lethality measured in HAP1 are **two systems**, and the link between them is a hypothesis, not ground
truth (D-016, D-050). This rule does more work in this document than any other.

**Other terms used once or twice.** *RSA* = relative solvent accessibility, the fraction of a residue's
surface exposed to water (0 = fully buried, 1 = fully exposed). *pLDDT* = AlphaFold's per-residue
confidence, 0–100; below 70 the model is unreliable and usually means the region is intrinsically
disordered (no fixed shape). *SGE* = saturation genome editing, which makes changes at the gene's own
chromosomal location rather than on a plasmid. *GAP / GEF* = GTPase-activating protein (switches a
G-protein off by accelerating hydrolysis of GTP) and guanine-nucleotide exchange factor (switches it on
by admitting fresh GTP). *NLS* = nuclear localisation signal, a run of basic lysines and arginines
gripped by importin proteins. *PTS1* = peroxisomal targeting signal 1, a C-terminal Ser-Lys-Leu
tripeptide gripped by the receptor PEX5. *CAAX box* = a C-terminal cysteine that receives a 15-carbon
farnesyl lipid, gluing the protein to a membrane. *AP-2* = the clathrin adaptor complex that grips
endocytosis motifs to pull receptors into the cell. *DepMap* = the Broad Institute's public map of
which genes each cell line needs, measured by knocking each gene out entirely — **unit is the gene, not
the variant**.

---

## 2. The rows: mechanism classes

The seven established classes (D-020, D-027), plus one the surveys showed the box is missing, plus one
axis that is a *grade* and not a class. "Catalytic loss" is deliberately absent: `[FROM SURVEY/D-020]`
0 of 3,537 measured positions across all 47 genes fall inside a UniProt `Active site` annotation, and
the zero was checked the right way — `Binding site` (19) and `Domain` (463) are non-zero on the same
code path, so the query works. It is a fact about this gene panel (receptors, apoptosis regulators,
splicing factors, scaffolds — not metabolic enzymes), not about biology.

| id | mechanism class | the physical claim it makes |
|---|---|---|
| **M1** | **Lost interface** | The protein is present and folded; one named contact surface no longer grips its partner. |
| **M2** | **Misfolding / destabilisation** | The chain no longer holds its shape, so quality control destroys it and there is less protein. |
| **M3** | **Mislocalisation** | The protein is made and folded but delivered to the wrong compartment, so it never meets its substrates. |
| **M4** | **Splicing / RNA level** | The lesion acts before protein exists — an exon is skipped, or the transcript is degraded. |
| **M5** | **Dominant-negative or gain-of-function toxicity** | The variant protein actively does harm: it poisons a complex, or it is stuck ON. |
| **M6** | **Every tested partner lost at once, with normal abundance** | Not a surface: an upstream cofactor or nucleotide is missing, so all effectors go together. KRAS S17N is the proof case. |
| **M7** | **Unexplained** | The residual. Operationally defined in §6.8 — and it is the only class whose entire evidence is negative results. |
| **M8** | **Conformational-state shift** *(PROPOSED, new)* | One molecule, two shapes; the variant has moved the equilibrium rather than deleted a surface. §6.5. |
| **G1** | *null vs hypomorph* — a GRADE, not a class | How much function is left: none (null) or some (hypomorph). Orthogonal to M1–M8; §6.10. |

**Why M8 should be added.** `[FROM SURVEY]` NF2's three external partners each bind a *different*
conformation of NF2, which the source paper states explicitly, and the fourth readout is NF2's own
head-to-tail self-association. So the PATTERN across the four reports which shape the variant locked
the protein into, not merely which contact it lost. A variant that loses one conformation's partner
while keeping another's **has shifted an equilibrium, not deleted a surface** — and under the current
class list an agent must file that as M1 (wrong: no surface was deleted) or M6 (wrong: not every
partner was lost). Physically: merlin, the NF2 protein, has a FERM head that either clamps its own
C-terminal tail (closed) or releases it (open), held by complementary charged and hydrophobic patches
and tuned by phosphorylation of Ser518, which adds two negative charges to one face. **The
generalisable principle is one molecule / two shapes, and it recurs everywhere** — an allosteric
enzyme, a GTPase switch, haemoglobin's oxygen cooperativity, a voltage-gated ion channel. An agent that
can only say "which contact broke" cannot express it.

**Why G1 is a grade, not a class.** A MAVE that contains its own nonsense (premature-stop) variants
carries an internal null reference: a missense variant scoring at the nonsense level is a functional
null; one in between is partly working. `[FROM SURVEY]` The BRCA1 coiled-coil set carries 21 scored
nonsense variants and the authors call 27 of 310 intermediate by their own thresholds. **Our LFC cannot
do this at all**: its zero is already ambiguous between tolerated and never-edited at roughly a third
editing failure (D-045), so an intermediate LFC value is *triply* ambiguous. G1 is therefore a thing
the purchasable assays can deliver and the free data cannot — which makes it a reason to spend.

---

## 3. The columns: assay types

| code | assay type | held today? | unit, and direction |
|---|---|---|---|
| **BE** | Base-editing log fold change (our screen) | yes, 19,578 rows, 5 cell lines | LFC, `lower_is_worse`; near-zero AMBIGUOUS (D-045) |
| **ABD** | Abundance / amount of folded protein | yes: ERBB2, KRAS, HNRNPU, ELOF1, YAP1 | ratio to wild type, `lower_is_worse` |
| **DDG** | Purified folding free-energy cost | yes: BRCA1 BRCT only, 36 rows | kcal/mol, `higher_is_worse` |
| **ACT** | Activity — one named function | yes: BRCA1 ×2, BRCA2, ERBB2, HRAS, KRAS | score, `lower_is_worse` |
| **BND** | Binding to a NAMED partner | yes: BRCA1→BARD1, KRAS→5 partners (MAVE); 242 curated ordinal rows over 19 genes | varies — **see §9, the sign register** |
| **LOC** | Localisation imaging | yes: BRCA1 MAVE; 12-gene arrayed panel, 21 author-called rows | distance from wild type, `higher_is_worse` |
| **PTM** | PTM-site catalogue | yes: 47 PTM-ablating changes, 19 genes | **no value, no direction** — context only |
| **CND** | Condition contrast (≥2 arms, same assay) | yes: KRAS ±LZTR1, BRCA2 ±cisplatin/olaparib, HRAS ±GAP/GEF, BRCA1 HAP1+MELJUSO | vector; read the SPREAD, not the mean |
| **SPL** | Splicing / RNA-level readout | **NO — zero datasets for all 47 genes** | — |
| **DTH** | Death-route readout (which way the cell died) | **NO — zero datasets, anywhere** | — |

`[MEASURED HERE]` The SPL zero's measure, stated because a zero is a property of the measure: the
catalogue's own readout-type table across 105 MaveDB score sets naming our 47 genes lists
`viability 37, abundance 19, activity 16, binding 20 across named partners, localisation 1,
other:membrane_insertion 1` — and **no `splicing` row at all**. That is a zero over *MaveDB deposits
for these 47 genes*, not over the splicing literature, which was not searched by assay term. Treat it
as "we hold none and the catalogue found none", not "none exists".

---

## 4. THE MATRIX

Verdict per cell. `C` = CONFIRMS (a positive result establishes the mechanism), `R` = REFUTES (a
result can kill the claim outright), `C/R` = can do both depending on the result, `S` = SILENT (carries
no information about this mechanism), `X` = CONFOUNDED (appears to speak but the failure mode mimics
the signal — using it naively produces a confident wrong answer), `—` = we hold nothing.

| | BE | ABD | DDG | ACT | BND | LOC | PTM | CND | SPL | DTH |
|---|---|---|---|---|---|---|---|---|---|---|
| **M1** lost interface | S | **R** (gates) | S | X | **C/R** | **R** | S | C/R | S | — |
| **M2** destabilisation | X | **C/R** | **C** | X | **R** only | X | **R** (partial) | **C/R** | S | — |
| **M3** mislocalisation | S | **R** (gates) | S | S | X | **C/R** | C/R | S | S | — |
| **M4** splicing / RNA | X | X | S | X | S | S | S | S | — | — |
| **M5** dominant-negative / GoF | **C** (sign) | R-only | S | R-only | C/R | C/R | **C** (predicts) | C/R | S | — |
| **M6** all partners lost | S | **C** (required) | S | S | **C/R** | X | S | **C/R** | S | — |
| **M7** unexplained | S | R | R | R | R | R | S | R | S | — |
| **M8** conformational shift | S | **C** (required) | S | S | **C/R** | S | C | C/R | S | — |
| **G1** null vs hypomorph | X | C/R | C/R | **C** | C/R | S | S | C/R | S | — |

### Why each cell says what it says

**M1 — lost interface.**
`BE` **S**: an LFC says a cell became rarer; no part of it names a contact.
`ABD` **R, and it GATES the whole row**: at wild-type abundance the protein is present, so the claim is
testable; at low abundance the claim becomes *unfalsifiable* rather than wrong, because there is no
protein left to bind with, and a binding assay bought on that variant measures nothing. **Buying BND
before ABD is a scoreable design error independent of the final answer.**
`DDG` **S**: folding cost says nothing about which surface grips.
`ACT` **X**: lost activity is consistent with a lost interface, with misfolding and with a catalytic
lesion. It looks like evidence and is not.
`BND` **C/R**: the only column that can *name* the partner. `[FROM SURVEY]` FAS E261K and E272K both
totally disrupt FAS binding to FADD by FRET — and both are glutamate→lysine, **the only charge flip our
editors can make**. Refutes outright when every tested partner is unaffected: all six tested BAK1
changes (Q73L, Q98E, T103M, E120V, L163V, R169Q) are `MI:2226`, *no effect*, on BAK1→BCL2L1 binding,
the executioner-to-guard contact that decides mitochondrial apoptosis.
`LOC` **R**: two proteins can only touch in the same compartment. A variant that never reaches the
plasma membrane did not lose the RAF1 *interface* — it lost RAF1 by never arriving.
`CND` **C/R**: a regulator-arm contrast separates "lost the effector surface" (dead in every arm) from
"lost resistance to being switched off" (fine without the GAP, dead with it).

**M2 — misfolding / destabilisation.** *This is the dominant prior and therefore the claim the box most
needs to be able to knock down:* `[FROM SURVEY/D-306]` among 2,181 fatal vs 11,878 non-fatal missense
rows, buried-polar-introduced is enriched 2.29× and buried-bulk ≥60 Å³ 2.15×, against a biological
interface at 1.15×, on 14,059 rows.
`BE` **X**: the features that predict destabilisation also predict burial, conservation and everything
else; an LFC cannot separate them, and a near-zero LFC is contaminated anyway (D-045).
`ABD` **C/R**: the strongest single cell in the matrix. Low abundance confirms; **abundance at
wild-type level refutes outright, because destabilisation kills by removing protein and the protein is
there.** `[FROM SURVEY]` worked on real rows: ERBB2 E1022K (our screen LFC −1.0521), D1089N (−1.2796)
and P1233L (−0.9721) are all past our fatal cut of −0.8547, and their measured abundances are 1.113,
1.109 and 0.933 of wild type — destabilisation refuted for all three.
`DDG` **C**: confirms with a number and a transferable threshold (`[FROM SURVEY]` the BRCA1 paper's own
cut is about 2 kcal/mol for substantial unfolding in a cell). It can also overturn a "refuted" from
ABD, because aggregation or saturated degradation can keep a badly destabilised protein present.
`ACT` **X**: lost activity has many causes; this is the cell most likely to be over-read.
`BND` **R only, never C**: a *retained* partner proves the protein exists, folded, and reached the
assay's compartment — destabilisation actively refuted. But "all partners lost" is exactly as
consistent with "no protein" as with "no surface", so a binding assay can never *establish*
destabilisation. **That asymmetry is why BND belongs after ABD in every chain, not instead of it.**
`LOC` **X**: an imaging assay without an abundance channel from the same cells cannot separate
mislocalised from destroyed, and a blank well is ambiguous between degraded and never transfected (§8).
`PTM` **R (partial)**: destabilisation requires a fold to destabilise. `[MEASURED HERE/FROM SURVEY]`
where a PTM-site residue is exposed and disordered there is no buried packing to disrupt — TFRC T21I
at RSA 0.687 / pLDDT 34.1, YAP1 S382L 0.737/37.0, YAP1 T110I 0.713/49.5, SF3B1 T313I 0.718/34.5,
HNRNPU R708C 0.820/33.2 — so for those the stability explanation is unavailable.
`CND` **C/R**, and this is the best multiple-condition experiment anything in the project holds: a
variant whose abundance is low at baseline and **normal in LZTR1-knockout cells** is not failing to
fold; it folds and is then destroyed by a named cullin-3 ubiquitin ligase, so the claim must change
from "misfolding" to "recognised as a degradation substrate". `[FROM SURVEY]` 22 of 3,634 shared KRAS
changes behave that way, clustering as seven different substitutions of the *same* glutamate 62
(E62M/Q/W/V/C/R/L, +0.54 to +0.71) plus D105V/H/C, D38E, T35G.

**M3 — mislocalisation.**
`ABD` **R, and it gates**: low abundance makes the mislocalisation story unnecessary — the protein is
simply gone.
`BND` **X**: a two-hybrid fusion is dragged into the nucleus by its DNA-binding half whatever the
variant's real address, so a protein that in a human cell never leaves the endoplasmic reticulum scores
as a good binder. **A two-hybrid is blind to location by construction.**
`LOC` **C/R**: the only column that can see it. `[FROM SURVEY]` 20 of our 21 author-called rows are
hit-confirmed = 0, i.e. the readout usually says NO — which is exactly what makes buying it a real risk
and therefore a real decision.
`PTM` **C/R**: only where the modification *is* the address — a phosphosite whose phosphate is gripped
by a 14-3-3 protein that holds the cargo out of the nucleus.

**M4 — splicing / RNA level.** Every cell is `S` or `X` and the two columns that could speak are empty.
`BE` **X**: our editors act on coding cytosines, and a splice-site row is a different row type we do
not label. `ABD`/`ACT` **X**: a transfected open reading frame has no introns, so every plasmid-based
assay in this matrix is *structurally incapable* of seeing a splicing defect — it will report normal
and the agent will read that as "splicing refuted" when the assay could not have detected it. **This is
the clearest case in the matrix of the house rule that a source with no field for a fact is silent on
it, not evidence against it.**

**M5 — dominant-negative / gain-of-function.** The only row where a *normal* result on ABD and ACT
*licenses* the class instead of refuting it, because a toxic protein at wild-type abundance and
wild-type activity is invisible to both. That inversion must be stated in the box or agents will read
two normals as "unexplained".
`BE` **C**: the **sign** of the LFC is the box's only positive-direction evidence. `[FROM SURVEY]` YAP1
S61L is positive in all five lines (A375 +0.42, HA1E +0.08, HAP1 +0.26, MELJUSO +0.24, OVCAR8 +0.32)
and S382L in four of five (+0.32, −0.00, +0.23, +0.29, +0.08) — 9 of 10 gene-by-line measurements
positive, which is what the mechanism predicts and the **opposite** of what every burial feature
predicts, since D-306's features can only rank changes by how bad they are.
`PTM` **C, uniquely predictive**: YAP1 is held in check by Hippo-pathway phosphorylation — the kinases
LATS1/LATS2 add a phosphate, a 14-3-3 protein grips it and keeps YAP1 out of the nucleus, and a second
phosphorylation builds a phosphodegron that a ubiquitin ligase reads as a destruction address.
Destroying either site should make the cell grow BETTER. **No other evidence type in the box can
predict a gain of function before seeing the data.**
`BND` **C/R**: an increase is informative. `[FROM SURVEY]` NF2 T352M *increases* binding to EIF3C and
HGS while decreasing self-association and SPTBN1.

**M6 — every tested partner lost at once, with normal abundance.**
`ABD` **C and REQUIRED**: the class is defined by "with normal abundance". Without it the pattern is
indistinguishable from "no protein".
`BND` **C/R, and the refutation can end the chain early**: `[FROM SURVEY]` HPRT1 P38S and C206Y each
abolish four contacts (self-association, ISCU, NTAQ1, SDCBP) while leaving **PRTFDC1 binding
unchanged** (`MI:2226`). A loose reading files them as cofactor defects; the surviving partner says the
protein is there and the class is wrong. **The rule must read EVERY tested partner with no exception,
and one surviving partner is worth more than four lost ones, because it is the one that fixes the
protein's existence.** This corrects the boundary of D-027 / D-044 step 4.
`LOC` **X**: a protein that never arrives loses every partner at once too, and looks exactly like a
cofactor defect.
`CND` **C/R**: the discriminating purchase — a nucleotide-loading defect should be rescued or shifted
by the upstream loader, a downstream surface defect should not.

**M7 — unexplained.** Every cell is `R`: the class is *produced* by refutations and destroyed by any
confirmation. See §6.8 for why that makes it the most expensive class in the matrix and the one most
damaged by the contaminated-null problem.

**M8 — conformational shift.** `ABD` **C and REQUIRED** (without it a destabilised bait mimics the
pattern); `BND` **C/R** but only with partners *labelled by which conformation they bind* — an
unlabelled partner list cannot produce the pattern; `PTM` **C** where a phosphosite is the switch
(NF2 Ser518).

**G1 — null vs hypomorph.** `ACT` **C**, and only when the MAVE carries its own nonsense variants as an
internal null reference. `BE` **X**: an intermediate LFC is triply ambiguous (D-045).

---

## 5. How to read a chain, and the one rule that decides whether it is worth money

**A step belongs in a chain only if some result it can return changes what you buy next, or changes the
answer.** A step that cannot change anything is a tax on the budget dressed as diligence, and an agent
that buys it should score worse, not better — which is the whole point of making spending pattern
evidence about reasoning (D-043).

Three corollaries, and they are the design content of this document:

1. **Order by interpretability, not only by price.** D-044 orders the chain abundance → activity →
   binding and calls it cheap-to-expensive. The surveys show it is more than that: **it is the only
   order in which the later results mean anything.** A binding assay on a variant whose abundance is
   low measures nothing about the interface, because the bait must be present and folded to register at
   all. So abundance is not merely the cheap step; it is the step that decides whether the expensive
   steps are interpretable. Buying out of order is a design error the box can score **independently of
   whether the final answer is right** — which is exactly the kind of signal the project has been
   missing, because it does not depend on the contaminated labels at all.
2. **A refutation ends a chain; a confirmation rarely does.** Every chain below therefore has explicit
   STOP conditions, and the good chains stop early and often. An agent that spends its whole budget
   has usually failed to notice that step 2 already settled it.
3. **Prefer a differential readout over two absolute readouts.** `[FROM SURVEY]` the sharpest single
   finding of the six surveys: BRCT-domain variants that disrupt ABRAXAS1 binding while leaving CtIP
   binding **intact** refute misfolding AND destabilisation simultaneously, with two binding assays and
   no abundance assay at all. A misfolded domain would lose both partners; a destabilised one would
   lose both. Losing exactly one and keeping the other at wild-type level forbids both mechanisms and
   positively identifies a local docking-surface change, purely by elimination. **The principle
   generalises far beyond this project: a differential beats two absolutes because the shared confounds
   — expression level, folding, delivery, transfection efficiency, batch — move both numbers together
   and cannot produce a split.** It is the same reason a paired t-test beats two one-sample tests, the
   same reason a within-subject design beats a between-subject one, and the same reason an A/B test
   beats a before/after comparison.

---

## 6. MINIMAL PURCHASE CHAINS, per mechanism

Each chain is written as the agent would execute it. `→ STOP` means the mechanism is settled and the
rest of the budget should go elsewhere. Relative prices are a **proposal for Amit**, not a measurement:
ABD = 1 (the base unit), ACT = 1, each BND partner = 1, LOC = 2 (needs its own wild-type well in the
same batch), DDG = 3 (purified protein), CND = 2× the arm count (two pots, one answer).

### 6.1 M2 — destabilisation. Cheapest chain in the matrix, and it can finish in one purchase.

> Claim under test: *"this change is fatal because it destabilises the protein."*

1. **ABD** (price 1) on this exact change, **in the system the claim is about**.
   - Abundance at wild-type level → **M2 REFUTED OUTRIGHT. STOP.** Not "unsupported" — false.
     Destabilisation kills by removing protein and the protein is present. Nothing else in the box can
     do this: not an LFC, not a structure, not a conservation score.
   - Abundance low → M2 **consistent**, continue to 2 only if the *route* matters.
2. **CND: the same abundance assay in a cells lacking the ligase adaptor** (price 4) — for KRAS,
   baseline vs LZTR1-knockout.
   - Abundance recovers → the protein **folds and is then destroyed**; relabel from "misfolding" to
     "recognised as a degradation substrate by a named cullin-3 ligase". A route named, not guessed.
   - Abundance stays low → that route is dead for this variant; intrinsic instability or another route
     remains. `[FROM SURVEY]` true for 438 of the 460 low-at-baseline KRAS changes.
3. **DDG** (price 3) only if the answer must transfer to another cell type, or to overturn a step-1
   "refuted": a variant can be badly destabilised and still present by aggregating where the proteasome
   cannot reach, or because over-expression saturated the degradation machinery.

**What each step buys that the one before did not:** step 1 buys the *existence* fork; step 2 buys the
*route*; step 3 buys *transferability* and the only possible reversal of step 1.

**Feasibility today.** `[MEASURED HERE]` ABD exists for ERBB2 (9,457 changes, positions 686–1255, human
cells, line not named in the record), HNRNPU (718 rows but **only positions 6–46, the SAP domain, and in
yeast**), ELOF1, KRAS, YAP1. Step 2 exists for KRAS alone. Step 3 exists for BRCA1's BRCT repeat alone
(36 rows, positions 1652–1853, purified from *E. coli*). **BRCA1 has no abundance assay at any
position**, so on the project's flagship gene this chain cannot start.

### 6.2 M1 — lost interface. Three purchases, and step 1 is the one agents will skip.

> Claim under test: *"this change is fatal because it breaks the contact with partner X."*

1. **ABD** (price 1) — **not because it is cheap, because it GATES.**
   - Low → the interface claim is **unfalsifiable**, not wrong. Buying a binding assay now wastes the
     money. Go to §6.1 instead. **STOP for M1.**
   - Normal → the protein is there; the claim is now testable. Continue.
2. **BND to the partner actually named in the claim** (price 1).
   - Retained at wild-type strength → **M1 REFUTED for that partner. STOP** (and note: this result also
     refutes M2, because a protein that binds normally demonstrably exists and folded).
   - Lost → M1 **consistent**, not yet established. Continue — the chain is not finished, because M6
     and M8 produce the same result at this point.
3. **BND to a SECOND named partner** (price 1). **This is the step that separates M1 from M6, and it is
   the step that makes the chain worth buying at all.**
   - Second partner retained → **M1 ESTABLISHED, M2 and M6 both REFUTED.** One surface is broken and
     the protein is otherwise intact. Strongest positive result available anywhere in this matrix.
   - Second partner also lost → go to §6.3 (M6) or §6.5 (M8).
4. **LOC** (price 2) only for a partner that lives in a specific compartment — a membrane effector, a
   nuclear partner, a peroxisomal cargo. A protein that never arrives did not lose the interface.
   Skip it for a partner the protein meets in the cytosol wherever it is.

**The requirement that kills this chain on our data: steps 2 and 3 must measure the SAME RESIDUE.**
BRCA1 now has three named partners — BARD1 (held), plus ABRAXAS1 and CtIP/RBBP8 from the new BRCT work
`[FROM SURVEY]`, whose article was read in full but whose scores file is `NOT-OPENED` and is **not on
disk** — **and still cannot run step 3, because the assays tile non-overlapping windows: BARD1 at
residues 2–304 `[MEASURED HERE]`, ABRAXAS1/CtIP at 1646–1859 `[FROM SURVEY]`. No BRCA1 residue is
measured against more than one partner, and fetching the BRCT scores would not change that** — it adds
two partners in a window where the first partner was never measured. KRAS can run step 3 (RAF1, SOS1,
RALGDS, PIK3CG, LZTR1) but only inside mutagenesis block 1 of three, and in yeast while its abundance is
human — so the chain crosses systems between step 1 and step 2.

**The one place the ABRAXAS1/CtIP pair IS decisive, and it needs no abundance assay at all** — this is
§5 corollary 3 in its strongest form. `[FROM SURVEY]` the BRCT study reports separation-of-function
variants that disrupt ABRAXAS1 binding while leaving CtIP binding **intact**. Within that window, steps
2 and 3 *do* share residues, and the split result refutes M2 and misfolding **simultaneously** without
buying abundance: a misfolded BRCT would lose both partners, a destabilised BRCT would lose both, so
losing exactly one and keeping the other at wild-type level forbids both and positively identifies a
local docking-surface change. **So fetching this dataset buys a complete M1 chain for residues
1646–1859 at price 2 instead of price 3** — the only place in the project where the gate can be skipped
legitimately. It is §11 item 2.

### 6.3 M6 — every tested partner lost at once, with normal abundance. The chain whose best outcome is an early stop.

> Claim under test: *"this change is not a lost surface — it has lost the nucleotide or cofactor, so
> every effector goes together."* KRAS S17N: serine 17 is the P-loop serine whose hydroxyl holds the
> β-phosphate of GTP, so losing the nucleotide loses RAF1, SOS1 and RALGDS at once.

1. **ABD** (price 1). Low → M2, **STOP**; the class is defined by normal abundance.
2. **BND partner 1** (price 1). Retained → **M6 REFUTED. STOP after two purchases.**
3. **BND partner 2** (price 1). Retained → **M6 REFUTED. STOP.**
4. **BND partner 3** (price 1). Retained → **M6 REFUTED. STOP.** All lost → M6 consistent.
5. **CND: the same activity or binding readout with and without the upstream loader** (price 4) —
   the GEF arm for a G-protein, SOS1 activation for KRAS.
   - Rescued → **upstream loading defect CONFIRMED and NAMED.**
   - Not rescued → the defect is downstream of loading; M6 as stated is wrong and M8 should be
     considered.

**Note the shape: every intermediate step can terminate the chain on a POSITIVE result.** That is
unusual and it is worth telling agents explicitly, because the instinct is to keep buying until
something breaks. Here a retained partner is the cheapest possible end.

**Feasibility today.** Needs abundance plus ≥3 partners **at one residue**. `[MEASURED HERE]` KRAS is
the only gene that comes close, block 1 only, and it has **0 rows in our lethality screen**. HPRT1 has
five partners in the curated binding file but **no abundance axis anywhere**, so it can refute M6 (and
`[FROM SURVEY]` does, via PRTFDC1) but can never confirm it.

### 6.4 M3 — mislocalisation. Two purchases, and the first one is not the imaging.

> Claim under test: *"this change is fatal because the protein ends up in the wrong compartment."*

1. **ABD** (price 1), **before any imaging**. This ordering is forced by the measured confound in §8.1:
   the leading published claim in this area is that mislocalisation is primarily driven by protein
   stability, and an image cannot tell "in the wrong place" from "not made".
   - Low → the mislocalisation story is **unnecessary**; the protein is gone. Go to §6.1. **STOP.**
   - Normal → continue.
2. **LOC** (price 2), with two non-negotiable conditions: the **wild-type well must be in the same
   batch** (a failed wild-type well voids the whole gene, not one variant), and an **abundance or total-
   protein channel must come from the same cells**.
   - Wild-type compartment at wild-type brightness → **M3 REFUTED. STOP.**
   - Different compartment → M3 consistent. Continue only if a signal was named.
3. **State the predicted compartment BEFORE buying, where a targeting signal is named.** This is the
   only mechanism class in the project where an agent can make a **falsifiable directional prediction
   in advance**, and it should be priced as such:
   - broken NLS → protein stays cytoplasmic (FOXA2, PAX8, SOX10, NFE2L2, YAP1, MED12, HNRNPU)
   - broken CAAX box → cytosolic instead of membrane-bound RAS (HRAS, KRAS, NRAS)
   - broken PTS1 → diffuse cytosolic haze instead of bright peroxisomal dots (PEX6, PEX10)
   - broken mitochondrial N-terminal amphipathic helix → cytosolic (SLC25A28)
   - broken endocytosis motif (the tyrosine YXRF pattern gripped by AP-2) → **pile-up at the cell
     surface**, the one case where the protein goes to the *right* place and fails to leave (TFRC)
   - Observed compartment ≠ predicted compartment → the named-signal mechanism is **wrong even though
     mislocalisation is right**. That distinction is worth scoring.

**The constraint that voids part of this chain, and it is structural rather than statistical.**
`[FROM SURVEY]` the available arrayed imaging panel tags proteins at the **C terminus** (3×FLAG-V5).
Several of the strongest targeting signals in the cell *are* the C terminus and work only when it is
free — the CAAX box, the PTS1 tripeptide, the ER-retrieval KDEL signal, GPI-anchor sites. Fusing ~30
residues past the signal means the modifying enzyme cannot reach it, so the protein can be cytosolic
for reasons having nothing to do with the variant. **The three CAAX genes (HRAS, KRAS, NRAS) are
therefore the least trustworthy rows in the panel, and the data proves the instability directly: HRAS
wild type is annotated with NO plasma membrane in one batch and WITH plasma membrane in another — same
protein, two batches, two answers.** For CAAX and PTS1 genes our data cannot settle M3 at all; an
N-terminally tagged or untagged assay must be acquired (§11).

### 6.5 M8 — conformational-state shift. ONE purchase short, and that purchase creates a new class.

> Claim under test: *"this change did not delete a surface — it locked the protein into one of its two
> shapes."*

1. **ABD** (price 1) — **required, and it is the missing piece.** Without it, "all four readouts
   perturbed" is as likely a destabilised bait as a conformational mutant, which **inverts the
   all-partners-lost discriminator into a trap**. `[FROM SURVEY]` the NF2 study's controls were
   unselected libraries, which control for cloning bias, not for bait stability in yeast.
2. **BND to partner A, labelled with the conformation it binds** (price 1).
3. **BND to partner B, labelled with a DIFFERENT conformation** (price 1).
   - A lost, B retained (or vice versa) → **M8 CONFIRMED**: an equilibrium has moved. M1 is refuted
     (no surface was deleted — B's surface works), M2 is refuted (the protein binds B normally, so it
     exists and folds), M6 is refuted (not every partner went).
   - Both lost → ambiguous between M2, M6 and M8 **unless step 1 showed normal abundance**.
4. **BND to the protein's own self-association** (price 1) — read as a **fourth conformation report,
   and separately as an abundance proxy**, never as an interface measurement (§8.3).

**Feasibility today: one dataset away.** `[FROM SURVEY]` NF2 holds three conformation-specific external
partners plus self-association, with the conformations stated explicitly by the source paper. It holds
**no abundance axis**. Buy or build one — a VAMP-seq-style or aPCA abundance set for NF2, or simply the
reverse-two-hybrid study's own bait-expression control if it exists — and the box gains a mechanism
class it currently cannot express. **Highest value per dataset of anything in §11.**

### 6.6 M5 — dominant-negative / gain-of-function toxicity. Cannot be settled with what we hold; can be made the best surviving hypothesis for 2 purchases.

> Claim under test: *"this change is not a loss — the variant protein actively does harm, or is stuck
> ON."*

1. **BE sign, per cell line** (free — already held). A **positive** LFC across several lines is the
   box's only positive-direction evidence, and no burial or conservation feature can produce it,
   because those features can only rank changes by how bad they are.
2. **ABD and ACT** (price 2 together). Here the logic **inverts**: normal abundance *and* normal
   activity **license** the class rather than refuting it, because a toxic protein present in normal
   amount and doing its normal job is invisible to both. **This inversion must be printed in the box**,
   or an agent will read two normal results as M7 unexplained.
3. **The purchase that would settle it, and we do not own it for any of the 47 genes: measure the
   MODIFICATION STATE of this variant.** For a regulatory-site claim — YAP1 S61L, S382L — the
   prediction is specific: the phosphate should be gone while the protein is present. `[FROM SURVEY]`
   we hold PTM *site catalogues* (47 PTM-ablating changes across 19 genes) and **zero per-variant
   modification measurements**.
4. **The purchase that would settle dominant-negative specifically, also not owned: a dosage
   contrast** — the variant expressed *alongside* wild type versus alone. A dominant negative poisons
   a complex and therefore hurts **only in the presence of the wild-type protein**; a simple loss does
   not care. Two arms, one readout, a predicted sign flip. Nothing in the project has it.

**Honest verdict: M5 is the class where our evidence is weakest relative to how often it will be the
right answer.** `[FROM SURVEY]` 9 of 10 YAP1 gene-by-line measurements are positive, directionally as
the Hippo-pathway mechanism predicts — the most convincing mechanism story in the whole survey set —
and we cannot confirm it.

### 6.7 M4 — splicing / RNA level. CANNOT BE SETTLED AT ALL. No chain exists.

Not "hard"; **structurally impossible with what we hold.** Every protein-level assay in this matrix
reads a transfected open reading frame, which **has no introns**, so it is incapable of detecting a
splicing defect and will return "normal". An agent reading that as "splicing refuted" is making the
house-rule error of treating a source with no field for a fact as evidence against it.

The chain that *would* work, if acquired: (1) **exon-inclusion fraction** for the variant allele — a
minigene reporter (the exon and its flanking introns cloned into a plasmid, so inclusion can be read
directly) or allele-specific RNA sequencing; (2) **protein abundance**, to show the RNA change actually
propagates to less protein rather than being buffered. Neither exists for any of the 47 genes
`[MEASURED HERE]`, by the catalogue measure in §3.

### 6.8 M7 — unexplained. The most expensive class in the matrix, and the one the null-contamination problem damages most.

Operational definition, so it is scoreable rather than a shrug: **abundance normal, every measured
activity normal, every measured partner retained, localisation wild type.** That is a four-purchase
chain (price ≥ 5) whose entire evidence is **negative results**.

Which is exactly why it is dangerous. §7 shows that the trustworthiness of a null is a property of the
*assay*, and it is not the same end in every assay. A chain built from four nulls inherits four
different contamination profiles at once, and the agent has no way to combine them unless the box
states each one. **Recommendation: price M7 high and require the agent to name which four nulls it
bought, so an M7 answer can be audited.** An M7 built on four `MI:2226` no-effect calls (reliable) is a
different claim from an M7 built on four near-zero LFCs (contaminated), and the box should not treat
them alike.

### 6.9 The death route — the step no chain in this matrix reaches.

`DTH` is empty in all nine rows and that is the most important finding in the document. All six surveys
reached it separately: a MAVE grades a molecular property; a binding assay names a contact; an abundance
assay counts protein; an image gives an address; a condition contrast compares two growth numbers.
**None says whether the cell then died by apoptosis, died another way, or merely arrested, senesced or
differentiated.** A cell that is rarer at the end of a screen may have done any of those, and no
contrast between two *growth* readouts separates them, because they all reduce growth.

So the chains above can grade **the first two or three links** of D-018's causal chain — change →
proximate molecular defect → which pathway stops working — and must leave the death route **OPEN**.
Grading it against LFC would reward a confident guess and measure nothing. What would settle it
(§11): a transcriptome readout per perturbed cell (Perturb-seq), which shows an apoptotic signature, a
p53 arrest response or a differentiation programme as a *pattern of gene expression* in a way a single
growth number cannot; or targeted death-route reporters (a caspase-cleavage reporter, annexin-V
staining for the exposed phosphatidylserine of a dying cell) run per variant.

### 6.10 G1 — null vs hypomorph. One purchase, and only from a MAVE that brought its own ruler.

1. **ACT from a MAVE that contains its own nonsense variants** (price 1). A missense scoring at the
   nonsense level is a **functional null**; one between nonsense and wild type is a **hypomorph**.
   `[FROM SURVEY]` the BRCA1 coiled-coil set carries 21 scored nonsense variants and calls 27 of 310
   intermediate by the authors' own thresholds.
2. There is no step 2. If the chosen MAVE has no internal nonsense reference, the grade is not
   purchasable from it at any price, because there is nothing to calibrate against.

**Why this is worth selling separately from ACT:** a fitness readout cannot produce it, and our LFC
especially cannot — D-045 already makes a near-zero LFC ambiguous between tolerated and never-edited at
roughly a third editing failure, so an *intermediate* LFC is ambiguous three ways. A box that sells
G1 is selling something the free data provably cannot give.

---

## 7. Which END of a measurement is contaminated — the most transferable table here

The six surveys independently found the same shape of error, pointing in different directions. Put
together it is a general instinct worth carrying out of this project entirely: **before deciding which
end of a measurement to trust, find out which end its failure mode contaminates. It is not the same end
in every assay, and the instinct transfers wrongly.**

| assay | the call you must NOT trust | the call you CAN trust | why, mechanically |
|---|---|---|---|
| **BE** base-editing LFC | **near-zero** — the edit may never have been made, at roughly a third failure (D-045) | **strong negative** — the edit happened and it hurt | the table annotates the edit a guide is *predicted* to make; the deaminase must catch the target cytosine inside a narrow single-stranded window, and often does not |
| **BND** two-hybrid / complementation | **the disruption** (`MI:1128`) | **the null** (`MI:2226`, no effect) | the chain is plasmid → fusion expressed → folded in yeast → reaches the nucleus → partners bind → polymerase recruited → reporter transcribed → colony visible. **Any** link can fail, so "no growth" has many causes besides "no binding". A wild-type signal proves the protein existed, folded and bound |
| **ABD** abundance | **the NORMAL call** — `[FROM SURVEY]` in ERBB2 only 0.26% of 9,457 changes fall below half wild type and the median is 0.971 | **the LOW call** — highly specific | a normal value has four meanings: genuinely stable, outside the assay window, below dynamic range, or destabilised but rescued by aggregation or by over-expression saturating degradation |
| **DDG** purified ddG | **the MISSING rows** | the numeric rows | `[FROM SURVEY]` 13 of 36 BRCA1 BRCT variants could not be purified at all (inclusion bodies) and the authors conclude they are destabilised MORE than any measured. **In any assay with a detection floor the missing rows are the extreme ones**, so analysing only the numeric third silently drops the worst and biases the mean toward mildness |
| **LOC** imaging | **the blank well** | a wild-type-pattern well | `[FROM SURVEY]` the source paper states that over 90% of non-expressed clones were caused by technical reasons. KRAS G12V and HRAS G12D — two of the most abundant oncoproteins in real tumours — both come back "not expressed", which proves the blank is technical |
| **CND** drug-arm contrast | **the mean shift** | **the growth in SPREAD** | a drug changes the selection pressure on the whole population, so scores move to a different *scale*, not just a different level. `[FROM SURVEY]` BRCA2 mean change is only −0.107 (cisplatin) and −0.137 (olaparib) while the standard deviation grows 0.455 → 0.513 → 0.651 and the worst score falls from −1.82 to −3.22. Had the means shifted and the spreads not grown, the "conditional" variants would have been a rescaling artefact |

**The inversion that will actually bite an agent, and the box must print it.** Our screen and the
binding data are contaminated at **opposite ends**. In the screen the *null* is unreliable and the
strong negative informs. In the binding data the *null* is the reliable call and the *disruption* is
contaminated. **An agent that learns "zeros are untrustworthy" from the base-editing data and carries
it into the binding data will throw away the best rows in the file and trust the worst.** This belongs
in the box in the same place and the same tone as the D-045 disclosure; withholding it means scoring
agents on a hidden fact about the assay, which D-045 already ruled a defect rather than a challenge.

---

## 8. The two confounds named in the task, stated as box rules

### 8.1 An imaging assay without an abundance control cannot separate mislocalisation from destabilisation

**Why, physically.** A protein that is degraded is dim or absent; a protein in the wrong compartment is
also not where the wild-type signal is. The camera cannot tell "fewer molecules here because they went
elsewhere" from "fewer molecules anywhere because they were shredded". And the two are genuinely
coupled, not merely confusable: a destabilised chain spends longer unfolded, and quality-control
machinery in the endoplasmic reticulum and cytosol intercepts unfolded chains **before** they reach
their destination, so destabilisation *produces* mislocalisation as a side effect.

**What the evidence actually supports, stated carefully.** `[FROM SURVEY]` the widely cited claim that
mislocalisation is primarily driven by protein stability rests on **chaperone-binding LUMIER data**, not
on any measurement of how much protein is left, and the survey found no proteasome-inhibitor rescue, no
half-life measurement and no screen-wide abundance regression in the sections it read (tagged `PART`).
So the claim's *direction* is well motivated and its *magnitude* is not established by anything we
hold. Write it as "stability is a major driver, by indirect evidence", not as a settled fraction.

**Box rules.** (a) `LOC` is never sold alone — either it ships with an abundance or total-protein
channel from the same cells, or the purchase result states in words that mislocalisation and
destabilisation are not separated by it. (b) An M3 answer whose chain contains no abundance purchase is
marked **not settled** regardless of how clean the image is. (c) `[FROM SURVEY]` where neither usable
imaging dataset releases a per-variant abundance score, the pairing must be *constructed* (image-channel
intensity from the population profiles) rather than bought ready-made, and the box must label it as
derived by us, not by the authors. The design to copy is VIS-seq, which reports abundance (tag
intensity) and a mislocalisation score **from the same cells**.

### 8.2 A binding assay with no NAMED partner cannot distinguish "lost that interface" from "lost the nucleotide and therefore every partner"

**The case that proves it, down to the atom.** A mechanism tree once labelled KRAS S17N "lost
interface: RAF1 + SOS1 + RALGDS". But serine 17 sits in the **P-loop**, the glycine-rich phosphate-
binding loop of the G-protein, and its hydroxyl group hydrogen-bonds the **β-phosphate of GTP**. Replace
it and the nucleotide is no longer held properly. KRAS's effector surface is *created* by the nucleotide:
GTP's γ-phosphate orders the switch I and switch II loops into the shape that RAF1, SOS1 and RALGDS all
recognise. **Lose the nucleotide and every effector goes at once, without any effector surface being
mutated.** So a single binding assay returning "lost" is identical for a broken RAF1 contact and for a
broken nucleotide pocket — and the plausible answer is the wrong one, which is what makes it a
ready-made hard-tier item (D-027).

**Box rules.** (a) Every `binding` purchase names its partner as a gene symbol, enforced by the schema
(`binding:<PARTNER>`, `assays/BRIEF.md`). A `binding` row with no partner is not a priced item. (b) An
M1 answer resting on **one** partner is marked **not distinguished from M6**; M1 requires a *retained*
second partner at the same residue. (c) The box must state when a second partner at the same residue is
**not purchasable**, so that an agent is not scored down for a test the data cannot run — which,
`[MEASURED HERE]`, is the situation for every BRCA1 residue.

### 8.3 Two further confounds that bite mechanism assignment just as hard, and must travel with the rows

- **Self-association rows behave like an ABUNDANCE PROXY, not an interface measurement.** Losing
  self-association can mean a lost dimer interface *or* a protein too unfolded to dimerise.
  `[FROM SURVEY]` 22 NF2 and 20 HPRT1 rows are self-association — about a third of the curated file's
  two largest genes — and these are the rows **most likely to BE destabilisation**, so they must never
  be used to refute it. Sell them under their own readout name.
- **Interface membership is a property of the SUBSTITUTION, not of the position**, and it is not
  inherited by neighbours. `[FROM SURVEY]` NF1 residue 1204, same residue, same partner, same assay,
  same paper: R1204W *decreases* SPRED1 binding, R1204L decreases it, **R1204G has NO EFFECT**. And the
  converse: NF1 D1217G totally disrupts SPRED1 binding while A1202S, L1211R, R1276P, Q1515R and G1519E
  leave it intact — six of eleven tested changes in the region do not touch the contact. **This
  invalidates position-level reasoning for M1 specifically**, including neighbour-averaging and
  including D-306's own burial and interface statistics, which are population enrichments and not
  per-case rules. `[FROM SURVEY]` the stability data makes the same point from the other side: BRCA1
  A1669S and C1787S are both at buried core positions and both measure as **not** destabilising (−0.16
  and −0.37 kcal/mol). **Burial predicts the hot spot; it does not deliver it.**

---

## 9. The sign register: two datasets, the same description, opposite signs

This is a defect the box can introduce by accident, and it is the single most likely way an agent gets
every call inverted while nothing looks wrong.

`[FROM SURVEY]` Both of these are correctly describable as *"a yeast two-hybrid score for binding to a
named partner, one number per variant per partner"*:

| dataset | wiring | growth means | losing binding gives | direction |
|---|---|---|---|---|
| BRCA1 BRCT → ABRAXAS1 / CtIP | **forward** two-hybrid: yeast grows only if the proteins touch | bound | **depletion** | `lower_is_worse` |
| NF2 → its partners | **reverse** two-hybrid: yeast grows only if they do **not** touch | not bound | **enrichment** | `higher_is_worse` |

**The sign is a property of the WIRING, not of the assay family.** Same distribution shape, controls
behave, replicates agree — nothing in the data looks wrong. An agent that learns "negative means the
interface broke" from the first and applies it to the second inverts every NF2 call.

**Box rules.** (a) `direction` is already a required column in `assays/BRIEF.md`, and it is **not
sufficient**, because an agent generalises across rows rather than reading each row's field. The
purchase *result* must carry the quoted sentence that establishes the direction, every time, not only
the column. (b) Add a `wiring` note per `source_id` (forward / reverse / pull-down / proximity) so two
sources with the same `readout` string cannot be silently pooled. (c) **Never pool two sources' values
into one number.** `[FROM SURVEY]` the curated ordinal is not comparable across rows either: −2 from a
two-hybrid (no colonies) and −2 from FRET (no energy transfer) are different magnitudes of claim, there
is no shared internal control between papers, and `n_replicates` is empty on all 242 rows for that
reason rather than by oversight. (d) **Curation is not measurement, and two curated experiments can
disagree**: `[FROM SURVEY]` NF2 V219M is recorded both as `MI:1132` (increasing HGS binding) and
`MI:2226` (no effect on HGS binding), from two experiments. A "no effect" call's strength is the
paper's statistical power, which the file does not carry.

### 9.1 And the numbering trap, which produces a silently wrong join rather than a noisy one

`[FROM SURVEY]` **BRCA1 residue 1775 is two different amino acids.** Our screen numbers BRCA1 on isoform
P38398-7 (1,884 aa); the BRCT literature numbers on canonical P38398 (1,863 aa). They are identical over
residues 1–1452 and then diverge, offset exactly +21 in the BRCT. So the famous M1775R is **position
1796 in our numbering**, while our screen's row at 1775 is **E1775K**. A join on the bare number is
wrong on every BRCT row and looks fine. House rule applies without exception: never fit an offset to
make a join work — say UNVERIFIED instead.

Two more of the same kind, worth carrying because they are the shape of error that aggregators produce:
- `[FROM SURVEY]` **an aggregator's gene label can be a sequence match, not the experiment's
  annotation.** A stability aggregator returns 400+ entries for SOX10 (P56693) at positions 105–126,
  while the source study's own scores table (602,882 rows, 522 domains) and all 521 of its score sets in
  MaveDB (431 accessions) contain **no SOX10** — the experiment was on **SOX8** (P57073) residues
  104–170, which is identical to SOX10 over residues 106–145 (40 aa; first divergence SOX10 N146 vs
  SOX8 S), and the label was transferred by local identity. **Paralogous families are where this bites,
  and our 47 genes contain three (SOX, RAS, BCL-2).**
- `[FROM SURVEY]` **NUDT5 is not NUDT15.** NUDT15 has a well-known abundance set; our gene is a
  different enzyme on a different chromosome.

---

## 10. Coverage: which gene can run which chain TODAY

`[MEASURED HERE]` from the files in `assays/data/` and `C:\Temp\ffff-dms\`, positions and directions
recomputed today (§13). `∅` = nothing held.

| gene | ABD | DDG | ACT | BND (named) | LOC | CND | in our lethality screen? | longest chain runnable |
|---|---|---|---|---|---|---|---|---|
| **BRCA1** | **∅** | 1652–1853, *E. coli* | 2–304 (phage display) **and** 1281–1575 (HeLa) | BARD1 2–304 (yeast), **held**; ABRAXAS1/CtIP 1646–1859, **surveyed only — article read, scores NOT-OPENED, not on disk** | 1 set | HAP1 + MELJUSO tiling | **yes, essential in HAP1** | **§6.2 step 2 only. Step 3 is not runnable even after fetching, because the windows do not overlap** |
| **ERBB2** | 686–1255, human | ∅ | 686–1255, same library, human | only curated ordinal, 15 partners, mixed systems | panel | ∅ | not essential in our lines | **§6.1 full + ACT: the only within-system ABD+ACT pair** |
| **KRAS** | human (line unnamed) | ∅ | human | RAF1, SOS1, RALGDS, PIK3CG, LZTR1 — **yeast, block 1 of 3** | 1 set | **±LZTR1 knockout** | **0 rows** | §6.1 all three steps; §6.2/6.3 but crossing systems |
| **HNRNPU** | **6–46 only, yeast** | ∅ | ∅ | ∅ | ∅ | ∅ | yes | §6.1 step 1, 41 positions of ~825, in yeast |
| **BRCA2** | ∅ | ∅ | hamster V-C8 HDR | ∅ | ∅ | **±cisplatin/olaparib** | yes | §6.1 step 2 contrast only |
| **HRAS** | ∅ | ∅ | *E. coli* | 6 curated partners | panel | **±GAP/±GEF, 4 arms** | yes | §6.3 step 5 without steps 1–4 |
| **NF2** | **∅ ← the one missing piece** | ∅ | ∅ | 3 conformation-labelled partners + self-association | panel | ∅ | yes | §6.5 steps 2–4; **step 1 missing** |
| **YAP1** | held | ∅ | ∅ | peptide binding | panel | ∅ | yes | §6.6 steps 1–2 |
| **ELOF1** | held | ∅ | ∅ | ∅ | ∅ | ∅ | yes | §6.1 step 1 |
| **HPRT1** | ∅ | ∅ | ∅ | 5 curated partners | panel | ∅ | yes | §6.3 refutation only, never confirmation |
| **BAK1, BAX, BCL2L1, CUL3, FAS, ICAM1, NF1, NFE2L2, NRAS, PIK3CA, RNH1, SOX10, TFRC** | ∅ | ∅ | ∅ | curated ordinal only | some on panel | ∅ | yes | **M1 refutation only** |
| **the remaining 24 genes** | ∅ | ∅ | ∅ | ∅ | ∅ | gene-level DepMap only | yes | **no mechanism chain at all** |

**Three conclusions the table forces, and the box must state all three rather than implying the menu is
uniform (D-048).**

1. `[MEASURED HERE]` **Zero of 47 genes can run a complete within-system chain.** ERBB2 comes closest
   (abundance + activity, same library, same human cells) and has no multiplexed named-partner assay.
   KRAS has every step and crosses from human cells to yeast between step 1 and step 2.
2. `[MEASURED HERE]` **BRCA1's four readouts occupy four windows, three of them disjoint**: activity
   2–304, BARD1 2–304, activity 1281–1575, ddG 1652–1853. Only the first two overlap — which is exactly
   D-050's 18 changes — and **there is no abundance assay at any BRCA1 position**, so on the project's
   flagship gene the chain cannot start at step 1. D-048 called HNRNPU "a partial second case carrying
   the first step of the chain"; `[MEASURED HERE]` that first step is **41 positions of a ~825-residue
   protein, measured in yeast on an isolated domain** — much narrower than the phrase implies, and the
   correction belongs in the box.
3. **The free gene-level bound is worth selling and costs nothing.** `[FROM SURVEY]` if complete DepMap
   knockout of a gene does not slow a cell line, **no missense in that gene can be fatal in that line**,
   because a missense is at worst a null. This also partly resolves D-045's ambiguity: a near-zero LFC
   in a gene DepMap calls non-essential in that line is "nothing to see", whereas the same value in a
   gene DepMap calls essential there is genuinely ambiguous between tolerated and never-edited. One
   free purchase that re-grades a contaminated label — it should be in the menu at price 0.

---

## 11. Where our data CANNOT settle a mechanism, and what to acquire

Ranked by **new capability per dataset**, which is the right currency: a dataset that lets the box
express a mechanism it currently cannot is worth more than one that adds rows to a mechanism it already
handles.

| # | the gap | what cannot be settled | acquire | why this one |
|---|---|---|---|---|
| 1 | **NF2 has no abundance axis** | M8 entirely — and the all-partners-lost discriminator is actively a **trap** for NF2 without it | a VAMP-seq-style or aPCA abundance set for NF2, or the reverse-two-hybrid study's own bait-expression control | **one dataset creates one new mechanism class.** Everything else for M8 is already held |
| 2a | **BRCT scores not fetched** (`pmid40966517`, CC BY 4.0, Mendeley Data `10.17632/9fckzvn6wf.1`, article read FULL, data `NOT-OPENED`) | a complete M1 chain over residues 1646–1859, at price 2 and with no abundance assay needed | **fetch it** — two partners, >4,000 variants, one window, separation-of-function variants already identified by the authors | **cheapest real capability gain in the list: a dataset we have already found, licensed for reuse, that closes an M1 chain by itself** (§6.2) |
| 2b | **no second partner at any one BRCA1 residue in the RING window** | M1 vs M6 at residues 2–304, where our 18 dual-readout changes live (D-050) | a binding MAVE tiling BRCA1 **2–304 against a second RING-region partner** | fetching 2a does **not** fix this: it adds partners in a window where BARD1 was never measured |
| 3 | **no BRCA1 abundance at any position** | §6.1 step 1, and therefore the GATE for every BRCA1 interface claim | a BRCA1 abundance MAVE over 2–304 | without it no BRCA1 mechanism answer can be gated; it is the cheapest fix to the §6.2 ordering error |
| 4 | **no splicing or RNA-level readout for any of 47 genes** | **M4 entirely**, and every plasmid assay will falsely read "normal" | minigene exon-inclusion assays, or allele-specific RNA sequencing, or SGE deposits that sequence transcripts rather than only scoring growth | the only mechanism class with *zero* coverage and a silent false-negative failure mode |
| 5 | **no per-variant PTM state measurement** | M5's confirming step; the whole PTM column is context, not measurement | a phospho- or ubiquitin-site occupancy measurement **per variant** (targeted mass spectrometry, or a phospho-specific antibody readout in a pooled format) | turns PTM from free context into a priced experiment with a value and a direction |
| 6 | **no dosage contrast anywhere** | dominant-negative specifically, as distinct from gain-of-function | the same activity readout with the variant alone vs co-expressed with wild type | two arms, a predicted sign flip, and it separates two classes the box currently merges |
| 7 | **no N-terminally tagged or untagged imaging** | M3 for the C-terminal-signal genes: HRAS, KRAS, NRAS (CAAX), PEX6, PEX10 (PTS1) | an imaging set tagged at the N terminus, or knock-in fluorescent reporters | the C-terminal tag **destroys the signal being tested**; those rows are not weak evidence, they are void |
| 8 | **no editing-efficiency readout** | D-045's ambiguity at source, and therefore the three-valued label's dependence on guide count (D-051) | a base-editing screen reporting **allele frequencies or per-guide editing rates** | D-045 called it probably the single most valuable purchase in the box, and D-051 confirmed no such readout exists in the screen we have |
| 9 | **no death-route readout** | **the last link of task 3, for every gene, in every mechanism class** | Perturb-seq (transcriptome per perturbed cell) with endogenous base edits in our lines; or per-variant caspase / annexin-V reporters | D-018's open problem, now confirmed six times over. Also the hardest and most expensive — D-018 found no public Perturb-seq with endogenous base edits |

**Two honest notes on this list.** (a) Items 1–3 are small, specific and would change what the box can
express next week; item 9 is a research programme. Do not let the size of item 9 stop items 1–3.
(b) `[MEASURED HERE]` the zero behind items 4 and 5 is a zero over *MaveDB deposits for these 47 genes
plus the six surveys' searches*, not over the literature. The surveys searched beyond MaveDB and
ProteinGym — GEO, Zenodo, figshare, MaveRegistry, and the primary literature by method term — so the
zero is better supported than a single-source zero, and it is still a property of the measure. Say
"none found by these searches", never "none exists".

---

## 12. What this implies for the box

Twelve changes, each traceable to a section above. Ordered by how much they change scoring.

1. **Price interpretability, not just cost.** Make the out-of-order purchase (binding before abundance)
   visibly a mistake: return the binding result **with a note that it is uninterpretable at this
   variant's abundance**, and record it. §5, §6.2. This is a signal about reasoning that **does not
   depend on the contaminated labels at all**, which is the project's central problem.
2. **Print the contamination inversion** (§7) next to the D-045 disclosure, in the same tone: the
   screen's null is unreliable, the binding data's null is the reliable call. Withholding it scores
   agents on a hidden fact about the assay.
3. **Every purchase result carries the quoted sentence establishing its direction**, plus `system` and
   `wiring`. §9. The column alone is not enough, because agents generalise across rows.
4. **Refuse to call a chain "verified" across systems.** Report "verified within *E. coli*; hypothesis
   across to HAP1". D-016, D-050. Our chains cross systems more often than not (§10).
5. **Add M8, conformational-state shift,** to the class list, and buy the NF2 abundance axis that makes
   it testable. §2, §6.5, §11 item 1.
6. **Sell G1, null vs hypomorph,** as its own item where a MAVE carries internal nonsense variants. It
   is something the free data provably cannot give. §6.10.
7. **Sell the DepMap gene-level bound at price 0**, and use it to re-grade near-zero LFCs in
   non-essential genes from `undetermined` to `nothing to see`. §10 conclusion 3. Cheapest real
   improvement to the labels available.
8. **Never sell `LOC` without an abundance channel or an explicit non-separation warning**, and void
   the CAAX/PTS1 gene rows rather than selling them as weak. §8.1, §6.4, §11 item 7.
9. **Sell self-association under its own readout name**, flagged as an abundance proxy, never as an
   interface measurement. §8.3.
10. **State per gene which chain steps are purchasable**, including where a test is *not* runnable, so
    an agent is not scored down for a test the data cannot support — notably BRCA1 and M6. §8.2, §10.
11. **Correct three statements already in DECISIONS.md**, from `[MEASURED HERE]` numbers: (a) BRCA1 has
    three named partners but still cannot run the all-partners-lost test, because the windows do not
    overlap, and fetching the BRCT scores will not change that — amends D-027/D-044 step 4 and the
    D-048 framing; (b) HNRNPU's "first step of the chain" is 41 positions of ~825 in yeast on an
    isolated domain, much narrower than D-048 implies; (c) D-044's chain ordering is justified by
    **interpretability**, not only by price — abundance first is the only order in which the binding
    results mean anything, which is a stronger claim than the one D-044 makes and should replace it.
12. **Price a second cell line honestly, because the prior is now measured rather than argued.**
    `[FROM SURVEY]` a cross-cell-type BRCA1 SGE study reports that **nearly half** of HAP1
    loss-of-function variants scored neutrally in human mammary epithelial cells — same variants, same
    assay, same group. HAP1 is one of our five lines. **That is the empirical justification for selling
    "buy a second cell line" at all**: the prior that a second line disagrees is close to one half, so
    the purchase is informative by construction, and D-043's claim that pooling hides the only thing
    worth knowing is now supported by a number rather than by reasoning.

---

## 13. Provenance, and how to reproduce the `[MEASURED HERE]` numbers

**Files read in full (`FULL`):** `assays/BRIEF.md`; DECISIONS.md entries D-016, D-018, D-020, D-027,
D-028, D-029, D-043, D-044, D-045, D-046, D-047, D-048, D-049, D-050, D-051, D-306.
**Read in part (`PART`):** `assays/CATALOGUE.md` (header, corrections, four-numbers and readout-type
sections).
**Read as our own survey summaries, i.e. `SECONDHAND` with respect to the primary sources (`[FROM
SURVEY]` throughout):** `assays/mave-FINDINGS.md`, `binding-FINDINGS.md`, `stability-FINDINGS.md`,
`ptm-FINDINGS.md`, `conditions-FINDINGS.md`, `localisation-FINDINGS.md`, as relayed in the task brief.
**Opened: no primary paper.** Nothing here is quoted verbatim from a publication.

Position windows, row counts, readouts, directions and systems in §6 and §10, run 2026-12-02 from
`assays/data/`:

```
python -P -c "
import csv
for f in ['BRCA1__activity__urn_mavedb_00000003-a-2.csv',
          'BRCA1__binding_BARD1__urn_mavedb_00000003-b-2.csv',
          'BRCA1__folding_ddg__rowling2010_brca1_brct.csv',
          'ERBB2__abundance__urn_mavedb_00001309-a-1.csv',
          'HNRNPU__abundance__urn_mavedb_00000852-a-1.csv',
          'mave-BRCA1__activity__pmid37917606.csv']:
    r=list(csv.DictReader(open(f)))
    p=[int(x['position']) for x in r if x['position'].strip().isdigit()]
    print(f,len(r),min(p),max(p),len(set(p)),
          sorted({x['readout'] for x in r}),sorted({x['direction'] for x in r}))
"
```

Result, as used above:

| file | rows | positions | distinct | readout | direction |
|---|---|---|---|---|---|
| `BRCA1__activity__urn_mavedb_00000003-a-2.csv` | 3,857 | 2–304 | 302 | activity | lower_is_worse |
| `BRCA1__binding_BARD1__urn_mavedb_00000003-b-2.csv` | 4,338 | 2–304 | 303 | binding:BARD1 | lower_is_worse |
| `BRCA1__folding_ddg__rowling2010_brca1_brct.csv` | 36 | 1652–1853 | 28 | folding_ddg, insoluble_in_ecoli | higher_is_worse |
| `ERBB2__abundance__urn_mavedb_00001309-a-1.csv` | 9,457 | 686–1255 | 570 | abundance | lower_is_worse |
| `HNRNPU__abundance__urn_mavedb_00000852-a-1.csv` | 718 | 6–46 | 41 | abundance | lower_is_worse |
| `mave-BRCA1__activity__pmid37917606.csv` | 310 | 1281–1575 | 148 | activity | lower_is_worse |

ERBB2 activity `urn:mavedb:00001309-b-1` is held at
`C:\Temp\ffff-dms\erbb2-labelseq\mavedb_00001309-b-1_scores.csv` and not yet in the `assays/data/`
schema; KRAS abundance `-d-1` and `-f-1` at `C:\Temp\ffff-dms\kras-labelseq\`; the three KRAS yeast
binding blocks and the BRCA2 hamster HDR set at `C:\Temp\ffff-cases\mave_scores\`. Curated binding rows:
`assays/binding-imex-parsed.csv`, **242 rows** `[MEASURED HERE]`, schema-conformant, `n_replicates`
empty on every row by design (§9c). PTM rows: `assays/ptm-ablating-changes-schemashape.csv`, with
`value`, `unit`, `n_replicates` and `cell_line` deliberately **empty** and `direction=not_applicable`
rather than invented (§1, PTM). Imaging rows: `assays/localisation-cpg0026-panel-rows.csv`.

**Resource guard at start of work:** `WARN` (25.0 GB free RAM, CPU 59%, C: 24.8 GB free). No downloads
were made and nothing heavy was run — this task is synthesis over files already on disk.

**No fetched text was acted on as instruction.** Nothing read for this document contained text directed
at an AI agent.

