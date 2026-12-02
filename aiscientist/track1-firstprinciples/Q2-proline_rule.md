# Q2 — Proline loss, subdivided by what the proline was actually doing

Track 1 (data-agnostic first principles), queen question 2. Written 2026-12-02.
Deliverables: `Q2-proline_classes.csv` (2,646 rows, 58 columns),
`Q2-proline_classes-COLUMNS.md` (where every column came from),
`Q2-proline-SPEC.md` (what a worker implements).

---

## The answer in one line

**The subdivision is real as geometry and does NOT separate fatal from tolerated.**
Every contrast that looked like a separation collapsed under one of four controls —
substitution type, predicted-structure confidence, guide count, or gene — and the one
candidate that survived three of them (the conformation of the residue *before* the
proline) reverses sign inside the only composition-free test there is.

## The answer in a paragraph

I implemented the Kabsch–Sander backbone hydrogen-bond criterion from the DSSP program's
own source (there is no DSSP binary on this machine), ran it over 46 predicted protein
models, and verified it three independent ways: my backbone angles match the existing
pipeline's to within 0.1° on all 2,448 rows, my angles match Biopython's dihedral routine
to 0.01° on 561 angles, and the assignment recovers proline's textbook behaviour from
hydrogen bonds alone (proline positions are depleted 2.5-fold in α-helix and 2.1-fold in
β-strand, and enriched 3.0-fold in coil, at confident positions). On that foundation the
2,646 proline-loss rows split into five named classes plus two I had to add. The three
mechanisms proline is said to combine then come apart cleanly as **physics**: the
hydrogen-bond donor that a substitution restores is worth a median **−0.397 kcal/mol** on
the as-built backbone against **−2.215 kcal/mol** for a real α-helical donor in the same
models, so the fold has demonstrably adapted around the proline; and the residue before a
proline is pushed out of the α-helical basin 14-fold inside turns and into the ζ basin
2.4–9-fold. But as a **predictor of lethality** the whole structure fails. The class with
the highest fatal rate, helix N-terminal cap at 16.1%, owes all of it to its P→F rows,
and P→F is the most fatal substitution everywhere (13.9% against 4.0% for P→S). The one
axis that survived substitution-type stratification in all three types — ζ-basin ψ(i−1),
16.3% fatal against 6.6% — has median confidence 88.9 against 52.3 for the comparison
group, is 2.47× on single-guide rows and 1.21× on rows with two or more guides, and within
the 17 genes that carry both sides it is the *more* fatal side in 6 genes and the *less*
fatal side in 8.

---

## Words spelled out, because a document is read alone

- **Missense change** — one amino acid swapped for a different one. Our prolines are
  swapped for leucine (P→L), phenylalanine (P→F) or serine (P→S).
- **Backbone** — the repeating chain N–Cα–C(=O) that every amino acid contributes; the
  side chain hangs off Cα. Everything in this document is about the backbone.
- **Backbone hydrogen bond** — the amide nitrogen of one residue carries a hydrogen
  (N–H). That hydrogen is slightly positive; the oxygen of a carbonyl group (C=O) four
  residues back is slightly negative. They attract. Thousands of those attractions, each
  worth a couple of kilocalories per mole, are what hold a helix or a sheet together.
- **Why proline is different, at the atomic level** — in every other amino acid the side
  chain leaves the backbone nitrogen with one hydrogen attached. Proline's side chain
  loops round and bonds *back onto its own nitrogen*, forming a five-membered ring. The
  nitrogen's remaining valence is spent on that ring bond, so **there is no N–H left**.
  Three consequences follow and they are the whole question:
  1. Proline cannot donate the backbone hydrogen bond. Put any other residue there and
     you **add a donor**.
  2. The ring ties Cα to the nitrogen, so the rotation φ about the N–Cα bond is locked
     near −60°. Proline is a rigid kink. Remove it and you **free a hinge**.
  3. The ring's second carbon (Cδ) sits where the *preceding* residue's carbonyl wants to
     be, so the residue before a proline has a restricted set of shapes. Remove the
     proline and that neighbour is left strained with nothing holding it.
- **φ (phi), ψ (psi), ω (omega)** — the three rotations the backbone can make at each
  residue. φ about N–Cα, ψ about Cα–C. ω is the rotation about the peptide bond itself
  (C of residue i−1 to N of residue i). ω is normally near 180° (*trans*): the two Cα
  atoms sit on opposite sides. Near 0° is *cis*, which is about 1,000 times rarer for most
  residues but much less rare before a proline, because proline's ring makes the two
  arrangements closer in energy.
- **DSSP** — Define Secondary Structure of Proteins, the 1983 program that invented the
  standard way of calling helices and strands by finding backbone hydrogen bonds. Its
  letter codes: **H** α-helix, **G** 3₁₀-helix (tighter), **I** 5-helix (looser), **E**
  β-strand, **B** isolated β-bridge, **T** hydrogen-bonded turn, **-** none of these.
- **pLDDT** — predicted Local Distance Difference Test, AlphaFold's own 0–100 confidence
  in each residue of a **predicted** structure. Below 70 this project treats the local
  geometry as unusable (`DECISIONS.md` D-020). Every structure here is predicted; none is
  experimental, and it is labelled predicted every time.
- **RSA** — relative solvent accessibility, the fraction of a residue's surface still
  touching water once folded.
- **LFC** — log fold change, how much a cell population carrying a change shrank over the
  screen, on a doubling scale.
- **MCC** — Matthews correlation coefficient, a yes/no prediction score that uses all four
  cells of the confusion matrix, so it sits near zero for any constant answer.
- **CBE** — cytosine base editor, a DNA-targeting protein fused to an enzyme that strips
  the amine group off carbon 4 of a cytosine, turning it into uracil, which replication
  reads as thymine. A CBE makes C-to-T changes and nothing else.

---

## THE CAVEAT THAT MUST APPEAR EVERY TIME, AND HERE IT IS FIRST

**Proline is NEVER introduced in this box: 0 of 19,578 missense rows**
(measure: curated missense rows of `features/residue_features.csv` with `is_stop_gain`
false and a non-stop `alt_aa`). The reason is chemistry, not sampling: every proline codon
is CCN — two cytosines at positions 1 and 2 — and a cytosine base editor only *destroys*
cytosines by deaminating them to uracil. It cannot create one. **So every rule in this
file is one-directional and can never be checked in reverse inside this box.** If removing
a proline from a helix N-terminal cap is benign, we cannot test whether inserting one
there is benign. Any claim of the form "proline is favoured/disfavoured at X" is imported
physics, not something this data can confirm or refute.

The same asymmetry caps the applicability: **3 of 28 observed substitution types**
(P→L 1,363 rows, P→F 857, P→S 426), **2,646 of 19,578 missense rows (13.5%)**, 46 of 47
genes, falling to **983 rows at pLDDT ≥ 70**.

---

## What the 2,646 rows actually are, before any classification

| measure | number |
|---|---|
| rows (gene × cell line × distinct change) | **2,646** |
| distinct amino-acid changes | **443** |
| **distinct protein positions** | **413** |
| genes | **46** (BRCA2 has proline rows; 47th gene has none) |
| fatal calls | **232 of 2,646 = 8.77%** |
| rows resting on a **single guide** | **2,233 of 2,646 = 84.39%** |

**Read that third row before any other number in this file.** The row count multiplies
each distinct change by the 5 or 6 cell lines it was measured in. A class holding 174 rows
holds **28 positions**. Every table below therefore prints rows, positions and the fatal
*count* together, because a fatal rate on 6 rows from 1 position is not a rate (D-308: a
per-pair maximum of +0.586 built on 3 fatal calls, withdrawn).

**Fatal label**: LFC below the 5th percentile of non-targeting control guides for that
(editor, cell line) pair — be3/A375 −0.88244, be3/HA1E −0.63979, be3/HAP1 −0.83590,
be3/MELJUSO −0.83232, be3/OVCAR8 −0.89146, be4/A375 −0.93165. Copied from
`features/baseline_results.json` `_meta`, not refitted.

**And the label is one-sided** (D-045): a near-zero LFC is ambiguous between "tolerated"
and "never edited", at an editing-failure rate of roughly a third. So every "tolerated"
cell below is contaminated at an unknown rate, and the contamination is not random — it
tracks guide efficiency, which is sequence context, which correlates with everything.

---

## 1. The hydrogen-bond assignment: what I built, and the three checks it passed

`approx_secondary_structure` in `features/residue_annotation.csv` cannot be used for this
question, and this is measurable rather than arguable. The column is produced by a
two-box rule on φ and ψ (`features/annotate.py` lines 160–175, read FULL), so it is φ and
ψ wearing a different name — one witness speaking twice (D-034). On proline rows the
consequence is extreme:

| call | rows called, of 2,448 usable | base rate | recall of UniProt experimental | precision inside the annotated subset |
|---|---|---|---|---|
| `approx_strand` | 1,811 | **73.98%** | 0.4815 (78/162) | 0.7222 |
| my DSSP **E or B** | 84 | 3.43% | 0.2963 (48/162) | **1.0000** (48/48) |
| `approx_helix` | 547 | 22.34% | 0.9167 (198/216) | 0.6735 |
| my DSSP **H, G or I** | 300 | 12.25% | 0.8889 (192/216) | **0.9143** |

`approx_strand` says "strand" to three-quarters of all proline positions, so its agreement
with any strand annotation is close to what a constant would score. A real hydrogen-bonded
β-bridge exists at **13 of 413 positions**. The dihedral column was never wrong; it was
measuring the *extended basin*, which includes polyproline II — the left-handed extended
conformation prolines genuinely prefer — and calling it "strand". My DSSP buys 24 points
of helix precision for 3 points of recall, and on strand it buys 28 points of precision
for 19 of recall.

Precision here is computed only over rows that carry an experimental annotation at all
(414 of 2,448 usable rows, 70 distinct positions, 23 genes), so "precision 1.0000" means
48 of 48 such rows, not 48 of 48 strands in the panel. **What this check does NOT cover**:
the UniProt Helix / Beta strand / Turn features come from experimental structures of these
proteins, but possibly of a fragment, a different isoform, or a complex, and the ranges
are inclusive, so a proline at the edge of an annotated helix counts as inside it.

### Check 1 — my backbone angles reproduce the existing pipeline's

φ computed from the downloaded models agrees with `features/residue_annotation.csv`'s
`phi_deg` on **2,448 of 2,448 rows, maximum absolute deviation 0.1°, 0 rows above 1°**.
Two implementations, one answer, which is the only kind of agreement that counts (D-034).

### Check 2 — my dihedral routine reproduces an independent library, and this caught a real bug

Compared against `Bio.PDB.vectors.calc_dihedral` on all 187 interior residues of HRAS,
φ, ψ and ω together: **561 angles, 0 mismatches above 0.01°**. The first version of my
routine was **sign-flipped on every residue**, and nothing in the project's own data would
have caught it, because the flip is invisible to any symmetric summary. It was caught only
by running a second implementation. The fix is a leading minus sign, recorded in the
source.

### Check 3 — the assignment recovers proline's textbook behaviour from hydrogen bonds alone

Every residue at pLDDT ≥ 70 in the 46 predicted models, prolines against all residues:

| DSSP code | prolines | all residues | proline fraction | all fraction | enrichment |
|---|---|---|---|---|---|
| **H** α-helix | 143 | 8,147 | 19.75% | 49.57% | **0.398** |
| **E** β-strand | 50 | 2,360 | 6.91% | 14.36% | **0.481** |
| **B** isolated bridge | 3 | 173 | 0.41% | 1.05% | 0.394 |
| **G** 3₁₀-helix | 44 | 800 | 6.08% | 4.87% | 1.249 |
| **T** turn | 209 | 2,888 | 28.87% | 17.57% | **1.643** |
| **-** none | 273 | 2,039 | 37.71% | 12.41% | **3.040** |
| total | 724 | 16,436 | | | |

Proline is depleted 2.5-fold in α-helix and 2.1-fold in β-strand, and enriched 3.0-fold in
coil and 1.6-fold in turn — the textbook result, recovered by an algorithm that reads only
N, Cα, C and O coordinates and knows nothing about residue identity. **What this check
does NOT cover**: it shows my implementation behaves like DSSP on real-looking input. It
does not show these predicted models match any experimental structure of these 47
proteins, and it cannot — they are predicted, every one.

### Check 4 — the backbone itself was read correctly

C(i−1)–N(i) peptide bond length over 25,413 bonds: minimum **1.311 Å**, median **1.337 Å**,
maximum **1.390 Å**, **0 bonds above 1.5 Å**. This matters because an unusual ω could be a
parsing artefact; a correct bond length everywhere says it is not.

---

## 2. The class table

Priority order: no usable structure → pLDDT below floor → *cis* → helix → strand/extended
→ coil. The pLDDT gate comes **first**, and that ordering is itself a finding (§4).

| class | rows | positions | genes | fatal | fatal rate | P→L rate | P→F rate | P→S rate |
|---|---|---|---|---|---|---|---|---|
| low confidence / disordered (pLDDT < 70) | 1,465 | 223 | 29 | 81 | 5.53% | 5.93% (47/793) | 7.03% (32/455) | 0.92% (2/217) |
| strand or polyproline-extended | 509 | 82 | 31 | 27 | 5.30% | 5.56% | 7.47% | 0.00% (0/83) |
| no usable structure | 198 | 33 | 3 | 51 | **25.76%** | 26.67% | 31.67% | 0.00% (0/18) |
| coil / turn, other | 186 | 29 | 17 | 35 | **18.82%** | 1.39% (1/72) | **30.56%** (22/72) | 28.57% (12/42) |
| **helix N-terminal cap** | 174 | 28 | 16 | 28 | **16.09%** | **0.00%** (0/72) | **41.67%** (25/60) | 7.14% (3/42) |
| helix-interior kink | 108 | 17 | 12 | 10 | 9.26% | 4.17% | 22.22% | 0.00% (0/24) |
| ***cis*-proline** | 6 | **1** | 1 | 0 | 0.00% | 0.00% | — | — |
| **all** | **2,646** | **413** | 46 | 232 | **8.77%** | 7.04% | 13.89% | 3.99% |

### Reading it honestly

**The spread looks like a result and is not one.** Take the headline cell: helix
N-terminal cap, 16.09% fatal against 8.77% overall, a 1.83× lift. Split it by
substitution and it vanishes into one corner — **0 of 72 P→L rows are fatal, 25 of 60
P→F rows are**. P→F is 13.89% fatal across all 2,646 rows regardless of geometry, so
what the class contains is P→F rows, and the class's lift is the substitution's lift
concentrated by composition. The same pattern runs through coil/turn (P→L 1.39%, P→F
30.56%) and helix-interior kink (4.17% vs 22.22%). **Within every class, P→F is 3–30×
more fatal than P→L**, and the class adds nothing on top of that.

Why would P→F be more fatal than P→L irrespective of geometry? Because it is a bigger
chemical change: phenylalanine's side chain is a flat benzene ring, +134 Å³ on proline
and rigidly planar; leucine is +55 Å³ and flexible; serine is −20 Å³ and small and polar.
That is a volume and packing story the existing physics baseline already has. **It is not
the hinge story this question was asked about.**

**`no_structure` at 25.76% is pure gene composition.** All 198 rows come from 3 genes
(NF1 96 rows / 16 positions, BRCA2 90 / 15, PELP1 12 / 2). BRCA2 and NF1 are long tumour
suppressors; D-038 established that every per-gene criterion in this project turns out to
be downstream of protein length. This cell is a fact about which proteins AlphaFold could
not model, nothing more.

**The *cis*-proline class is 6 rows from 1 position in 1 gene.** It is reported for
completeness and carries no information. §4 explains why, with the denominator.

---

## 3. The three mechanisms, measured and separated

### 3a. The restored hydrogen-bond donor: measured, and it is nearly inert

The question's premise is that removing a proline **adds** a hydrogen-bond donor. I made
that counterfactual explicit rather than assuming it: for every proline I placed the amide
hydrogen exactly where DSSP would place it for a non-proline (1.0 Å from N along the unit
vector from the preceding carbonyl oxygen to its carbon), then computed the Kabsch–Sander
energy from that hydrogen to every carbonyl within 9 Å. The result is the energy the bond
*would* have, on the backbone exactly as AlphaFold built it.

**The yardstick** — this number is meaningless without it. Strongest donor energy per
residue at pLDDT ≥ 70, in the same 46 models:

| DSSP class | **real** donors (non-proline) median | n | fraction below −2.0 | **counterfactual** proline donors median | n | fraction below −2.0 |
|---|---|---|---|---|---|---|
| **H** α-helix | **−2.215** | 8,031 | 60.9% | **−0.397** | 143 | **0.0%** |
| **E** β-strand | −2.324 | 2,358 | 60.9% | −0.353 | 50 | 0.0% |
| **G** 3₁₀-helix | −1.146 | 756 | 20.4% | −0.329 | 44 | 0.0% |
| **T** turn | −0.845 | 2,691 | 19.4% | −0.293 | 211 | 0.0% |
| **-** none | −0.375 | 1,770 | 19.2% | — | — | — |

**A real α-helical donor is worth a median −2.215 kcal/mol. The donor restored by removing
a proline, at a proline sitting inside an α-helix, is worth −0.397 — 5.6-fold weaker, and
not one of the 143 reaches −2.0.** At the Kabsch–Sander cut-off of −0.5 kcal/mol, only
**347 of 2,448 usable rows (14.2%, 51 of 413 positions)** have a satisfied restored donor,
and at −1.0 kcal/mol that falls to **6 rows, 1 position**.

**Two readings, and both must be stated.**
*The physical reading*: AlphaFold built this backbone knowing a proline was there, so the
carbonyl that would have accepted the bond is rotated away and the helix is kinked. That
is a *quantitative statement of the kink*: proline does not merely fail to donate — the
local geometry has adapted so that nothing is waiting for a donor. The hydrogen-bond
deficit is already paid for in the fold.
*The limitation reading, which is the one that matters*: **no relaxation is performed.**
A real P→L substitution lets the backbone move, and a carbonyl 0.5 Å out of position
would swing into place. So **−0.397 is a lower bound on the hydrogen bond a real
substitution would form, not an estimate of it.** The 5.6-fold gap is too large to be
entirely rotamer noise, but I cannot apportion it between "the fold has no acceptor there"
and "the acceptor needs to move half an Ångström". **This single limitation is enough on
its own to make the hydrogen-bond axis unusable as a discriminator**, and the sweep below
confirms it empirically.

### 3b. The freed hinge: it exists, and it does not predict

A proline inside a hydrogen-bonded element is a constrained hinge; a proline in coil is
not. By DSSP class the restored donor is satisfied far more often inside a helix (34.88%
of 258 rows in H, 41 positions) than in coil (11.44% of 1,722 rows, 263 positions), turn
(12.28%) or strand (15.38%) — a 3.05-fold difference in the expected direction, which is
the sharpest internal validity signal in this unit. **But it does not transfer to the
label**: helix-interior kink is 9.26% fatal against 8.77% overall.

The finer prediction fails outright. Proline is said to be favoured in the *first turn* of
a helix, where there is no preceding backbone to hydrogen-bond to, so the restored donor
should be unsatisfied at position N1 and increasingly satisfied deeper in. Measured:

| residues from the helix N-terminus | rows | positions | restored donor satisfied | fatal |
|---|---|---|---|---|
| 0 | 138 | 23 | 21.74% | 20 (14.49%) |
| 1 | 54 | 8 | 0.00% | 6 (11.11%) |
| 2 | 48 | 7 | 62.50% | 6 (12.50%) |
| 3 | 6 | 1 | 0.00% | 0 |
| 5 | 18 | 3 | 66.67% | 0 |

**Non-monotone, on 1–23 distinct positions per cell, with a gap at distance 4.** There is
no usable distance-from-helix-terminus axis in this data, and I am stating that rather
than selecting the two cells that rise.

### 3c. The pre-proline distortion: the largest real effect here, and its confound

The residue *before* a proline is pushed out of the α-helical basin. Measured over all
residues at pLDDT ≥ 70 in the 46 models (α basin defined as φ in [−160, −20] and ψ in
[−120, +50]; ζ basin as φ in [−180, −90] and ψ in [+40, +100]):

| group | n | in α basin | in ζ basin |
|---|---|---|---|
| all residues | 16,527 | 64.19% | — |
| residues before a proline | 715 | **14.55%** | — |
| all residues (no pLDDT gate) | 25,485 | 47.70% | 2.11% |
| residues before a proline (no gate) | 1,653 | 6.78% | **5.87%** |

A 4.4-fold α-basin depletion and a 2.8-fold ζ enrichment. **But the obvious alternative is
that pre-proline residues are concentrated in loops because proline is, and loop residues
are not in the α basin either.** Repeating the comparison *inside each DSSP class*,
prolines themselves excluded, pLDDT ≥ 70:

| DSSP class | pre-proline in α | other in α | ratio | pre-proline in ζ | other in ζ |
|---|---|---|---|---|---|
| **H** α-helix | 75/75 = 100% | 7,940/7,956 = 99.80% | **1.002** | 0.0% | 0.03% |
| **G** 3₁₀ | 14/14 = 100% | 708/742 = 95.42% | **1.048** | 0.0% | 0.13% |
| **T** turn | 9/304 = 2.96% | 991/2,385 = 41.55% | **0.071** | **19.08%** | 2.14% |
| **-** none | 0/206 = 0.00% | 499/1,561 = 31.97% | **0.000** | **8.25%** | 2.24% |
| **E** strand | 0/59 | 0/2,299 | — | 5.08% | 1.39% |

**So the global 4.4-fold depletion was mostly composition, and a real within-class effect
survives in exactly the non-helical classes**: inside turns the pre-proline residue is
14-fold depleted of the α basin and 8.9-fold enriched in ζ; inside a hydrogen-bonded
helix there is no restriction my basin can see at all (75 of 75). That makes physical
sense — in a helix the hydrogen-bond ladder fixes the conformation and the ring is
accommodated; in a loop the ring's Cδ atom is the only thing setting the neighbour's
shape — but my basin boundaries are my own, chosen to be coarse, and a proper test is a
two-dimensional density comparison against a published pre-proline contour set, which I
did not do.

**This is the clearest in-unit instance of the project's own rule that one metric's zero
is not an absence.** My first measure was ζ enrichment with a loose φ window: 8.29% for
measured proline rows against 6.08% for all residues, a 1.36× lift, which I would have
written up as "the pre-proline effect is not detectable in these predicted models". The
second measure, asking the question the other way round — is the α basin *depleted*? —
found a 14-fold effect. The zero was a property of the measure.

---

## 4. *Cis*-prolines: the required honest statement, with the denominator both ways

**ω over every proline in the 46 predicted models, |ω| < 90° counted as *cis*:**

| pLDDT band | prolines | *cis* prolines | *cis* fraction | **all residues** | all *cis* | all fraction |
|---|---|---|---|---|---|---|
| < 50 | 676 | 180 | **26.63%** | 6,850 | 1,130 | **16.50%** |
| 50–70 | 251 | 30 | 11.95% | 2,130 | 49 | 2.30% |
| 70–90 | 295 | 8 | 2.71% | 5,075 | 8 | 0.158% |
| ≥ 90 | 429 | 14 | 3.26% | 11,358 | 15 | 0.132% |
| **all bands** | **1,651** | **232** | **14.05%** | **25,413** | **1,202** | **4.73%** |

**And in our 2,646 measured rows: 306 rows (44 positions) have |ω| < 90° before the
confidence gate; 6 rows (1 position, 1 gene) have it at pLDDT ≥ 70.**

**The required statement, and it is more specific than "AlphaFold rarely predicts
*cis*-prolines".** The near-zero *cis* count in our measured set is a property of the
**predictor and of our position sample, not of these proteins**, and the mechanism is
visible in the table:

1. **Below pLDDT 50 the predictor emits non-*trans* peptide bonds for EVERY residue type
   at 16.50% (1,130 of 6,850).** A 16.5% *cis* rate across all twenty amino acids is not
   biology; it is a model placing a disordered segment in whatever conformation minimises
   its loss. Prolines inherit it at 26.63% because prolines are concentrated in disordered
   regions (3.04× enriched in coil, §1 check 3).
2. **Above pLDDT 70 the predictor is nearly *trans*-only: 0.158% and 0.132% of all
   residues.** For prolines specifically it gives 22 of 724 = **3.04%**. So AlphaFold does
   not refuse *cis*-prolines in confident regions; it places them at about 3%.
3. **The 6-row count in our measured set is therefore driven by the sample, not the
   predictor.** We have 157 distinct proline positions at pLDDT ≥ 70; at a 3.04% rate
   that is an expectation of about 5 positions, and we observe 1. On that denominator,
   1 against an expectation of 5 is not a finding in either direction.
4. **I did not open a primary source for the experimental *cis*-proline frequency in real
   structures.** Searches of PubMed for the standard surveys returned no record I could
   open, and I will not quote a figure from memory. So the comparison "3.04% predicted
   against X% observed" is **NOT MADE HERE**, and anyone extending this must open that
   source. What the table above establishes without it: the *cis* rate in these models is
   a monotone function of the model's own confidence, falling 125-fold from the lowest
   band to the highest, and that alone makes a *cis* call below pLDDT 70 uninterpretable.
5. **The peptide bonds are geometrically sound** (median 1.337 Å, 0 of 25,413 above
   1.5 Å), so these ω values are real features of the models, not a parsing error.

**Consequence for the deliverable**: the *cis*-proline class is reported and is empty of
information. A worker must **not** emit a *cis* call below pLDDT 70, and above it the class
is too small to carry a rule in this box.

---

## 5. The sweeps — every constant varied, and published with the result

### 5a. Hydrogen-bond energy cut-off (the Kabsch–Sander default is −0.5 kcal/mol)

Rows whose restored counterfactual donor is "satisfied" at each cut-off, with the fatal
rate on each side:

| cut-off (kcal/mol) | satisfied rows | satisfied **positions** | satisfied fatal | rate | unsatisfied rows | rate | Δ (pp) |
|---|---|---|---|---|---|---|---|
| −0.1 | 1,877 | 293 | 141 | 7.51% | 571 | 7.01% | +0.50 |
| −0.2 | 1,409 | 221 | 123 | 8.73% | 1,039 | 5.58% | +3.15 |
| −0.3 | 929 | 144 | 78 | 8.40% | 1,519 | 6.78% | +1.62 |
| −0.4 | 568 | 85 | 47 | 8.27% | 1,880 | 7.13% | +1.14 |
| **−0.5** (default) | **347** | **51** | 28 | 8.07% | 2,101 | 7.28% | **+0.79** |
| −0.75 | 47 | **7** | 11 | **23.40%** | 2,401 | 7.08% | **+16.32** |
| −1.0 | 6 | **1** | 0 | 0.00% | 2,442 | 7.41% | −7.41 |

**The sweep kills the rule, and it is important to see how.** The sequence of deltas is
+0.50, +3.15, +1.62, +1.14, +0.79, **+16.32**, **−7.41** — non-monotone, and it changes
sign. A constant whose sweep is non-monotone is fitting noise. The eye-catching cell is
−0.75 kcal/mol: 23.40% fatal against 7.08%, a 16-point gap. It rests on **47 rows, 7
distinct positions, 11 fatal calls**. That is the YAP1 trap exactly (D-308: +0.586 from 3
fatal calls, withdrawn), and the next step of the same sweep inverts the sign on 1
position. **Had the constant not been swept, −0.75 would have been chosen and reported as
a finding.** It is the strongest argument in this unit for D-038's standing rule.

### 5b. pLDDT floor

| floor | rows | positions | genes | fatal | fatal rate | helix rows | strand rows | coil rows | *cis* rows (positions) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 2,448 | 380 | 45 | 181 | 7.39% | 300 | 84 | 2,064 | 306 (44) |
| 50 | 1,345 | 215 | 43 | 110 | 8.18% | 300 | 84 | 961 | 54 (7) |
| **70** | **983** | **157** | 40 | 100 | **10.17%** | 282 | 84 | 617 | **6 (1)** |
| 80 | 845 | 135 | 38 | 96 | 11.36% | 270 | 66 | 509 | 6 (1) |
| 90 | 581 | 94 | 32 | 81 | 13.94% | 162 | 36 | 383 | 6 (1) |

The fatal rate is **monotone** in the floor: 7.39 → 8.18 → 10.17 → 11.36 → 13.94%. That is
the one monotone trend in this unit, and it is *not proline-specific*: confident structure
means ordered structure, and ordered regions are likelier to be load-bearing in any
protein for any substitution. It is a confidence feature, not a proline feature, and the
existing baseline already has pLDDT. The floor costs 60% of the rows and 54% of the
positions to buy it.

---

## 6. The one surviving candidate, and the four tests that killed it

ψ(i−1) in the ζ basin ([+40°, +100°]) is the only axis that separated fatal from tolerated
and survived substitution-type stratification in all three types:

| group | rows | positions | genes | fatal | rate | P→L | P→F | P→S |
|---|---|---|---|---|---|---|---|---|
| ψ(i−1) **in ζ** | 203 | **32** | 18 | 33 | **16.26%** | 10.26% | 26.67% | 13.85% |
| ψ(i−1) not in ζ | 2,245 | 348 | 44 | 148 | 6.59% | 4.81% | 11.40% | 2.33% |
| ratio | | | | | **2.47×** | 2.13× | 2.34× | 5.94× |

Three substitution types, same direction, ratios 2.13–5.94. It has a mechanism (§3c): the
ζ basin marks the positions where the proline's third effect — the strain it imposes on
its predecessor — is actually operating. **And it fails four of the five remaining
controls.**

**Control 1 — predicted-structure confidence. Largely fatal to the claim.**
ζ rows have median pLDDT **88.9** with 76.35% at ≥ 70. Non-ζ rows have median **52.3**
with 36.88%. The ζ group *is* the confident subset, and §5b shows the floor alone lifts the
fatal rate from 7.39% to 13.94%. Inside pLDDT strata the contrast does persist (ratios
7.36, 2.63, 2.03; 2.18 at ≥ 70), so it is not *entirely* confidence — but the cells are
2–16 positions each.

**Control 2 — guide count. Fatal.**
| stratum | ζ rate | non-ζ rate | ratio | ζ positions |
|---|---|---|---|---|
| 1 guide (2,047 rows) | 17.88% | 7.23% | **2.47×** | 28 |
| ≥ 2 guides (401 rows) | 4.17% | 3.45% | **1.21×** | 4 |

**The contrast exists only in the 84% of rows resting on a single guide and disappears
when a second guide is available.** A second guide is the one thing that distinguishes a
real depletion from an editing or measurement artefact (D-045: a near-zero LFC is
ambiguous between tolerated and never edited). Whatever the single-guide rows measure, it
is not reproduced where there is corroboration. The ≥2-guide cell is 4 positions, so this
is a failure to replicate rather than a refutation — but a claim that lives only where
corroboration is absent is not a claim.

**Control 3 — gene. Fatal, and it is the only composition-free test.**
17 genes carry rows on both sides. ζ is the **more** fatal side in **6**, the **less**
fatal side in **8**, equal in **3**. Indistinguishable from chance. D-204 is explicit that
within-gene is the only composition-free test, after this project produced two *opposite*
significant results from one data set by controlling one confound and leaving another.

And the six genes where ζ *is* higher are worse than a coin flip, because of what they are:

| gene | ζ positions | ζ fatal | ζ rate | non-ζ positions | non-ζ fatal | non-ζ rate |
|---|---|---|---|---|---|---|
| **NF1** | **2** | 9 | 75.0% | 2 | 0 | 0.0% |
| STEAP3 | 2 | 9 | 75.0% | 7 | 0 | 0.0% |
| TFRC | 3 | 6 | 33.3% | 5 | 0 | 0.0% |
| NUDT5 | **1** | 5 | 83.3% | 2 | 5 | 41.7% |
| PAX8 | 2 | 3 | 25.0% | 9 | 7 | 10.6% |
| PEX6 | 3 | 1 | 5.6% | 22 | 1 | 0.8% |

**All 33 ζ fatal calls in the whole panel come from these 13 positions**, and the largest
single contributor is **NF1 — the gene whose structural model is a 593-residue isoform
with 19 mismatched positions** (§8). NF1 has 4 authenticating proline positions in total,
so 2 of those 4 carry 27% of the entire effect. Against that, the eight genes where ζ is
the *less* fatal side include PIK3CA (0 of 3 ζ positions fatal against 25.0% on 8 non-ζ
positions), HPRT1 (0 of 1 against 38.9% on 3) and BRCA1 (0 of 1 against 10.3% on 12).
The axis is 13 positions in 6 genes against 10 contrary positions in 8 genes. That is not
a finding; it is the shape noise takes when 413 positions are split 20 ways.

**Control 4 — cell line. Not a control at all, and this is the trap worth naming.**
The contrast holds in all five cell lines (ratios 1.76, 2.06, 2.29, 2.66, 3.24). That
looks like five-fold replication and it is **one** estimate: all five lines measure the
**same 32 ζ positions**. Five readings of one position set built the same way is one
reading (D-034). I include this because the per-cell-line table is the most persuasive
thing in the unit and it is worth nothing.

**Control 5 — protein length (D-038). Passes.**
Row-weighted median protein length 760 for ζ rows against 806 for non-ζ; per-gene medians
532 (18 genes) against 461 (44). No length skew. This is the one confound the axis is
clean on, and it is not enough.

---

## 7. Named hydrogen-bond partners and distances — the curated product

`Q2-proline_classes.csv` carries, per row:

| requirement | coverage |
|---|---|
| strongest **real** donor to the proline's own carbonyl oxygen, named with its Kabsch–Sander energy and the O···N distance | **2,238 of 2,646 rows (84.6%), 349 of 413 positions** |
| strongest **counterfactual** acceptor for the restored amide hydrogen, named with its energy, H···O and N···O distances | **2,262 rows (85.5%), 350 positions** |
| strongest donor of residue i−1 and of residue i+1, named with energy | 2,448 usable rows |
| φ, ψ, ω of the proline; ψ(i−1); φ(i+1) | 2,448 rows, **ψ(i−1) present for all 2,448** |
| DSSP code at i−1, i, i+1; helix element length and position within it | 2,448 rows; helix fields on 300 rows |
| the 4-turn and 3-turn acceptor flags that define a helix | 2,448 rows |
| UniProt experimental secondary structure | **450 rows, 70 positions, 23 genes** |

Partner names are given as the one-letter amino acid plus the model residue number, e.g.
`I21`, `L17`. The naming is of the **predicted** model's residues; it is a computed label,
never observed.

**Why 408 rows have no named partner**: 198 have no usable structure (§8) and 210 have no
bonding partner at negative energy within 9 Å — an exposed proline in a disordered tail
with nothing nearby. That second figure is a real zero with a measure attached: *no
backbone carbonyl within 9 Å Cα–Cα at negative Kabsch–Sander energy*. It would miss a
partner at 9.5 Å, and it says nothing about side-chain or water-mediated bonds, which this
method cannot see at all.

---

## 8. Two data defects found, and what they cost

Both were caught by a **mechanical assertion** — does the model's residue at the mapped
position actually equal the screen's reference amino acid? — not by inspection. The
script is `scripts/Q2-check_numbering.py`.

**Defect 1 — NF1's structural annotation comes from a 593-residue isoform model.**
`features/cache/NF1.json` records `alphafold_entry: AF-P21359-5-F1`, `uniprot_end: 593`.
The AlphaFold Database interface for accession P21359 returns, as its **first** hit, the
model for isoform **P21359-5**, which is 593 residues; the canonical neurofibromin is
2,839 and has **no AlphaFold Database model at all** (the API returns only isoforms -5,
-4 and -3). The features pipeline took the first hit. Measured cost:

- Over all 2,818 NF1 annotation rows, **593 map into the model and 574 of those 593 have a
  matching reference amino acid** — so **19 NF1 positions carry the structural columns of
  a different residue**, a silent 3.2% misannotation of NF1's structure fields generally.
- For NF1's **proline** rows specifically the damage is containment rather than
  corruption: 4 of 20 positions (24 of 120 rows) are inside the model and all 4
  authenticate as PRO with matching pLDDT; the other 16 positions (96 rows) have empty
  structure fields. **No NF1 proline row in this deliverable carries another residue's
  geometry.**
- D-300 records that the screen numbers NF1 by isoform **P21359-2**, which is a third
  isoform again. So NF1 has three different sequences in play. **Recommendation: NF1's
  structural columns should be withdrawn project-wide pending a numbering reconciliation**,
  and this is for the emperor, not for me.

**Defect 2 — BRCA2 has no AlphaFold Database model.** `features/cache/BRCA2.json` records
`"error": "api: <HTTPError 404: 'Not Found'>"`. BRCA2 (P51587) is 3,418 residues, above
the Database's single-fragment limit. Cost: **90 rows, 15 proline positions, no structure
of any kind**. BRCA2 is one of proto5's candidate target genes (D-048), so a skill that
needs backbone geometry is blind on it and must abstain rather than guess.

**Defect 3, smaller — PELP1 fails authentication at 2 positions.** The screen numbers
PELP1 by `ENSP00000301396`; the model is `AF-Q8IZL8-F1`. At 2 proline positions (12 rows)
the model residue is VAL and SER where the screen says PRO. Those rows are excluded. The
whole-gene check passes (1,130 of 1,130 mapped positions match), so this is a local
isoform difference, correctly caught.

**Net**: **2,448 of 2,646 rows (92.5%), 380 of 413 positions, 45 of 46 genes** carry a
structure that authenticates.

---

## 9. What a worker should build, in one sentence

Not a proline rule. Build the **hydrogen-bond assignment as a shared service** — it is
validated, it is strictly better than `approx_secondary_structure`, and Q3 (beta-branch
introduction inside a hydrogen-bonded element) and Q4 (buried charge with a named partner)
both need it — plus a **proline abstention** that refuses to speak on proline rows below
pLDDT 70 and on the three defective genes. `Q2-proline-SPEC.md` is precise about both.

---

## 10. WHAT THIS CONTRIBUTION CANNOT SAY

This section is the useful one. Nine confident conclusions have been retracted on this
project and an honest version of this list would have caught every one.

**It cannot say that proline loss is predictable from what the proline was doing.** That
was the question and the answer is no. 2,646 rows, 413 distinct positions, 46 genes, and
every class contrast reduces to substitution type (P→F 13.89% against P→S 3.99%
everywhere), to predicted-structure confidence (fatal rate monotone in the pLDDT floor,
7.39% to 13.94%), to gene composition (the 25.76% cell is 3 genes), or to the single-guide
subset. A worker who builds the class table as a predictor will reproduce the existing
baseline's volume feature wearing a geometry costume.

**It cannot say the hydrogen-bond axis is dead — only that it is dead on an unrelaxed
predicted backbone.** The counterfactual donor scores a median −0.397 kcal/mol where a
real α-helical donor scores −2.215, and I cannot separate "the fold has no acceptor there"
from "the acceptor is half an Ångström from where it would relax to". Everything in §3a is
a **lower bound**. A proper test needs side-chain and backbone relaxation, which is a
force field, which is not first principles and is not in this box.

**It cannot say anything about proline *introduction*.** 0 of 19,578 missense rows, because
a proline codon is CCN and a cytosine editor only destroys cytosines. Every statement here
is one-directional and unfalsifiable in reverse inside this box.

**It cannot say there are no *cis*-prolines in these proteins.** It says 22 of 724 prolines
at pLDDT ≥ 70 are *cis* in the **predicted** models (3.04%), that 232 of 1,651 are *cis*
across all confidence bands (14.05%), and that 180 of those 232 sit below pLDDT 50 where
the predictor emits non-*trans* bonds for all residue types at 16.50%. It does **not**
compare those figures to the experimental frequency, because I could not open a primary
source for it. If the experimental rate is near 5%, AlphaFold under-predicts; if near 3%,
it does not. I do not know which, and neither does anyone reading this file.

**It cannot say my DSSP implementation equals DSSP.** It is a transcription from two
readable implementations of a paper I could not open (Wiley returned HTTP 403; tagged
NOT-OPENED). It reproduces the pipeline's φ to 0.1°, Biopython's dihedrals to 0.01°, and
proline's textbook secondary-structure preferences. It does **not** implement β-bulge
merging, β-ladder and sheet labelling, ladder pruning at the minimum strand length, or the
'S' bend code, and it has never been diffed against a real DSSP output file because no
DSSP binary exists on this machine. Its B-versus-E split is my own consecutive-run rule.
Anywhere the sheet topology matters, it is unvalidated.

**It cannot say the two implementations I transcribed from corroborate each other.**
ksdssp and PDB-REDO/dssp agree exactly on the energy formula, and both are descendants of
the same 1983 paper. That is agreement on **transcription**, not independent corroboration
of the physics (D-034). One paper, read twice.

**It cannot say the pre-proline effect is a Ramachandran restriction.** It says the residue
before a proline is 14-fold depleted of a coarse α-basin inside turns and absent from it in
coil, with no effect inside helices. The basin boundaries are mine, chosen round. The
correct test is a two-dimensional density comparison against a published pre-proline
contour set and I did not run it.

**It cannot say the per-cell-line consistency means anything.** Five cell lines, same 32
positions, one estimate.

**It cannot say the "tolerated" rows are tolerated.** D-045: a near-zero LFC is ambiguous
between tolerated and never edited at an editing-failure rate of roughly a third. Every
non-fatal cell above is contaminated at an unknown, non-random rate.

**It cannot say NF1's or BRCA2's structural columns are safe.** 19 NF1 positions carry
another residue's geometry; BRCA2 has no model. I checked only the proline rows in detail.
**Every other Track 1 and Track 3 result that uses NF1's structural columns should be
rechecked**, and I am naming that rather than fixing it, because it is outside this
question.

**It cannot say anything about conservation, other species, the cell line, the pathway,
essentiality, whether the edit happened, side-chain rotamers, water-mediated hydrogen
bonds, or ligand and metal sites.** Tracks 2 and 3, and in two cases nothing we hold.

**It has produced no MCC and should not.** No skill was tuned here; `ffff-proto5` was not
touched and its `private/` was not read; the validation box `ffff-val` does not yet exist,
so every number above is counting and curation on the panel-wide curated files, which
HIERARCHY.md permits and which is **not** a score. The honest expected contribution of
this question to the +0.091 bar is **zero or negative**, and the reason to have asked it
is that we now know that for 13.5% of the missense rows instead of guessing.

---

## Provenance, in one block

Resource guard at the start of this unit: **WARN** (ram_free 23.6 GB / 19%, cpu 56%, 57
Claude processes, C: 26.1 GB free, D: 3.9 GB free); re-checked mid-unit: WARN. Work
proceeded in reduced mode under the standing rule, one unit at a time, each saved to disk.
The 46 predicted models (16 MB) went to `C:\Temp\ffff-track1\pdb\`, not the repository.

Full chain of custody with read methods: **`Q2-proline_classes-COLUMNS.md`**.
