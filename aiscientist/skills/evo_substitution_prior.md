# `evo_substitution_prior` — the family-derived prior over all 380 substitutions, with a falsifiability flag

Track 2 (evolutionary; sequence and structure to function), Queen 5's question. Built 2026-12-02.
Code: `aiscientist/skills/evo_substitution_prior.py`. Harness adapter:
`aiscientist/skills/evo_substitution_prior_adapter.py`. Data: `aiscientist/track2-evolutionary/prior/`.

**Every abbreviation is spelled out at first use, in this document, including ones that appear
elsewhere in the project.** A document is read alone.

---

## The point, before the depth

1. **It runs.** 35 of 35 of the specification's acceptance tests pass; the adapter's 10 of 10
   pass; and the project's own `harness/score_skills_on_val.py` scores it on the real validation
   box.
   Commands and real output are in §7.
2. **The score is a negative result, and that is the finding.** On the real validation box
   `ffff-val`, through the project's own scorer, the prior's ordering reaches **AUROC +0.483** over
   **50** labelled held-out missense changes (32 fatal, 18 tolerated) against a chance value of
   **0.500**. On the broader 44-gene validation split its mean missense Matthews correlation
   coefficient is **−0.0267** where the physics baseline on exactly the same 16,633 rows reaches
   **+0.0884** — **−6%** of the **+0.441 pooled** estimated ceiling. Confirmed three independent
   ways (§4.3), so it is not one measure's accident.
3. **The deliverable that stands is the falsifiability flag, not the score.** For any of the 380
   substitutions the skill returns a number *plus* a hard statement of whether this box can ever
   test it. **352 of 380** have no measured row here, **348** are chemically unreachable by our
   cytosine base editors, and **proline is introduced in 0 of 19,578 missense rows** for a reason
   that is about the instrument and not about biology. No screen can give that answer; this can.
4. **The two tracks are independent witnesses, not one.** Spearman between this prior and Track 1's
   physics on the same rows is **+0.0319**. So the evolutionary route is not a repackaging of
   burial — it is a genuinely separate witness that has nothing to say in this box.

---

## 1. What it does

`call(gene, position, ref_aa, alt_aa)` answers, for one amino-acid substitution at one residue of
one protein: **how much does this protein's own evolutionary family avoid that amino acid at that
position**, and **can this box ever test the answer**.

- `ref_aa` is the reference amino acid (the one the protein normally has there), `alt_aa` the
  substituted one, each as a single letter.
- The number is a **log2 odds**: the base-2 logarithm of a ratio. A score of −2 means the family
  uses that amino acid at that position at one quarter of the rate its overall abundance across all
  proteins would predict. 0 means "exactly as often as expected by chance". Positive means more
  often than expected.
- It answers for **all 380 ordered substitutions** (20 reference amino acids × 19 alternatives), not
  only the ones the experiment can make.

**The thing only this track can give.** Our screen uses **cytosine base editors** — enzymes that
chemically convert one DNA letter, cytosine (C), into another, thymine (T), at a targeted spot
without cutting the DNA. Because the only chemistry available is C→T (and, read on the opposite
strand, G→A), most amino-acid substitutions are simply unmakeable. The clearest case: **proline is
never introduced, in 0 of 19,578 measured missense rows**, because every codon that encodes proline
is CCN (cytosine, cytosine, any letter) and an editor that destroys cytosines cannot create one.
That is a property of the instrument, not of biology. The screen is therefore permanently silent
about "what if this residue became a proline" — and an evolutionary alignment is not. This skill
answers, and then **declares the answer unfalsifiable in this box**, which is the honest form of the
answer and the one the screen can never give.

### How to call it

```
# build the compact prior once (reads the alignments, writes ~3.8 MB)
python aiscientist/skills/evo_substitution_prior.py --build

# one query
python aiscientist/skills/evo_substitution_prior.py --query KRAS 12 G D
python aiscientist/skills/evo_substitution_prior.py --query KRAS 12 G P    # unfalsifiable here

# the specification's acceptance tests
python aiscientist/skills/evo_substitution_prior.py --selftest

# score, on the validation split only
python aiscientist/skills/evo_substitution_prior.py --score

# the whole constant grid
python aiscientist/skills/evo_substitution_prior.py --sweep

# as a tool, for an agent
python aiscientist/skills/evo_substitution_prior_adapter.py --tool-spec
python aiscientist/skills/evo_substitution_prior_adapter.py --gene KRAS --position 12 \
    --ref-aa G --alt-aa P
echo '[{"gene":"KRAS","position":12,"ref_aa":"G","alt_aa":"D"}]' | \
    python aiscientist/skills/evo_substitution_prior_adapter.py
```

From Python: `from evo_substitution_prior import call; call("KRAS", 12, "G", "D")`.

---

## 2. How it works, down to the operation on the data

### 2.1 The alignment column

For each residue of each of the 47 panel proteins we have a **multiple sequence alignment**: the
same protein from many other species, written one per line, with gaps inserted so that residues
descended from the same ancestral residue sit in the same column. Reading **down** a column tells
you which amino acids evolution has tolerated at that one spot over hundreds of millions of years.

Two alignments, used as two separate witnesses:

| source | what it is | coverage |
|---|---|---|
| **A** | Ensembl Compara one-to-one orthologue sets — the same gene in other vertebrates | 31,182 of 31,272 screened positions, **99.71%** |
| **B** | Pfam domain family seed alignments — distant relatives that share a structural domain | 13,603 of 31,272, **43.50%**; a Pfam alignment exists only inside a domain, so this is a fact about where domains are, not about data quality |

Sequences are **reweighted** before counting, by the Henikoff rule: a sequence that is at least 80%
identical to *k* others in the file contributes 1/*k*, not 1. Without this, 160 near-identical
mammal sequences would make every column look invariant, and the statistic would measure *which
species have been sequenced* rather than *which residues the protein cannot afford to lose*. The sum
of the weights in a column is **n_eff**, the effective number of independent sequences.

### 2.2 From counts to a probability, and why a pseudocount is not optional

Let `c[x]` be the reweighted count of amino acid `x` in the column and `f[x] = c[x]/Σc` its
frequency. The stored vector is

```
g[x] = Σ_y f[y] · P(x | y)                        what the published matrix expects
p[x] = (α·f[x] + β·g[x]) / (α + β)                the mixture that is stored
α    = max(n_eff − 1, 0)      β = 10 (swept)
score = log2( p[alt] / π[alt] )                   the default score
```

`P(x|y)` is the probability that, given one substitution event starting from amino acid `y`, the
result is `x`. It comes from the **LG matrix** — a substitution model fitted by Le and Gascuel to
3,912 published protein alignments, which encodes which amino-acid swaps evolution makes often
(leucine↔isoleucine, both greasy and similarly shaped) and which rarely (tryptophan↔glycine, a huge
flat aromatic ring for the smallest possible side chain). `π[x]` is amino acid `x`'s overall
equilibrium frequency.

**Why the mixture and not raw frequencies.** A column with 4 effective sequences showing only
alanine would otherwise assign every other amino acid probability exactly 0 and a score of minus
infinity — an infinitely confident claim resting on four sequences. Mixing in `g[x]` makes the claim
fall back toward "evolution at large" exactly in proportion to how little that column holds. It is
the same idea as a Bayesian prior, and the same idea as a doctor who, having seen one patient
respond to a drug, does not conclude the drug always works.

**The generalisable principle, and where else it shows up.** *Shrink an estimate toward a
population mean in proportion to how little data stands behind it.* This is the James–Stein
estimator in statistics, the Laplace rule of succession in probability, the Elo provisional rating
for a new chess player, and the reason a streaming service does not put a film with one five-star
review above one with ten thousand four-star reviews. Anywhere you form an estimate per unit from
few observations per unit, this is the move.

### 2.3 Where the directional information actually comes from — stated because it is easy to oversell

Under any **time-reversible** substitution model (and LG, WAG and Dayhoff all are),
`log2(q(i→j) / q(j→i)) = log2(π(j) / π(i))` **exactly**. So the published matrices order a
substitution against its own reverse *only* by how rare the target amino acid is overall — a median
of 0.695 bits under LG. Every genuinely position-specific and direction-specific piece of
information in this skill comes from `f[x]`, that position's own alignment column, and therefore
inherits that column's `n_eff`. Any document that quotes this prior must say so, or it will be read
as claiming more than it has.

### 2.4 Why a compact object and never a table

A dense table of 31,272 screened positions × 380 ordered substitutions is **11,883,360 rows**. The
D: drive has about 3.7 GB free and this project forbids large files. So the stored object is **one
twenty-number probability vector per position** (31,272 × 20 = 625,440 numbers, 1.2 MB as 16-bit
floats) and any of the 380 is computed on demand. `prior_vectors.npy` holds **probabilities, never
scores**: a score depends on the reference amino acid and on constants that must stay swept, so
storing scores would freeze a choice.

### 2.5 The residue-numbering assertion — the highest-cost failure available here

A prior over 380 substitutions at the wrong residue number is 380 wrong answers at that position.
Four of the 47 panel genes do **not** count along the UniProt canonical sequence (`DECISIONS.md`
D-300): BRCA1 uses isoform P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396.

This is **asserted at build time, not documented**. For each gene and each alignment the build reads
the alignment's own human row at `index − 1` and requires it to equal the screen's reference residue
at **every** screened residue, for each candidate index column; the column that matches 1.0000 is
used and the build exits non-zero if neither does. Measured, this build: `position` matches 1.0000
for all four non-canonical genes, and the crossed pairing against `canonical_position` fails at
**BRCA1 0.7927, HNRNPU 0.3329, NF1 0.5177, PELP1 0.1239** — so the passing test is visibly able to
fail, which is the only kind of passing test worth anything.

72 screened residues (50 in PELP1, 22 in BRCA1) have **no** canonical position at all: they are
isoform-specific residues absent from the canonical sequence. They are kept and answered for, with
`canonical_position = −1`, because the screen measures them and alignment A is indexed by screen
position. Dropping them would have made the skill report `POSITION_NOT_SCREENED` for 72 positions
that *are* screened — a false statement about the data rather than a missing one.

---

## 3. What it is grounded in

| input | what it is | how it was read |
|---|---|---|
| `C:\Temp\ffff-track2\msa\<gene>.A.fasta`, 47 of 47 genes | Ensembl Compara one-to-one orthologue sets, projected character-for-character onto the screen's own residue numbering, built by `aiscientist/track1-firstprinciples/Q2-*.py` | **FULL** (the FASTA files) |
| `…<gene>.B.fasta`, 47 of 47 | Pfam domain family seed alignments, same projection | **FULL** |
| `aiscientist/track2-evolutionary/alignment_depth.csv` | Q2's published per-position depth: `n_seqs`, `n_eff`, `gap_frac`, `n_clades`, `detection_floor` | **FULL** |
| `Q5-exchangeability_380.csv`, `Q5-exchangeability_meta.json` | LG, WAG and Dayhoff(PAML) substitution models as ordered 380-entry quantities, plus each model's equilibrium frequencies | **FULL** |
| `Q5-falsifiability_classes.csv`, `Q5-reachability_summary.json` | all 380 substitutions with editor reachability, panel row counts and a falsifiability class | **FULL** |
| `Q5-calibration_denominators.csv` | the 28 measured substitutions with distinct-change and two-guide-change counts | **FULL** |
| `features/residue_annotation.csv`, `features/reference_sequences.json` | the screen's residue identities, both numbering columns, and the reference sequence per gene | **FULL** |
| `features/residue_features.csv`, `C:\Temp\ffff\curated\guide_lfc.csv` | labels, for calibration only, through `features/baseline.py`'s own functions | **FULL** |

The whole `prior/` directory is **4.15 MB**, of which 1.8 MB is recomputable cache.

All `Q5-*` files are in `aiscientist/track1-firstprinciples/` because the assignment that produced
them named that directory; see `aiscientist/track2-evolutionary/Q5-POINTER-substitution-prior.md`.

**Two conventions copied from Q2 rather than chosen here**, because a second quantity also called
`n_eff` circulating in the project would be worse than either choice: (1) the alignment's own human
row is **excluded** from the counts, since including the query sequence biases every column toward
the residue being asked about; (2) source B is computed **within each Pfam family** and each column
credited to the family with the most residues in it, since a gene's B file packs several families
side by side and pooling them reports an occupied domain column as mostly gaps. The build
**asserts** that these reproduce Q2's published `n_eff` and exits non-zero otherwise. Measured:
source A max|difference| **5e-05** over 31,182 positions, source B **4.8e-05** over 13,603 — which
is the 4-decimal rounding in the published file. **That agreement confirms the implementation and
nothing more.** It is the same method on the same files, so it is one estimate, not two agreeing
ones (`DECISIONS.md` D-034).

Every score this skill returns is **computed**, never observed. The relative solvent accessibility
it reads for the burial confound check is derived from **predicted** AlphaFold structures and is
labelled predicted in `features/residue_annotation.csv`.

---

## 4. The score, measured

### 4.0 On `ffff-val`, the real validation box, through the project's own scorer

`ffff-val` was built by a sibling session (commit `5eef83a`) and `harness/score_skills_on_val.py`
scores every skill adapter against its held-out truth. That is the number to quote, because it is
produced by a scorer this skill's author did not write, on changes this skill's author never chose.

```
$ python -P harness/score_skills_on_val.py --skill evo_substitution_prior
Scoring on ffff-val (the VALIDATION box), never the test box.
50 labelled missense held-out changes over 3 proteins: EEF2, FBXO42, NF1
of them 32 fatal and 18 tolerated

skill                    coverage  called      MCC  uninformed   margin   AUROC  ranked
evo_substitution_prior          -       -        -           -        -  +0.483      50
```

| | value |
|---|---|
| **AUROC on `ffff-val` held-out changes** | **+0.483** (chance = 0.500) |
| changes ranked | **50 of 50** — the skill produced an ordering number for every one |
| binary coverage | **0%**, deliberately — see §6 on why no fatal/tolerated call is emitted |

**AUROC** — area under the receiver operating characteristic curve, spelled out — is the share of
(fatal, tolerated) pairs the skill orders correctly, counting a tie as half. 0.500 is chance, 1.000
is perfect. It is the fairer measure here than a binary call, because `ffff-val`'s held-out set is
stratified 2 : 1 towards fatal by construction while these proteins' measurable fatal rates are
11.6% to 24.4%, so any skill calibrated to the real prior is forced to call most changes tolerated
and its binary score understates it. A box can fix a threshold afterwards; it cannot fix an
ordering. **+0.483 says the ordering carries nothing.**

**Is this number clean?** Partly, and the distinction matters. `ffff-val`'s three proteins (EEF2,
FBXO42, NF1) are all inside the 44-gene split of §4.1, so the 180-point sweep did see labels for
rows in those genes. **The default grid point was fixed by the specification before any scoring
happened**, so the +0.483 reported here is an honest out-of-sample number for the configuration
actually delivered. An `ffff-val` number for any *sweep-selected* grid point would **not** be
clean, and none is reported.

**A sign error that would have published a flattering number — recorded because it was real.**
`harness/score_skills_on_val.py`'s `number_of()` reads a field called `score` and documents that
*higher must mean more damaging*. The first version of this adapter returned the raw log-odds under
that name, in which **more negative** means more damaging. Two consequences, both found only by
running the consumer:

1. The adapter rejected the list argument the scorer tries first, so the project had **no**
   measurement of this skill at all — it appeared in the "other seven: 0% coverage" group of
   commit `0f65e6e` with `n_ranked = 0`.
2. Reversing a score maps AUROC to exactly `1 − AUROC`, so the uncorrected adapter would have
   published **+0.517** — *above* chance. The arithmetic inside the skill was correct and every one
   of its 35 self-tests passed; the error lived entirely in the contract between two files, and it
   pointed the wrong way: it would have made a worthless score look mildly useful.

The adapter now returns `score` in the consumer's direction and the raw statistic under the
unambiguous name `prior_log2_odds`, with both directions stated in the answer, and an adapter test
asserts `score == -prior_log2_odds`. **The general lesson: a tool's own tests cannot catch an error
in the contract between it and its consumer. Run the consumer.**

### 4.1 The broader validation split, where the comparison against physics lives

`ffff-val`'s 50 held-out changes are too few to compare two predictors per protein, so the
comparison against the physics baseline is made on the wider validation split: all 44 panel genes
that are not `ffff-proto5`'s three held-out targets.

**Matthews correlation coefficient (MCC)** — the metric, spelled out because the whole section
rests on it. Fatal changes are a 12–15% minority, so an agent that answers "nothing is fatal"
scores 85–88% accuracy while discovering nothing. MCC is a correlation between two yes/no vectors
that uses all four cells of the confusion matrix (true positives, true negatives, false positives,
false negatives), so it sits near 0 for any constant answer whatever the class balance, +1 for
perfect agreement and −1 for perfect disagreement. Scored with `features/baseline.py`'s own
`mcc()`, `evaluate()`, `confusion()` and `control_thresholds()`, imported as they are and never
reimplemented, so the number is commensurable with the physics baseline by construction.

| | value |
|---|---|
| **mean missense MCC, this prior, default grid point** | **−0.0267** |
| physics baseline on **exactly the same rows** | **+0.0884** |
| rows scored | 16,633 (missense only; 1,902 stop-gain rows and 96 no-alignment-column rows dropped) |
| scorable pairs | 105 of 264 (gene × editor × cell line, gated at ≥5 fatal and ≥20 total) |
| fraction of the **+0.441 pooled** estimated ceiling (D-030) | −0.0605 |
| fraction of the **+0.7578 measured** A375 two-editor replicate ceiling (D-057) | −0.0352 |
| spread over the whole 180-point constant grid | **−0.0359 to +0.0746** |
| grid points where the prior beats physics on the same rows | **6 of 180**, all of them source B — see §4.3 |

**The honest reading: on the validation split this prior does not rank fatal changes above
tolerated ones, and the physics baseline on the same rows beats it by about 0.11 MCC.** Any report
quoting this skill must say so. The deliverable that stands is the falsifiability flag (§5), not
the score.

Operating point, stated because it changes the number: the continuous score is thresholded so the
count of predicted positives equals the count of actual fatal changes, giving every predictor the
same budget of positive calls. The fatal call itself is `lfc_mean` below the 5th percentile of
non-targeting control guides for that (editor, cell line) — so a 5% empirical false-positive rate
by construction rather than a hand-picked cut.

### 4.2 Calibration, with the per-bin counts

A calibration curve without its per-bin count is a drawing, so the counts are here.

| prior score bin | rows | fatal fraction | distinct changes |
|---|---|---|---|
| [−99, −3) — strongly avoided | 1,127 | 0.1242 | 188 |
| [−3, −2) | 1,938 | 0.1156 | 324 |
| [−2, −1) | 2,452 | 0.1081 | 412 |
| [−1, 0) | 3,162 | 0.1161 | 528 |
| [0, 1) | 3,353 | 0.1345 | 559 |
| [1, 99) — more common than chance | 4,601 | 0.1269 | 767 |

The fatal fraction moves over a range of **0.027** (0.108 to 0.135) across six bins spanning
roughly seven powers of two in the score, and not monotonically. There is no usable gradient. This
is the same fact as the negative MCC, shown in units anyone can read.

### 4.3 Three measures, because one metric's zero is not an absence

A negative result is the easiest kind to get by accident and the hardest for a reader to check, so
the claim was tested three ways that would fail differently.

**Measure 1 — pooled, per (gene, editor, cell line).** −0.0267, above.

**Measure 2 — stratified by alignment depth.** The hypothesis worth ruling out: `α = n_eff − 1`,
so a column whose reweighted effective sequence count is near 1 contributes nothing and the pooled
score could be dominated by rows where the prior is effectively just the published matrix. KRAS
position 12 is the extreme case — **n_eff = 0.9979 over 162 sequences**, because every vertebrate
RAS orthologue is ≥80% identical to every other and each therefore carries weight 1/162.

| n_eff band | rows | fatal | MCC prior | MCC physics |
|---|---|---|---|---|
| < 2 | 1,183 | 218 | −0.0403 | −0.0010 |
| 2 – 10 | 4,632 | 835 | −0.0534 | +0.1366 |
| 10 – 20 | 2,079 | 133 | +0.0120 | +0.0602 |
| ≥ 20 | 2,666 | 552 | +0.0039 | −0.0167 |

No band carries signal. **So my own hypothesis was wrong**, and the sweep says so twice over: the
`alpha_kind = n_species_minus_1` arm, which replaces `n_eff` with the plain unweighted sequence
count and removes the collapse entirely, has median MCC **+0.0248** against `n_eff_minus_1`'s
**+0.0294** — no better. The mixture weight is not the explanation. I am recording the failed
hypothesis rather than deleting it, because the shape of the collapse (a conserved protein scoring
*low* on an evidence-depth measure) is real and will bite the next person who uses `n_eff` as a
gate — which is exactly what Q3 measured from the other side (median `n_eff` correlates **+0.8852**
with an independent conservation measure, so an `n_eff` floor deletes KRAS, NRAS, SF3B1, RPS20 and
SNRPD1, the most conserved proteins in the panel).

**Measure 3 — within each substitution type, the decisive one.** The score has two sources of
variance: *which amino-acid pair* this is (the matrix term, constant within a substitution type) and
*where in the protein* it sits (the column term). A pooled zero could therefore be "no positional
signal" or "positional signal cancelled by a misleading pair term". Scoring inside each substitution
type holds the pair term constant by construction, so only the positional term can move the ranking:

- mean MCC within substitution type: **prior −0.0215, physics +0.0862**, over **26** substitution
  types with at least 40 rows and both labels present;
- the prior's MCC is positive for **9 of 26** — which is what a coin flip looks like, not a signal.

And the per-substitution table shows the direction of the error plainly: within almost every
substitution type the mean prior score among the **fatal** changes is *higher* (less avoided) than
the mean over all changes — E→K −0.027 overall against **+0.272** among fatal, V→I +1.540 against
**+1.787**, D→N +1.223 against **+1.414**, H→Y +0.618 against **+0.643**. The prior is leaning the
wrong way, slightly and consistently.

**What these three measures do NOT cover.** They do not cover whether a different evolutionary
statistic would work — only this one, at these grid points, on these alignments. They do not cover
the 352 substitutions with no measured row, which are absent from all three numbers. And every
"tolerated" label in all three inherits the one-sided-assay ambiguity of D-045: at an
editing-failure rate of roughly a third, an unknown share of the negatives are cells that were never
edited, which flattens any true gradient toward zero by an amount nobody in this project has yet
bounded. So "no signal" here means "no signal detectable through a label with that much noise in
it", which is weaker than "no signal exists".

### 4.4 The confound checks, run before the headline

**Variant type, first as the rules require.** Missense only. 1,902 stop-gain rows were dropped
before any grouping, because a stop codon is not a substitution and the physics baseline assigns it
+3.0 by fiat — comparing with stop-gains in would be comparing that fiat (D-023).

**Protein length.** Every per-gene criterion this project built turned out to be downstream of
protein length, which correlates **+0.844** with fatal-pair count (D-038). Scoring *within* a
(gene, editor, cell line) pair makes length constant inside the unit of evaluation, so length
cannot drive the within-pair MCC. What it can still do is decide *which* pairs clear the gate, so
that is what was measured: **Spearman −0.1039** between a pair's prior MCC and its protein length,
over the 105 scorable pairs. No length effect worth reporting.

**Burial — the "are these two tracks one witness?" check.** If the prior added nothing *inside* a
burial band, it would have re-expressed Track 1's burial feature and the two tracks would be one
witness, not two.

| relative solvent accessibility band | rows | fatal | MCC prior | MCC physics |
|---|---|---|---|---|
| buried, < 0.10 | 1,727 | 340 | +0.0039 | +0.0771 |
| partially buried, 0.10 – 0.25 | 1,165 | 251 | −0.0867 | +0.1367 |
| exposed, ≥ 0.25 | 5,694 | 597 | −0.0498 | +0.0475 |

**Spearman between the prior and physics on the same rows: +0.0319. Between the prior and relative
solvent accessibility: +0.1163.** So the two tracks are genuinely **independent** witnesses — the
prior is not a repackaging of burial. The finding is simply that this independent witness has
nothing to say in this box. Those are different results and only the measurement separates them.
(Relative solvent accessibility here is computed from **predicted** AlphaFold structures, labelled
predicted in the source table.)

**The best grid point is not a score, and here is the artefact it hides.** All **6** of the 180 grid
points that beat physics on the same rows are **source B**, the Pfam domain alignment — and source
B covers only 43.50% of positions, so it keeps a *different, smaller* set of pairs: **59 pairs and
7,492 rows** instead of 105 and 16,633. On that reduced set physics itself falls from **+0.0884 to
+0.0668**, so the prior's apparent win is a win on a subset where the comparator is weaker, and the
subset is selected by where Pfam domains happen to lie. That is the composition artefact that
produced nine retractions in this project (D-036 to D-040), and it was caught only because the
harness reports `physics_same_rows` and `n_pairs` at every grid point. On the **full** 105 pairs the
best the prior reaches anywhere in the grid is the pooled A+B arm at **+0.0733**, still below
physics' +0.0884.

The default grid point is therefore the reported score, and the grid spread
(**−0.0359 to +0.0746**) is the uncertainty. Taking the maximum of 180 tries with no held-out check
would be selection, not measurement.

### 4.5 This is the third independent loss for the evolutionary route — but only the second witness

| attempt | what it was | result |
|---|---|---|
| Q3 conservation statistics | Jensen–Shannon divergence from background, reweighted entropy, position-specific substitution log-odds | +0.0643 / +0.0559 / +0.0458 against physics **+0.0994** on the same 105 pairs; beat physics at 1 of 1,280 grid points |
| D-053, a collaborator | an ESM-2 protein-language-model log-likelihood ratio as a feature | **−0.055** and **−0.016**; overfitted two training proteins and lost on the third |
| **this prior** | per-position alignment profile mixed with a published exchangeability matrix | **−0.0267** against physics **+0.0884** on the same rows |

**But two agreeing estimates built the same way are one estimate** (D-034). Q3's three statistics
and this prior read **the same two alignment files**, so they are **one witness**, not four. ESM-2
is a genuinely independent witness: a protein language model trained on UniRef, with no alignment of
ours in it. So the honest count is **two independent witnesses, both negative** — which is real
evidence that the evolutionary route is weak *in this box*, and much weaker evidence than "three
methods agree" would sound.

Worth saying what would change this verdict, since the project's own ceiling says most of the
signal is still unfound: a per-residue measure the alignment route has not yet tried (co-evolution
between residue pairs rather than conservation at one), a label with the one-sided ambiguity
removed, or a per-box ceiling showing that 105-pair MCC on this split simply cannot exceed a small
number for anything.

---

## 5. What it cannot say

Each item is a limit of the measurement, with the measure that establishes it.

1. **Nothing calibrated about 352 of 380 ordered substitutions.** Measure: substitutions with at
   least one measured row in this panel; 28 have one. Three different measures of "reachable" give
   three different complements, and the skill returns all three rather than picking one:
   - **26** of 380 reachable by a single C→T or G→A edit (`DECISIONS.md` D-015), so **354** are not;
   - **32** reachable by cytosine chemistry allowing bystander edits inside one codon, so **348** are not;
   - **28** actually measured in this panel, so **352** are not.
   Of the 352 unmeasured, 348 are chemically unreachable and 4 are reachable but absent from this
   guide library. A two-sided calibration — needing at least 11 distinct measured changes *and* at
   least one change resting on two or more guides — exists for only **23**.
2. **Nothing about which cell line.** The alignment never saw HAP1, MELJUSO, OVCAR8, A375 or HA1E.
   Essentiality is a property of the cell (D-016): a gene is only lethal to break if the cell has no
   other route around it, and which genes those are differs between a near-haploid leukaemia line
   and a melanoma line. This score is the same number in every line, which is itself a statement
   about its limits.
3. **Nothing directional** beyond the target amino acid's overall rarity, as far as the published
   matrix is concerned — §2.3, median 0.695 bits under LG.
4. **Nothing about mechanism.** A strongly negative score says the family avoids this amino acid
   here. It does not say whether the protein would misfold, lose a binding partner, or end up in the
   wrong part of the cell.
5. **Nothing about catalytic loss.** 0 of 3,537 measured positions in this panel touch a UniProt
   active-site feature (D-020), so that mechanism class is untestable in this box whatever the prior
   says. This is a property of which residues the guide library reaches, not evidence that catalytic
   residues do not matter.
6. **No score where there is no alignment column.** `score` is `None`, never 0.0 — 0.0 is a real
   score meaning "as often as the background expects", and silently substituting it for missing data
   is the mistake this project already made in label space (D-040).
7. **Nothing about stop gains.** `alt_aa == "*"` raises. A stop codon removes everything downstream;
   that is not a substitution prior question.
8. **No confidence that a "tolerated" label means tolerated.** The assay is **one-sided**: a
   near-zero log fold change is ambiguous between "the change was tolerated" and "the cell was never
   edited", at an editing-failure rate of roughly a third (D-045). Every negative in the calibration
   below inherits that ambiguity, which flattens any true gradient toward zero by an amount nobody
   in this project has yet bounded.
9. **No per-box ceiling.** Both ceilings quoted below were measured elsewhere — one pooled over the
   whole panel, one in A375 only — not on this split.

### The declaration, to be copied verbatim into any report that uses this skill

> This prior answers for all 380 ordered amino-acid substitutions. Calibration is measured on the 28
> that appear in this screen at all (measure: at least one measured panel row), and a two-sided
> calibration is possible for only 23 (measure: at least 11 distinct changes and at least one change
> resting on two or more guides). **The measured calibration does not transfer to the other 352.**
> Of those 352, 348 are chemically unreachable by a cytosine base editor even allowing bystander
> editing within one codon, and 4 are reachable but absent from this guide library. By the stricter
> single-edit measure of D-015, only 26 of 380 are reachable and 354 are not: 26, 28 and 32 are
> three different measures and this skill returns all three rather than picking one. Six of the
> eight possible charge reversals and every introduction of proline fall in the unreachable set —
> proline is introduced in 0 of 19,578 missense rows because every proline codon begins with a
> cytosine and a cytosine-to-thymine editor cannot create a cytosine, which is a property of the
> instrument and not of biology. Where this prior and Track 1's physics disagree on an unreachable
> substitution, the disagreement is **permanently unresolved in this box**. Those substitutions are
> declared an unfalsifiable region of the prediction space and are excluded from every scored total
> rather than quietly scored.

`--declaration` prints it; the adapter attaches it to every answer.

---

## 6. The harness adapter

`aiscientist/skills/evo_substitution_prior_adapter.py` is transport-free on purpose. `harness/run_agent.py`
wires an agent to the sandbox over MCP (the Model Context Protocol, the convention by which an agent
discovers and calls tools over HTTP), so the adapter exposes:

- `TOOL_SPEC` — an MCP tool definition with name, description and JSON input schema, printable with
  `--tool-spec`, ready to mount in any MCP server;
- `handle(payload)` — dict in, dict out, the whole tool in one function;
- `handle_batch(list)` — many at once, **with the scored-total rule enforced across the set**.

It is registered in `harness/score_skills_on_val.py`'s `ADAPTERS` table, so
`python -P harness/score_skills_on_val.py --skill evo_substitution_prior` scores it, and `handle()`
now accepts a bare change, a bare list, or `{"changes": [...]}` — because across this project's ten
adapters five different calling conventions and three argument shapes arrived, and a consumer that
guesses wrong gets no measurement rather than a wrong one.

**No fatal/tolerated verdict is emitted, and that is a decision, not a gap.** `verdict` is
`UNFALSIFIABLE_REGION` for the 352 unmeasured substitutions and `NO_CALL_BY_EVOLUTIONARY_PRIOR`
otherwise. The project's scorer maps anything not containing FATAL or TOLERATED to "no call" and
states that a skill "is never credited with a lucky guess it did not make, and never punished for
declining". With AUROC +0.483 the discrimination needed to justify a binary call has been measured
not to exist, so the skill contributes the **ordering** (measurable threshold-free) and the
**falsifiability flag** (an exact fact) instead of a claim. What would license a verdict is written
into the code beside it: an AUROC meaningfully above 0.500 on a held-out set, plus a threshold
fitted on a set disjoint from the one it is reported on.

**Two numbers, two names, both oriented explicitly.** `score` follows the consumer's convention —
higher means more damaging — and `prior_log2_odds` is the raw family statistic in the
specification's direction, where more negative means the family avoids this amino acid here. §4.0
says what happened when only the second existed under the first one's name.

Every answer carries `score`, `score_direction`, `reachability` (all three measures),
`falsifiable_in_this_box`, `confidence` (one of four named classes, never a probability),
`confidence_detail` (the row counts, `n_eff` and detection floor that define the class),
`could_not_evaluate` (a list, always at least four entries), `measured_predictive_value` (§4's
number, so an agent cannot use the score without seeing how well it scores), `measure`, and the
declaration.

**The one rule enforced in code rather than prose.** An answer with
`falsifiable_in_this_box = False` is returned to the agent with its flag and carries
`counted_in_scored_total: false` plus `score_is_unfalsifiable_in_this_box: true`. `handle_batch`
reports `n_counted_in_scored_total` and `n_excluded_from_scored_total` with a reason for each
exclusion — because the rule matters precisely when an agent is summing many answers and would
otherwise not notice that most of them do not belong in the sum.

**Errors are returned as data, never raised.** A wrong reference residue, a stop gain, a missing
field: each comes back as `{"ok": false, "error": ..., "error_kind": "refused_rather_than_guessed"}`,
with the input schema attached when a field is missing. An exception across a tool boundary tells an
agent nothing it can act on.

---

## 7. The tests I ran, and their real output

All of the following were run on 2026-12-02 on the machine that holds the data. Full captured
output is in `aiscientist/track2-evolutionary/prior/` (`validation_score.json`, `sweep.json`,
`prior_config.json`).

### `--build`

```
$ python aiscientist/skills/evo_substitution_prior.py --build
Building the prior from C:\Temp\ffff-track2\msa ...
  ARNT       A blocks=1 rows=179  B blocks=3 rows=194  index=position  positions=789
  ...
  YAP1       A blocks=1 rows=177  B blocks=2 rows=847  index=position  positions=504

prior/ written: 31272 positions, 47 genes, 3.80 MB (dense table avoided: 11,883,360 rows)
  n_eff vs Q2 published, source A: n=31182 max|diff|=5e-05
  n_eff vs Q2 published, source B: n=13603 max|diff|=4.8e-05
```

### `--selftest` — the specification's acceptance tests, **35 of 35 passed**

```
$ python aiscientist/skills/evo_substitution_prior.py --selftest
  [PASS] reachable_cbe_single_edit                      got=26 want=26
  [PASS] reachable_cbe_plus_abe                         got=52 want=52
  [PASS] reachable_any_single_nt                        got=150 want=150
  [PASS] needs_codon_saturation                         got=230 want=230
  [PASS] reachable_cbe_bystander_same_codon             got=32 want=32
  [PASS] closure: observed but no cbe chemistry at all  got=0 want=0
  [PASS] proline_introduced_panel_rows                  got=0 want=0
  [PASS] charge_reversals_possible                      got=8 want=8
  [PASS] charge_reversals_cbe_reachable                 got=['E->K'] want=['E->K']
  [PASS] charge_reversals_abe_only                      got=['K->E'] want=['K->E']
  [PASS] falsifiability FALSIFIABLE                     got=28 want=28
  [PASS] falsifiability REACHABLE_BUT_ABSENT_FROM_LIBRARY got=4 want=4
  [PASS] falsifiability UNREACHABLE_CHEMISTRY           got=348 want=348
  [PASS] falsifiability classes sum                     got=380 want=380
  [PASS] two_sided_calibratable_substitutions           got=23 want=23
  [PASS] index: every gene/source resolved to one column got=94 want=94
  [PASS] index BRCA1 screen position matches 1.0000     got=1.0 want=1.0
  [PASS] index HNRNPU screen position matches 1.0000    got=1.0 want=1.0
  [PASS] index NF1 screen position matches 1.0000       got=1.0 want=1.0
  [PASS] index PELP1 screen position matches 1.0000     got=1.0 want=1.0
  [PASS] index crossed pairing FAILS for all four non-canonical genes got=True want=True
         crossed frac_match: BRCA1=0.7927, HNRNPU=0.3329, NF1=0.5177, PELP1=0.1239
         - a passing test must be able to fail
  [PASS] prior_vectors rows sum to 1 within 1e-3        got=True want=True
         31182 of 31272 rows have an alignment column
  [PASS] prior_vectors no NaN                           got=True want=True
  [PASS] prior_vectors no negative                      got=True want=True
  [PASS] B=0, n_eff=1000, column all alanine -> p[A] > 0.99  p[A]=1.000000
  [PASS] n_eff=1 -> p equals the matrix expectation g within 1e-6  max|p-g| = 8.67e-19
  [PASS] no alignment column -> score is None, not 0.0  got=(None, 'NO_ALIGNMENT_COLUMN')
         BRCA1 D1453
  [PASS] position not screened -> POSITION_NOT_SCREENED and score None
  [PASS] alt_aa='*' raises                              got=ValueError want=ValueError
  [PASS] wrong ref_aa refuses                           got=ValueError want=ValueError
  [PASS] unreachable substitution answers but is flagged unfalsifiable
         got=(True, False, 'UNREACHABLE_CHEMISTRY')   KRAS G12P, proline: CCN codon
  [PASS] a measured substitution is flagged falsifiable  KRAS G12D, 72 panel rows
  [PASS] fast path score_only() == call() over 300 positions x 3 sources  got=0 want=0
  [PASS] prior/ under 5 MB   3.96 MB; the dense table it replaces would be 11,883,360 rows
  [PASS] no line of the deliverable both names proto5 and opens a file  got=[] want=[]

35 of 35 acceptance tests passed.
```

**What `--selftest` does NOT cover, printed by the test itself.** It checks the arithmetic, the
residue numbering, the file sizes and the flags. It does **not** check that the orthologue sets are
the right proteins — that is Q2's job, and Ensembl's `/homology/symbol/human/` endpoint silently
returned **FASN for FAS** and **SF3B2 for SF3B1**, caught only by authenticating the human row. It
does **not** check that the prior predicts anything; `--score` does that. And a passing index test
says only that the residue *letters* agree — two sequences can agree at every screened residue and
still differ elsewhere.

### `--score` — the validation split

The full captured output is §4's tables; the headline lines are:

```
$ python aiscientist/skills/evo_substitution_prior.py --score
VALIDATION SPLIT (44 genes, ffff-proto5's BRCA1, HNRNPU, MED12 excluded)
  rows scored            : 16633 (missense only; 1902 dropped as stop gain, 96 as no alignment column)
  scorable pairs         : 105 of 264
  mean missense MCC      : prior -0.0267   physics(same rows) 0.0884
  vs ceilings            : -0.0605 of +0.441 POOLED (estimated, D-030);
                           -0.0352 of +0.7578 MEASURED (A375 replicate, D-057)
  prior vs physics rho   : 0.0319  (if near 1 they are ONE witness)
  prior vs predicted rsa : 0.1163
  WITHIN substitution type (the pair term held constant):
                           mean mcc_prior -0.0215 vs physics 0.0862
                           over 26 substitutions, positive for 9 of them
```

### `--sweep` — 180 grid points

```
$ python aiscientist/skills/evo_substitution_prior.py --sweep
...
180 grid points. The prior beats physics on the SAME rows at 6 of 180.
Best grid point: {"source": "B", "model": "lg", "B": 1.0,
                  "score_kind": "log2_p_alt_over_p_ref", "alpha_kind": "n_eff_minus_1",
                  "mean_mcc_prior": 0.0746, "mean_mcc_physics_same_pairs": 0.0668,
                  "n_pairs": 59, "rows_scored": 7492}

THE BEST GRID POINT IS NOT A SCORE. It is the maximum of 180 tries on the validation
split, so it carries the selection this project has already been burned by nine times
(D-036 to D-040). Quote the DEFAULT grid point as the score and the spread as the
uncertainty.
```

Medians over the grid, for the record: by alignment source A **−0.0003** (105 pairs) / B **+0.0399**
(59 pairs) / A+B pooled **+0.0325** (105 pairs); by score kind, `log2_p_alt_over_p_ref` **+0.0301**
against `log2_p_alt_over_background` **+0.0154**; by matrix, Dayhoff **+0.0339**, WAG **+0.0227**,
LG **+0.0158**; by mixture weight, `n_eff_minus_1` **+0.0294** against `n_species_minus_1`
**+0.0248**.

### The adapter, **10 of 10 passed**

```
$ python aiscientist/skills/evo_substitution_prior_adapter.py --selftest
  [PASS] measured substitution is counted in a scored total   got=(True, True, 'FALSIFIABLE')
  [PASS] unreachable substitution answers but is NOT counted  got=(True, True, False, True)
  [PASS] a wrong reference residue is refused as data, not raised
         got=(False, 'refused_rather_than_guessed')
  [PASS] stop gain is refused as data, not raised
         got=(False, 'refused_rather_than_guessed')
  [PASS] a missing field returns the schema rather than a traceback  got=(False, True)
  [PASS] batch enforces the scored-total rule across the set   got=(3, 1, 2) want=(3, 1, 2)
  [PASS] every answer carries what it could not evaluate       got=True want=True
  [PASS] score is the NEGATED log-odds, so higher means more damaging
         got=(-0.7275, 0.7275, True) want=(-0.7275, 0.7275, True)
  [PASS] handle() accepts a bare list and a {'changes': [...]} wrapper  got=(2, 1) want=(2, 1)
  [PASS] no answer claims a fatal or tolerated call, because none has been earned
         got=['NO_CALL_BY_EVOLUTIONARY_PRIOR', 'UNFALSIFIABLE_REGION']

all adapter checks passed
```

The last three were added after running the consumer, not before. They are the tests that
would have caught §4.0's sign error, and they did not exist until the error did.

### One real answer, end to end

```
$ python aiscientist/skills/evo_substitution_prior_adapter.py \
      --gene KRAS --position 12 --ref-aa G --alt-aa P
{
 "substitution": "G12P",
 "score": -1.3566,
 "counted_in_scored_total": false,
 "score_is_unfalsifiable_in_this_box": true,
 "confidence": "prior_only_unfalsifiable",
 "falsifiability_reason": "UNREACHABLE_CHEMISTRY",
 "reachability": {
  "reachable_by_our_editors": false,
  "reachable_by_our_editors_incl_bystander": false,
  "reachable_by_single_nucleotide": false,
  "needs_codon_saturation": true,
  "min_nucleotide_changes": 2
 },
 "measured_predictive_value": {
  "validation_split_mean_missense_mcc": -0.0267,
  "physics_baseline_same_rows": 0.0884,
  "n_scorable_pairs": 105,
  ...
 }
}
```

The same query with `--alt-aa D` returns `score: 0.7275`, `counted_in_scored_total: true`,
`confidence: "calibrated_two_sided"` and `panel_rows: 72`. Note what the `n_eff` of **0.9979** over
162 sequences in that answer means: at this position the column rules out almost nothing, the
detection floor is **0.95031**, and neither score should be read as a conservation statement
without those numbers beside it — which is why the adapter returns them in
`confidence_detail` rather than only the score.

### Timing, since the machine is shared

`--build` about 2 minutes (it computes Henikoff sequence weights for 94 alignments). `--score` 1.5
seconds. `--selftest` about 25 seconds. `--sweep` about 11 minutes for 180 grid points. The first
sweep attempt took 45 minutes and was killed: `score_on_validation` was re-importing the baseline
module and re-reading a 24 MB guide table at every grid point, and the pooled A+B arm was summing
two 31,272 × 20 arrays once per row. Both are now cached, which is the change that made the full
grid affordable at all.

---

## 8. Which box it was tuned on

- **Tuned and scored on**: the **validation split** only — the 44 panel genes that are not
  ffff-proto5's three held-out targets (BRCA1, HNRNPU, MED12, from the public
  `sandboxes/ffff-proto5/sandbox.json` key `held_out`). Disjointness is **asserted in code**
  (`assert not set(val_genes) & set(TEST_BOX_TARGETS)`), not promised.
- **Never read**: `sandboxes/ffff-proto5/private/`. No code path in the skill or the adapter opens a
  file under any sandbox directory; `--selftest` greps both deliverables for any line that names
  proto5 *and* opens a file, and requires the list to be empty. It is.
- **`ffff-val` as a built box DOES now exist** (commit `5eef83a`, a sibling session), and this skill
  is scored on it through `harness/score_skills_on_val.py` in §4.0: **AUROC +0.483 over 50 held-out
  changes** in EEF2, FBXO42 and NF1. The wider 44-gene split of §4.1 is retained alongside it
  because 50 changes cannot support a per-protein comparison against the physics baseline. The two
  numbers measure different things and both are reported.
- **The box's own ceiling is still not measured.** `ffff-val` would have its own
  label-reliability ceiling; the +0.441 pooled and +0.7578 A375-replicate ceilings quoted here were
  both measured elsewhere, so "−6% of the ceiling" is a comparison across boxes, not within one.
- **The test box has not been touched.** There is therefore no test score to report, and the
  validation-to-test gap — the quantity `aiscientist/HIERARCHY.md` says is the most useful result
  this structure can produce — is not yet measurable for this skill.
