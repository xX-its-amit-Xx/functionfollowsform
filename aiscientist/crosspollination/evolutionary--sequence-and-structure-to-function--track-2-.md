# Cross-pollination: Track 2 reads Tracks 1 and 3 through epidemiology

**Who, what, when.** Written by the king of Track 2 (evolutionary, sequence and structure to
function), 2026-12-02, under the assigned lens **epidemiology: confounding, and why a measured
association is not a cause**. I am reading Track 1's `backbone_geometry`, `sidechain_environment`
and `physics_verdict`, and Track 3's `scorability`, `route_bank` and `propagate`.

Lens 3 (Track 3 reading Track 2) was assigned the **test-negative design**, which cancels a testing
term. I have deliberately not used that device, so the two outputs do not restate one mechanism
twice. Mine is a different one.

---

## 1. The mechanism, in terms of what acts on what

**Differential misclassification of the outcome.**

Epidemiology distinguishes two kinds of error in a binary outcome, and the distinction is not a
matter of degree — the two have different algebra and different remedies.

Define, for the classifier that assigns each case to "diseased" or "not":

- **sensitivity**, written Se = P(called diseased | truly diseased)
- **specificity**, written Sp = P(called not-diseased | truly not-diseased)

For a binary exposure, the association you measure relates to the true one by

> observed risk difference = true risk difference × (Se + Sp − 1)

The quantity (Se + Sp − 1) is Youden's index; it is 1 for a perfect classifier and 0 for a useless
one. The acting parts are: the classifier acts on the true state to produce the recorded state; the
recorded state, not the true state, then enters every statistic you compute.

Now the fork.

- **Non-differential misclassification.** Se and Sp do not depend on the exposure. Then
  (Se + Sp − 1) is a *single constant*, the same multiplier for every exposure level. Every
  association shrinks toward zero by the same factor. **Rank order is preserved.** You lose power
  and you understate effect sizes; you do not get the wrong ordering, and you do not get a
  signal where there is none. For a ranking metric this is almost harmless.
- **Differential misclassification.** Se or Sp *depends on the exposure*. Then each exposure level
  carries its **own** multiplier, the multipliers do not cancel, and the observed association can be
  larger than the truth, smaller, zero, or the opposite sign. **Rank order is not preserved.**

The structural condition that produces the differential case is specific and checkable: **the
exposure and the outcome's error rate must share a parent.** If some variable C causes both the
exposure E and the probability that the outcome Y is recorded wrongly, then Se and Sp are functions
of E through C, and the misclassification is differential by construction rather than by accident.

And the remedy is specific too, because it is the only one that exists. Differential
misclassification **cannot be fixed with more data on the same rows** — the error is in the rows.
It needs one of two external devices:

1. a **validation sub-study**: a set of cases whose true state is known by another route, drawn so
   that it overlaps the main study in the exposure distribution; or
2. a **negative control outcome**: an outcome the exposure *cannot* cause, but which is measured by
   the same instrument and carries the same bias structure. You do not subtract it. You run your
   whole pipeline against it, and whatever association you obtain is your **bias floor**. The
   headline association must be reported next to it.

That is the mechanism. Below it is applied; it makes measured, falsified and surviving predictions;
and it ends in three edits to other people's skills.

---

## 2. What this project currently assumes, and where it is written down

Decision D-045 (read FULL) is the project's statement of outcome error. Its own account of the
mechanism is explicitly context-dependent — I quote it verbatim:

> "A cytosine base editor must be delivered and expressed, and its deaminase must then catch the
> target cytosine inside the single-stranded bubble that opens when the guide RNA pairs with the
> opposite strand, within a narrow window a few bases from the protospacer adjacent motif. **If the
> cytosine sits badly in that window**, or the guide is poorly expressed, **or the local sequence
> resists**, the cell keeps two wild-type copies and grows normally"

(Abbreviations, spelled out because a document is read alone: a **cytosine base editor**, CBE, is a
disabled Cas9 protein fused to a cytidine deaminase enzyme; the deaminase chemically converts a
cytosine base, C, into uracil, which the cell's replication machinery then reads as thymine, T, so
the edit is C→T on one strand and reads as G→A on the other. The **protospacer adjacent motif**,
PAM, is the short DNA sequence the Cas9 protein must find before it will bind at all. **LFC** is
log fold change: the logarithm of how much a guide's barcode changed in abundance between the start
and the end of the screen, so a strongly negative LFC means the cells carrying that guide died or
stopped dividing.)

"If the cytosine sits badly in that window" and "the local sequence resists" are statements that Se
depends on local sequence. Local sequence at a codon determines which amino acid that codon encodes.
**That is the shared parent.** D-045 describes differential misclassification.

Every skill then applies the **non-differential** correction. Their own words, from their
`cannot_say` blocks (read FULL, in the task brief and in the skill files):

| skill | its D-045 sentence | which model that is |
|---|---|---|
| `evo_substitution_prior` (mine) | "flattens any true gradient toward zero by an amount nobody in this project has yet bounded" | non-differential — one multiplier, unknown size |
| `evo_witness` (mine) | "each rate is a lower bound on the fatal fraction" | non-differential — a bound only holds if the multiplier is shared |
| `evo_conservation` (mine) | "an editing-failure rate of roughly a third" | non-differential — one scalar |
| `physics_verdict` (Track 1) | every TOLERATED_BY_PHYSICS "is a statement about chemistry and not about a measured outcome" | sidesteps it rather than modelling it |
| `scorability` (Track 3) | "a 'measured' row reading near zero is **exactly as ambiguous as before**" | non-differential, stated as an identity |

"Flattens toward zero", "a lower bound", "roughly a third", "exactly as ambiguous as before" are
four phrasings of *one shared multiplier*. Three of those five skills are mine, so this is first a
charge against my own track.

**The gap is the finding: the mechanism D-045 names is differential, and the correction all nine
skills apply is non-differential.** Nobody has checked which it is, and the check is cheap.

---

## 3. What the mechanism predicts that the other tracks have not noticed — and what the data says

Four predictions, run in order. Two survived, one was falsified, and the falsification is the most
useful result here.

**Measure, stated once and applying to every number in this section.** Source
`C:\Temp\ffff\curated\guide_lfc.csv` (230,156 guide × screen rows; the curated form of the public
Zenodo deposit `4_HannaClinVarGenes2021`, read FULL by script) joined where needed to
`features/residue_annotation.csv` (25,557 rows carrying both relative solvent accessibility and
pLDDT, read FULL by script). Unit is the **guide × screen row**, not the distinct change; one change
recurs in up to five cell lines and two editors, so no confidence interval is quoted and these are
effect-size guides, not p-values. Where a figure says "centred", each row has had the mean of its
own (category, gene, cell line, editor) group subtracted, groups under 5 rows dropped — so gene
identity, cell-line sensitivity and editor are held off simultaneously, which is D-204's rule that
confounds must be held off *together* because holding off one at a time produced two opposite
significant answers from the same rows. Scripts saved at
`aiscientist/crosspollination/lens2-scripts/{silent_test,leg2,confound,carry,negctrl,noleak}.py`,
each run as `python -P <script> <data path>` from a directory other than the data's.
Everything here is **COMPUTED by me this unit, never observed**; relative solvent accessibility and
pLDDT come from AlphaFold **PREDICTED** models and are labelled predicted. No file under
`starter/sandboxes/ffff-proto5/private/` was opened or listed at any point, and §3.5 repeats every
headline with the test box's three target genes removed.

### 3.1 The natural validation sub-study exists and nobody has used it this way

If the outcome's error were non-differential, then rows whose **true state is known and identical**
must show no systematic spread in the recorded outcome beyond noise.

The project owns exactly such a set and Track 3 named it without using it for this: the **10,716
silent guide rows**. A silent (synonymous) change alters a DNA base but leaves the encoded amino
acid unchanged, so the protein sequence is identical to wild type. Track 3's F5 called them "the
matched background this project has never used" and then used them for something else — a per
(gene, cell line) null for placing the fatal cut, shipped as `silent_null_mean`, `silent_null_sd`,
`silent_null_frac_below_cut` in `aiscientist/track3-network/data/scorability.csv`.

### 3.2 PREDICTION 1, SURVIVED: the recorded outcome depends on edit count with no amino-acid change

Silent rows, mean LFC by the number of annotated edits the guide makes (`n_edits`), pooled, n and
standard deviation given:

| n_edits | n rows | mean LFC | sd |
|---|---|---|---|
| 1 | 9,463 | **−0.0431** | 0.493 |
| 2 | 1,217 | **−0.1377** | 0.520 |
| 3 | 36 | −0.1808 | 0.435 |

Missense rows, same measure: 1 edit −0.1316 (n=15,093), 2 edits −0.1745 (n=8,515), 3 edits −0.2696
(n=462).

A silent change cannot kill through its own residue; there is no residue change. Yet depletion grows
monotonically with edit count, and the 1→2 step in the **silent** background (−0.0946) is **more
than twice** the 1→2 step in missense (−0.0429). I cannot explain that inversion and I am not
smoothing it over: if the extra edit's cost were a simple additive instrument term it should be at
least as large in missense. Either the terms are not additive (LFC has a floor; missense rows are
already depleted), or the multi-edit silent rows and multi-edit missense rows differ in composition
in a way my centring does not remove. **Unresolved, and it matters for §4, because it means the
magnitude of this term does not transport from one background to the other even though the key does.**

### 3.3 PREDICTION 2, SURVIVED: the recorded outcome depends on the edited codon's amino acid, with no amino-acid change

Silent rows only; **single edit only**; LFC centred within (gene × cell line × editor); synonymous
residue read from `mutation_list` as the X#X pattern; classes with at least 100 rows:

| residue | n rows | raw mean | **centred mean** | n genes |
|---|---|---|---|---|
| Y (Tyr) | 395 | −0.2497 | **−0.1778** | 26 |
| I (Ile) | 487 | −0.2390 | **−0.1587** | 26 |
| F (Phe) | 318 | −0.2084 | **−0.1267** | 24 |
| V (Val) | 516 | −0.1080 | −0.0928 | 28 |
| E (Glu) | 311 | −0.0820 | −0.0585 | 25 |
| H (His) | 276 | −0.1370 | −0.0551 | 22 |
| N (Asn) | 474 | −0.1232 | −0.0522 | 31 |
| K (Lys) | 690 | −0.1165 | −0.0450 | 30 |
| S (Ser) | 126 | +0.0502 | −0.0026 | 14 |
| L (Leu) | 2,433 | −0.0282 | +0.0141 | 40 |
| T (Thr) | 192 | −0.0068 | +0.0347 | 18 |
| Q (Gln) | 857 | +0.0114 | +0.0506 | 35 |
| D (Asp) | 726 | +0.0452 | +0.0724 | 33 |
| A (Ala) | 1,068 | +0.1290 | **+0.1287** | 34 |
| P (Pro) | 342 | +0.1643 | **+0.1597** | 23 |

**Spread, after gene, cell line and editor are held off: 0.3376 LFC units over 15 classes, each
spanning 14 to 40 genes.** For scale: Track 3's measured per-cell-line BCL2L1 contrast, which it
proposed as the apoptotic-priming switch, spans −0.302 to +0.013 — **this instrument term is larger
than the biggest biological contrast the project has measured in the same units**, and it sits in
rows where the protein did not change.

**What else differs between these groups, checked before I trusted it** (the project's hard rule):

- **Gene composition.** Held off by centring. Raw and centred means barely move for the extreme
  classes (Y −0.2497 → −0.1778; A +0.1290 → +0.1287), so gene composition contributes but is not
  the bulk.
- **Cell line and editor.** Held off by the same centring.
- **Edit count — i.e. is Prediction 2 just Prediction 1 restated?** No, and this is D-034's rule
  applied to my own two measurements. Multi-edit fraction per class: T 0.273, H 0.258, S 0.192,
  I 0.190, A 0.180, F 0.169, D 0.153, Y 0.150, K 0.134, N 0.130, V 0.122, P 0.107, L 0.049,
  **Q 0.000, E 0.000**. The two highest multi-edit classes (T, H) sit mid-table; the two classes
  with *zero* multi-edit rows (Q, E) sit on opposite sides of the table; the lowest (L) sits in the
  middle. §3.2 and §3.3 are **two estimates, not one** — but see §6 for what still unites them.
- **Guide depth.** Not held off. Not checked. A limitation.

**Non-differentiality is refused by our own data.** Se and Sp are not a single scalar.

### 3.4 PREDICTION 3, FALSIFIED — and the falsification is the real finding

The natural next step is to use §3.3 as the validation sub-study: offset each missense row's fatal
cut by its reference residue's silent-background mean. A validation sub-study only transports,
however, if it **overlaps the main study in the exposure distribution**. I tested that instead of
assuming it.

Single-edit rows, centred within (category × gene × cell line × editor), for the 8 reference
residues with at least 100 rows in **both** the silent and the missense background:

| ref residue | n silent | silent offset | n missense | missense offset |
|---|---|---|---|---|
| D | 726 | +0.0724 | 1,026 | −0.0590 |
| E | 311 | −0.0585 | 1,402 | −0.0222 |
| H | 276 | −0.0551 | 486 | −0.1682 |
| L | 2,433 | +0.0141 | 630 | −0.1092 |
| P | 342 | +0.1597 | 1,985 | +0.0523 |
| S | 126 | −0.0026 | 1,711 | −0.0091 |
| T | 192 | +0.0347 | 1,506 | −0.0537 |
| V | 516 | −0.0928 | 1,613 | +0.0351 |

**Spearman rho = +0.0238; Pearson r = +0.2644; n = 8 reference residues.** The silent offset does
not predict the missense offset. On 8 points neither number is distinguishable from zero.

And the structural reason is the finding, because it is not a power problem and no amount of data
fixes it. **The genetic code sorts amino acids into an "only silent" class and an "only missense"
class, with respect to a C→T editor.** Missense rows by reference residue, over the whole panel:

> G 3,680 · E 2,579 · V 2,537 · P 2,483 · S 2,143 · T 2,033 · D 1,961 · R 1,932 · L 780 · M 564 ·
> H 558 · C 402 · **A 12** · **Y 0 · I 0 · F 0 · N 0 · K 0 · Q 0**

**Tyrosine, isoleucine, phenylalanine, asparagine, lysine and glutamine appear as the reference
residue of exactly ZERO missense rows in 24,070** — and tyrosine, isoleucine and phenylalanine are
the three *largest* silent depletion classes in §3.3. The measure is: rows of
`guide_lfc.csv` with category Missense whose `mutation_list` X#Y has X ≠ Y and Y ≠ stop.

The mechanism of that zero, which is why it is structural: tyrosine is encoded TAT or TAC,
phenylalanine TTT or TTC, isoleucine ATT or ATC, asparagine AAT or AAC, lysine AAA or AAG, glutamine
CAA or CAG. In each, the C→T change the editor can make at the codon's third position moves between
two codons for the *same* amino acid (TAC→TAT is Tyr→Tyr). For these six residues **the only edit a
cytosine base editor can make is synonymous.** For glycine (GGN), glutamate (GAA/GAG), valine (GTN)
and proline (CCN) the reachable edit changes the amino acid, so these dominate missense.

So: **the one matched control this project owns is nearly disjoint from the rows it is scored on, in
precisely the variable that carries the differential term.** The validation sub-study does not
transport. Prediction 3 is dead, and that is a hard, measured limitation that neither Track 1 nor
Track 3 has stated. It also recasts Track 1's refinement (3) — A→V absent because alanine is a
reference residue in only 12 of 19,578 rows — as one case of a general law rather than a quirk of
one guide library.

### 3.5 PREDICTION 4, SURVIVED: the negative control outcome, and what it says about Track 1's burial feature

Device 2 does not need transportability. It needs an outcome the exposure cannot cause. Burial is
the one feature that is a property of the **position**, not of the substitution, so it is defined in
both backgrounds — and for a silent row its true effect is **exactly zero**, because no side chain
was replaced, so no side chain's environment can matter.

Burial contrast = (mean centred LFC of buried positions, relative solvent accessibility < 0.25)
minus (mean centred LFC of exposed positions), single edit, centred within (category × gene × cell
line × editor). Relative solvent accessibility is the fraction of a residue's side-chain surface
reachable by water in the predicted structure; 0.25 is the project's swept-and-held buried threshold
(D-038). pLDDT is AlphaFold's own per-residue confidence, 0–100; ≥70 is D-020's usability floor.

| background | pLDDT | n rows | buried | exposed | **contrast** |
|---|---|---|---|---|---|
| **Silent** (true effect = 0) | all | 8,779 | −0.0295 (3,559) | +0.0213 (5,220) | **−0.0508** |
| Missense | all | 13,353 | −0.0705 (3,749) | +0.0272 (9,604) | **−0.0977** |
| **Silent** (true effect = 0) | ≥70 | 5,917 | −0.0283 (3,421) | −0.0170 (2,496) | **−0.0112** |
| Missense | ≥70 | 7,263 | −0.0775 (3,545) | −0.0077 (3,718) | **−0.0699** |

Leakage guard — the same four rows with the test box's three target genes (BRCA1, HNRNPU, MED12)
removed, and the §3.3 spread recomputed:

| background | pLDDT | n rows | **contrast** |
|---|---|---|---|
| Silent | all | 7,752 | **−0.0499** |
| Missense | all | 11,201 | **−0.0891** |
| Silent | ≥70 | 5,496 | **−0.0188** |
| Missense | ≥70 | 6,544 | **−0.0643** |

§3.3 spread with those genes removed: **0.3458** over 15 classes (I −0.1844 to P +0.1613), against
0.3376 on the full panel. Nothing here rests on the test box.

**Two readings, both of which are design information.**

1. **The bias floor is large at the all-pLDDT operating point.** 52% of the burial–depletion contrast
   (−0.0508 of −0.0977; 56% with the proto5 genes out) is reproduced in rows where **no amino acid
   changed**. Burial is the single feature doing the within-substitution-type work in the physics
   baseline — Track 1 established that itself: "inside a substitution type the baseline's entire
   power to separate fatal from tolerated is RSA, one number", because 0 of 28 substitution types
   carry more than one value of charge, volume or hydropathy delta. So roughly half the burial
   association, at that operating point, is a bias floor rather than a substitution effect.
2. **The pLDDT floor is a bias control, not only a prediction-quality filter — and this is new.**
   At pLDDT ≥ 70 the silent contrast collapses to −0.0112 while the missense contrast *strengthens*
   to −0.0699: the floor removes about 78% of the bias floor and none of the missense signal. Track 1
   reported the same floor as a *liability*: "THE pLDDT FLOOR IS A BURIAL FILTER IN THIS DATASET …
   a floored rule is NOT orthogonal to the baseline's RSA feature and its output must never be summed
   with the baseline's features." That is correct and it is one side. The other side is that the
   floor is simultaneously the project's best available control for a bias it has not named. Both
   sentences should travel together, exactly as Track 1 already makes its two burial sentences travel
   together.

**The honest limit on reading 2.** The leak ratio at pLDDT ≥ 70 is 16% of the missense contrast on
the full panel and 29% with three genes removed — a factor of 1.8 change from dropping 3 of 47 genes,
on about 5,500 silent rows. The *direction* is stable across both sets; the *magnitude* is not. Quote
the direction, not the number, until it is measured per gene.

---

## 4. The design change: three edits

### Edit 1 — to Track 3's `scorability`: re-key the silent null, and add the negative-control column

`scorability.csv` already carries `silent_null_mean`, `silent_null_sd`, `silent_null_frac_below_cut`,
`silent_null_n`, keyed on (gene, cell line) — 230 pairs, of which Track 3 reports **43 are too thin
to divide by** (fraction-below-cut exactly zero, denominators in the tens). Keying on (gene, cell
line) is the move that **averages the differential term away and leaves a single scalar**, which is
the non-differential model again.

Add a second null, keyed **(synonymous residue class × cell line × editor)**: 15 classes with n ≥ 100
against 230 gene × line pairs, so denominators go **up**, and the thin-cell problem Track 3 flagged
gets better rather than worse. It is a `groupby` on a table Track 3 already builds.

**It ships as a reported number, never as a subtraction.** §3.4 proved the residue key does not
transport to missense, so it must not be used to offset a missense cut. What it is good for is the
negative-control report of Edit 3, and for flagging which classes carry an instrument term at all.

### Edit 2 — to Track 1's `physics_verdict`, `backbone_geometry` and `sidechain_environment`: the D-045 sentence is the wrong model

Every skill's `cannot_say` currently says the label error "flattens any true gradient toward zero",
"is a lower bound", or leaves a row "exactly as ambiguous as before". §3.3 refuses that. Replace it
with the differential statement and its measure:

> The label's error rate is **not** a single scalar. In rows whose true state is known identical —
> 8,851 single-edit synonymous rows, where the protein sequence does not change — the recorded log
> fold change spans 0.3376 units across 15 classes of edited codon after gene, cell line and editor
> are held off (tyrosine −0.1778, n=395, 26 genes; proline +0.1597, n=342, 23 genes). A
> class-dependent error rate can **reorder** associations, not merely shrink them, so no result here
> may be described as a lower bound. The size of the reordering for missense rows is **not** bounded
> by this measurement, because the six residues carrying the largest term (Tyr, Ile, Phe, Asn, Lys,
> Gln) are the reference residue of 0 of 24,070 missense rows — for them the only edit a cytosine
> base editor can make is synonymous.

This matters most for the two terms Track 1 **retired**. It retired the proline-loss subdivision
because each class "reduced to substitution type (P→F 13.89% fatal, P→L 7.04%, P→S 3.99%
irrespective of geometry)", and the beta-branch rule at +0.0024 MCC. A per-substitution-type fatal
rate is the product of that type's true lethality and that type's own (Se + Sp − 1), and the two are
**not separable from the fatal rates alone**. "It reduces to substitution type" is therefore not
evidence that the geometry adds nothing; it is equally consistent with the geometry adding something
while substitution type carries an instrument term of comparable size. I am **not** claiming those
retirements were wrong — I am claiming the comparator they were judged against is not the clean one
the argument needs, and the argument should be re-run once Edit 3 gives a bias floor. A term retired
against a contaminated comparator is retired on unknown grounds.

### Edit 3 — the one I would actually build: run every scored skill against the negative control outcome

Add to the three scored skills (`physics_verdict`, `evo_conservation`/`evo_witness`,
`scorability`'s physics stand-in) a second evaluation pass over the **silent rows**, labelled by the
**same** LFC cut from `baseline.py`'s `control_thresholds()`.

A predictor of the consequence of an **amino-acid change** must score **zero** on rows where there
is no amino-acid change. Whatever it scores there is its bias floor, and the headline becomes a pair:

> missense MCC +X · negative-control (synonymous) MCC +Y

(**MCC**, the Matthews correlation coefficient, is a single number from +1 to −1 summarising a
two-by-two table of calls against truth; 0 is chance, and unlike accuracy it does not reward calling
everything the majority class.)

Two things make this the right device rather than a nice-to-have:

- **It needs no transportability**, which is what killed Prediction 3, and no cause identified for
  the silent effect. A negative control outcome measures the bias floor whatever produces it.
- **It is well defined for the chemistry features, in a specific and revealing way.** For a silent
  row ref_aa = alt_aa, so charge delta, volume delta and hydropathy delta are all exactly 0 and
  `physics_verdict` reduces to a **pure burial predictor**. §3.5 says that predictor is *not* at zero
  on silent rows at the all-pLDDT operating point. So this pass is not a formality — on the numbers
  in hand it will return a non-zero floor, and the project needs to know its size before it compares
  +0.091 to +0.0683 to +0.0132 again.

**A caution that belongs in the same commit, and it is the mediator-versus-confounder question.**
Whether the silent term should be treated as bias at all depends on which arrow produces it, and I
have **not** separated the candidates: (a) editing efficiency varies with the dinucleotide context
of the target cytosine, and base-excision repair of the resulting uracil leaves an abasic site and
then a single-strand break, so a better substrate costs the cell more DNA damage — purely
instrumental; (b) **codon optimality**, where a synonymous change from a common to a rare codon slows
the ribosome and can reduce protein output or cause co-translational misfolding — *real biology*,
and notably the direction fits, since Tyr TAC→TAT, Phe TTC→TTT and Ile ATC→ATT are the classic
optimal→rare third-position switches in human; (c) a synonymous change disrupting a splice signal —
real biology, and Track 3 already flags the 888 splice-site guide rows as among the most informative
in the screen; (d) guide base composition biasing sequencing recovery — pure artefact, and the one
I cannot exclude at all.

Candidate (a) and (d) make the silent term a **confounder** of the position–outcome association: a
common cause of which substitutions are reachable and of the recorded outcome, sitting upstream of
the amino-acid change, so adjusting for it is correct. Candidates (b) and (c) make it a **mediator**
on a genuine route from the DNA change to the cell's death, so adjusting for it removes a real causal
pathway — and an agent asked *why did this change kill the cell* should report that pathway, not
subtract it. Hence: **two numbers for two questions.** Report the uncorrected score when answering
"why did this cell die"; report the negative-control floor beside it when scoring a protein-structure
hypothesis. Never one without the other. This is the same discipline Track 3 applied with
`budget_shift.json`, which publishes both the honest +0.0097 and the free +0.0344 that the same
mistake would have bought.

### A fourth consequence, offered rather than pressed

Track 3's mask raises its physics stand-in from +0.0586 to +0.0683, an honest +0.0097, and it does
that partly by dropping multi-edit rows. §3.2 measures a −0.0946 silent-background depletion
attached to the second edit. So part of that +0.0097 is removal of a differential term rather than
removal of unattributability — two corrections with different scopes, and Track 3's skill describes
only the second. The first does **not** require dropping the rows: offsetting the cut keeps all 1,893
abstained rows, and dropping them shifts gene composition, which Track 3's own "what the passing
checks do not cover" lists as unaddressed ("nothing controls for which genes or cell lines the removed
26.66% came from"). I flag this rather than press it, because §3.2's magnitude inversion (−0.0946
silent against −0.0429 missense) means I cannot say how large an offset to use.

---

## 5. What it would cost, and whether I would

| item | cost | would I |
|---|---|---|
| The measurements in §3 | **done this unit.** ~40 min, one stream of a 24 MB comma-separated file, no network, no GPU, well inside the resource guard's WARN reduced mode | done |
| **Edit 1**, re-key the silent null | ~2 h. A `groupby` on a table Track 3 already builds. No new data, no fetch, one new column in `scorability.csv` and one field in its adapter | **yes** |
| **Edit 2**, rewrite the D-045 sentence in nine skills' `cannot_say` | ~1 h. Prose, no recomputation. It is the cheapest item and the one that stops a wrong claim being made in the submission | **yes, first** |
| **Edit 3**, negative-control pass on three scored skills | ~3 worker-units, one per skill. Each already imports `baseline.py`'s `control_thresholds()`, so the second pass is a different row filter and a second call to the same scorer. CPU only | **yes** |
| Re-run Track 1's two retirements against the bias floor | ~1 worker-unit, after Edit 3 | **yes**, and it is the only item that could *recover* a discarded result rather than qualify a kept one |
| **Separating the four causes** of the silent term | **a day plus a fetch, and I would NOT do it now.** It needs the guide sequences, which Track 3's F1 measured as absent from every local file (`guide_id` is an integer index; the upstream per-screen tables carry six columns and no sequence), plus exon coordinates and a human codon-usage table. The negative-control device deliberately does not require it | **no, not now** |

Total for the three edits plus the re-run: about **5 worker-units and 6 hours of machine time**, no
new data, nothing heavy, no network. Everything is CPU-only and chunked, so it is runnable at WARN.

**Would I do it: yes, and before `ffff-val` is built.** `ffff-val` does not exist yet
(`BACKLOG.md` lists building it as the item that blocks all skill tuning), and the negative-control
floor changes how a score is *read*, which is upstream of what any skill gets tuned toward. Doing it
after would mean tuning against a contaminated comparator and then discovering the floor.

**The strongest argument against doing it**, stated so it is on the record: candidates (b) and (c)
would make the silent term real biology, and a project that subtracts real biology to make its
scoring cleaner has broken the thing it was measuring. That risk is why Edit 3 reports a **pair of
numbers** and never a corrected single number, and why Edit 1 ships the null as a reported column
and not as a subtraction.

---

## 6. The transferable principle, and one other place it shows up

**A measurement error correlated with the thing you are measuring cannot be averaged away, and more
data on the same cases does not help. The only remedies come from outside the cases: a set whose
truth you know by another route, or an outcome your cause cannot touch.**

The reason is the algebra of §1, not a maxim. Uncorrelated error multiplies every association by one
shared constant, so it is *invisible to rank order* and a bigger sample recovers everything but the
scale. Correlated error gives every exposure level its own constant, so the ordering itself is
corrupted and a bigger sample estimates the corrupted ordering more precisely. **Precision and
correctness come apart, and sample size buys only the first.**

That is also the honest unifying statement about §3.2 and §3.3, which my own D-034 check showed are
statistically two estimates rather than one: they are two estimates of *the same kind of thing*,
because edit count and codon identity are both functions of the local DNA sequence, which is the
shared parent that makes the misclassification differential in the first place. Two independent
witnesses to one structure.

**Where else the same mechanism acts, so the understanding transfers:**

- **Differential loss to follow-up in a clinical trial.** Sicker patients in the treatment arm drop
  out more often, so their bad outcomes are never recorded. The recorded outcome's error rate depends
  on the arm — the exposure — and the treatment looks better the worse it actually is. Enrolling ten
  times as many patients makes the wrong answer tighter. The remedies are the same two: a sub-study
  that traces the dropouts, or an outcome the drug cannot plausibly affect, used as a bias floor.
- **Label noise in machine learning.** Uniform random label flipping leaves the Bayes-optimal
  classifier **unchanged** — it only costs you sample efficiency. Feature-dependent label flipping
  moves the optimal decision boundary, and no amount of training data recovers it. This is the same
  theorem in different notation, and it is why "our labels are about a third noisy" is a very
  different statement from "our labels are about a third noisy **in a way that depends on the
  codon**". The first is a power problem. The second is an identification problem.
- **Track 2's own near-miss, for symmetry.** `evo_witness` rejected a floor on the effective sequence
  count because effective sequence count correlates +0.8852 with conservation itself — a gate
  introduced as a safeguard that selects on the property under study. That is this mechanism with the
  roles swapped: there the *exposure's* measurement was correlated with the outcome's cause; here the
  *outcome's* measurement is correlated with the exposure. Same structure, two faces, and the project
  caught one face and not the other.

---

## 7. Chain of custody, and what this does not cover

**Read methods.** `aiscientist/HIERARCHY.md` FULL. `aiscientist/BACKLOG.md` FULL. `DECISIONS.md`
D-015, D-034, D-038, D-045, D-051, D-204, D-306 FULL (extracted by script and read in full);
D-013, D-016, D-018, D-020, D-023, D-030, D-040, D-050, D-053, D-300, D-305, D-308 **SECONDHAND**
via `HIERARCHY.md` and the task brief — no claim here rests on one of those alone.
`features/residue_annotation.csv` header FULL, body FULL by script.
`aiscientist/track3-network/data/scorability.csv` FULL by script.
`C:\Temp\ffff\curated\guide_lfc.csv` FULL by script. Tracks 1 and 3's skill descriptions, as given in
the task brief: **PART** — I have not opened their skill source files, so every characterisation of
their code in §4 is from their own written `grounded_in` and `cannot_say` statements and may be out
of date with the code.

**No paper was opened in this unit, and no network call was made.** Youden's index, the
(Se + Sp − 1) attenuation identity, the validation-sub-study device and the negative-control-outcome
device are standard epidemiological method stated from my own knowledge: **NOT-OPENED**, no primary
citation given, and no quantitative claim here rests on them beyond the algebra, which is
self-checking. The codon-optimality claim in §4's candidate (b) (that TAC→TAT, TTC→TTT and ATC→ATT
are optimal→rare switches in human) is also **NOT-OPENED** and is offered as a candidate cause to be
tested, not as a finding. The chemistry of base excision repair in candidate (a) is **NOT-OPENED**.
Because no content was fetched, no fetched text could have acted as an instruction.

**Test-box discipline.** `starter/sandboxes/ffff-proto5/private/` was never opened or listed. Its
three target gene names were already in the task brief. Every headline figure is repeated in §3.5
with those three genes removed, and all four survive. Nothing was tuned, no threshold was chosen by
looking at an outcome, and the two thresholds used (relative solvent accessibility 0.25, pLDDT 70)
are the project's own swept-and-held values from D-038 and D-020, taken unchanged.

**What this does NOT cover, item by item.**

1. **I did not identify the cause** of the silent-background term. Four candidates are named in §4;
   two are artefact and two are real biology, and they point in opposite directions for whether the
   term should be subtracted. The negative-control device is chosen precisely because it works
   without the answer, but anyone who wants to *subtract* needs the answer first.
2. **I did not check guide depth.** 81% of panel rows rest on a single guide, and "fatal if and only
   if one guide" alone scores MCC +0.8662 (D-051, SECONDHAND). If the synonymous residue classes
   differ in guide depth, part of §3.3 is guide depth. **This is the largest unchecked confound in
   this document.**
3. **I did not run §3.3 per gene.** The classes span 14 to 40 genes and the contrast is centred within
   gene, so it is not one gene's effect; but D-308 withdrew a +0.586 result built on 3 fatal calls,
   and a per-gene breakdown is what would catch the same failure here.
4. **§3.5's silent and missense rows have different residue composition** — necessarily, by §3.4 —
   so the 52% and 16% leak figures compare two burial contrasts measured over two different residue
   mixes. They are not a like-for-like decomposition of one number.
5. **Every structure is PREDICTED.** Relative solvent accessibility and pLDDT come from AlphaFold
   models; "buried" is a **computed** label on a **predicted** structure, never an observation.
6. **No MCC was computed in this unit.** Everything here is in LFC units on centred means, which is a
   different scale from every score the project quotes, so nothing here may be compared to +0.091,
   +0.441 or +0.7578 as a ratio.
7. **Rows are not observations.** One change recurs in up to five cell lines and two editors. No
   confidence interval is quoted anywhere above, and the effect-size comparisons are guides, not tests.
8. **The §3.2 inversion is unexplained** (−0.0946 silent against −0.0429 missense for the second
   edit). Any offset keyed on edit count would over-correct missense by roughly a factor of two if
   its magnitude were taken from the silent rows. I have not resolved it and Edit 3 does not depend
   on it.
9. **This is a reading of two tracks' written statements, not of their code.** If `physics_verdict`
   already applies a burial-only control I have not seen, Edit 3 is partly redundant — and the
   cheapest first move is for Track 1 to say so.
