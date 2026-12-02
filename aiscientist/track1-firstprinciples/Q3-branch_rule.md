# Q3 — Beta-branch introduction in a helix interior: the rule, the sweeps, and the verdict

Track 1 (data-agnostic first principles), queen question Q3. Written 2026-12-02.
Companion data provenance: `Q3-propensity_sources.md`. Numbers: `Q3-branch_rule_results.json`,
`Q3-matched.json`, `Q3-discriminate.json`. Row-level table: `Q3-branch_rows.csv`.

Every abbreviation is spelled out at first use **in this document**.

---

## Verdict first

**No. A helix-interior beta-branch rule does not separate fatal from tolerated over and above the
buried-bulk feature.** Three independent reasons, each a number:

1. **The increment is +0.0024 and a feature with nothing to do with branching gives +0.0266.** Measure:
   Matthews correlation coefficient (**MCC**, a single number from the 2x2 confusion table that is
   near 0 for chance and 1 for perfect, and which stays honest when the positive class is a minority),
   grouped 5-fold cross-validation with folds split **by gene**, calling exactly as many rows fatal as
   are fatal (the same-budget convention `features/baseline.py` uses), over all 19,578 missense rows.
   Baseline physics (buried-bulk + relative solvent accessibility + volume change) scores **0.0336**.
   Adding the full beta-branch rule gives **0.0360**. Adding instead a single indicator for *"is this
   residue inside an experimentally observed helix, at least two residues from either end"* — which
   says nothing about branching — gives **0.0602**.
2. **The class the question names is mostly not beta-branch introduction.** Of the 3,659 rows that
   introduce isoleucine, **3,203 (87.5%) already had a beta-branched residue there** (threonine or
   valine). Only **468 of 19,578 rows (2.4%)** genuinely introduce a beta branch, not 3,659 (18.7%).
3. **The apparent enrichment rests on two protein changes.** With the rule set as specified, it fires
   on **72 rows = 12 distinct protein changes**, of which **6 have any fatal row**, and **11 of the 18
   fatal rows come from two variants**: TFRC M436I (6 of 6 rows fatal) and BAX M20I (5 of 6). Dropping
   TFRC alone takes the enrichment ratio from 1.60 to **1.18**; dropping BAX alone takes it to
   **1.23**. This is the D-308 trap (YAP1 scored +0.586 off 3 fatal calls, withdrawn) with a different
   gene name.

A fourth finding inverts the premise that justified the question, and is the most useful thing here:
**the 1,842 rows the volume feature cannot see are the rows least often fatal.** See section 5.

---

## 1. Definitions used throughout, and the measure attached to every number

| term | definition used here |
|---|---|
| **missense row** | one (gene, position, reference amino acid, alternative amino acid, base editor, cell line) record in `features/residue_features.csv` that is not a stop-gain and changes the amino acid. **19,578 rows, 47 genes, 3,266 distinct protein changes.** Each distinct change is measured in up to 5 cell lines, so rows are not independent. |
| **fatal** | `lfc_mean < -0.8547`. `lfc` is **log fold change**: the logarithm of how much a guide RNA's abundance changed between the start and the end of the screen. Strongly negative means cells carrying that edit were lost from the population. The threshold is the project's `fatal_cut`. **2,348 of 19,578 rows are fatal (11.99%).** |
| **beta-branched** | isoleucine (I), valine (V), threonine (T) — two substituents on the first side-chain carbon. See `Q3-propensity_sources.md` section 1 for the mechanism. |
| **beta-branch introduced** | reference amino acid not in {I, V, T} **and** alternative amino acid in {I, V, T}. |
| **buried, confident** | predicted relative solvent accessibility (**RSA**, the fraction of a residue's surface still reachable by water, from the AlphaFold **predicted** model) below 0.25, with per-residue confidence **pLDDT** (predicted local-distance difference test, 0-100) at least 70. The project's own thresholds. |
| **buried-bulk feature** | exactly as `features/baseline.py` computes it: `volume_change_in_cubic_angstroms / 60` when buried and confident, otherwise 0. Buried bulk is the baseline's strongest feature, enriched **2.15x** among fatal missense (D-306). |
| **experimental helix element** | a `Helix` feature in the residue's UniProt record, evidence `ECO:0007829` from the **Protein Data Bank (PDB)** — observed, not predicted. 798 helix elements over 41 of 47 accessions. Not `approx_secondary_structure`, which is backbone dihedral angles under another name. |
| **end distance** | `min(canonical_position - element_start, element_end - canonical_position)`. 0 means the residue is the element's terminal residue. |

---

## 2. The class, measured

### 2a. Substitution types reaching isoleucine, threonine or valine

Measure: curated missense rows, `features/residue_features.csv`, volume from the repository's own
`volume_delta_A3` column.

| substitution | rows | fatal rows | fatal rate | volume change (cubic angstroms) | beta branch introduced? |
|---|---|---|---|---|---|
| T to I | 1,817 | 290 | **15.96%** | +50.6 | no — threonine is already beta-branched |
| V to I | 1,386 | 119 | **8.59%** | +26.7 | no — valine is already beta-branched |
| M to I | 456 | 46 | **10.09%** | +3.8 | **yes** |
| A to T | 12 | 1 | 8.33% | +27.5 | **yes** |
| any to V | **0** | — | — | — | — |
| **all missense (reference)** | 19,578 | 2,348 | **11.99%** | +40.5 mean | — |

**The only real beta-branch introduction class is M to I, 456 rows, plus 12 A to T rows.** Together
468 rows in 29 genes, fatal rate **10.04%** — *below* the 11.99% panel base rate. Branched-to-branched
rows (3,203) are at 12.77%.

**One correction to the brief that set this question.** It states "V->I is +25 A^3 and M->I is -4.6
A^3". The repository's own volume column, which is what the baseline actually uses, gives **V to I =
+26.7** and **M to I = +3.8** cubic angstroms. The sign of the M-to-I figure differs. Both figures
agree with the brief on the load-bearing point: both are below the baseline's 40 and 60 cubic-angstrom
bulk thresholds, and **1,842 rows (456 M to I + 1,386 V to I) are therefore invisible to the volume
feature** — that count reproduces exactly.

### 2b. Adding the helix-interior gate

| stratum | rows | fatal | fatal rate | genes | distinct changes |
|---|---|---|---|---|---|
| all missense | 19,578 | 2,348 | 11.99% | 47 | 3,266 |
| alternative = isoleucine (the question's class) | 3,659 | 455 | 12.44% | 44 | — |
| true beta-branch introduction | 468 | 47 | 10.04% | 29 | — |
| branch introduced + in an experimental helix | 114 | 22 | 19.30% | 12 | — |
| + at least 2 residues from either end | 78 | 18 | 23.08% | 11 | — |
| + element at least 6 residues long (**the rule as specified**) | **72** | **18** | **25.00%** | **10** | **12** |
| branch introduced + dihedral-derived helix basin (`approx_helix`) | 216 | 26 | **12.04%** | 18 | — |

Two things to read off this table. First, the gate does raise the fatal rate, 10.04% to 25.00%.
Second, **the dihedral-derived helix basin shows no enrichment at all (12.04% against a base rate of
11.99%)**. The king's refusal to let a propensity feature key on `approx_secondary_structure` is
vindicated by measurement, not by argument: the same rule on the recycled dihedral column is worth
nothing.

---

## 3. What ELSE differs between the groups (mandatory, before trusting the difference)

Comparing the 72 fired rows against all other missense rows:

| property | fired rows | other rows |
|---|---|---|
| mean predicted RSA | **0.199** | 0.440 |
| mean pLDDT | **95.3** | 69.0 |
| mean volume change | +5.6 | +40.2 |
| mean guides per row | **1.00** | 1.23 |
| editors | be3 65, be4 13 | both |
| cell lines | 5 lines, balanced | 5 lines |
| top genes | KPNB1 12, NF1 12, BAX 6 | — |

The fired set is **far more buried and far better modelled** than the panel. Burial alone predicts
lethality, so comparing 25.00% against the 11.99% panel base rate is not a test of the rule — it is
mostly a test of burial. Also, **every fired row has a single guide RNA**, which is the worst case for
the one-sided-assay problem (D-045): with one guide and no editing-success readout, a near-zero log
fold change cannot be told apart from "never edited", at an editing-failure rate of roughly a third.
That cuts both ways — it can hide a fatal change and it can invent a tolerated one.

### 3a. The matched comparison, which is the real test

Measure: fatal rate among rows **in the same stratum**, branch-introducing versus not.

| matched stratum | branch introduced | not introduced | ratio |
|---|---|---|---|
| experimental helix interior (length >= 6, end distance >= 2) | **25.00%** (18/72; 12 distinct changes, 6 with a fatal row) | **15.66%** (328/2,094; 349 distinct changes) | **1.60** |
| + pLDDT >= 90 | 25.93% (14/54; 9 distinct, 5 with a fatal row) | 15.57% (228/1,464) | 1.67 |
| + buried, RSA < 0.25 | 30.95% (13/42; **7 distinct, 4 with a fatal row**) | 15.83% (152/960) | 1.96 |
| + small volume change, abs(dV) < 30 cubic angstroms | 30.95% (13/42) | 11.65% (58/498) | 2.66 |

The ratio against a matched denominator is **1.60**, not the 2.1x that the unmatched comparison
suggests. The ratio rises as the stratum narrows, but so does the evidence: the last two rows rest on
**four distinct protein changes with any fatal row**.

### 3b. Which changes, and leave-one-gene-out

The 12 distinct changes the rule fires on, with fatal rows out of 6 (one per cell line, except where
noted):

| gene | change | fatal rows / rows |
|---|---|---|
| TFRC | M436I | **6 / 6** |
| BAX | M20I | **5 / 6** |
| NF1 | M739I, M2361I | 4 / 12 |
| KPNB1 | M146I, M388I | 1 / 12 |
| NUDT5 | A184T | 1 / 6 |
| PIK3CA | M164I | 1 / 6 |
| EEF2 | M256I | 0 / 6 |
| ERBB2 | M953I | 0 / 6 |
| FAS | M240I | 0 / 6 |
| NRAS | M72I | 0 / 6 |

Leave-one-gene-out on the matched ratio (branch-introduced rate divided by other-substitutions rate,
both inside experimental helix interiors):

| gene dropped | branch-introduced rate | other rate | ratio |
|---|---|---|---|
| none | 25.00% | 15.66% | 1.60 |
| TFRC | 18.18% | 15.45% | **1.18** |
| BAX | 19.70% | 16.07% | **1.23** |
| NF1 | 23.33% | 16.49% | 1.42 |
| KPNB1 | 28.33% | 13.65% | 2.08 |
| any other single gene | 25.8%-27.3% | 15.3%-16.4% | 1.64-1.74 |

**The rule's effect is not robust to removing either of two single protein changes.** That is the
disqualifying result.

---

## 4. The constant sweep (element length and end distance)

Population: the 468 true beta-branch-introduction rows. "MCC standalone" is the rule used by itself as
a predictor over all 19,578 missense rows, same-budget threshold.

| min element length | min end distance | rows fired | fatal | fatal rate | MCC standalone | genes |
|---|---|---|---|---|---|---|
| 0 | 0 | 114 | 22 | 0.193 | 0.0172 | 12 |
| 0 | 1 | 84 | 22 | 0.262 | **0.0287** | 11 |
| 0 | 2 | 78 | 18 | 0.231 | 0.0216 | 11 |
| 0 | 3 | 42 | 13 | 0.310 | 0.0271 | 7 |
| 4 | 2 | 78 | 18 | 0.231 | 0.0216 | 11 |
| **6** | **2** | **72** | **18** | **0.250** | **0.0243** | **10** |
| 8 | 1 | 60 | 17 | 0.283 | 0.0279 | 8 |
| 8 | 2 | 60 | 17 | 0.283 | 0.0279 | 8 |
| 10 | 2 | 54 | 13 | 0.241 | 0.0196 | 8 |
| 10 | 3 | 42 | 13 | 0.310 | 0.0271 | 7 |

Full 50-cell sweep (both populations) in `Q3-branch_rule_results.json`, key `sweep`.
**Every setting gives a standalone MCC between 0.007 and 0.029, and fires on at most 114 rows in at
most 12 genes.** The best cell (end distance >= 1, any length, MCC 0.0287) differs from the
pre-registered cell (0.0243) by less than the spread across settings, so the sweep contains no choice
worth making. The constants were therefore fixed from physics, not from the score: **end distance >= 2**
because the first and last turn of a helix has no preceding or following backbone to hydrogen-bond to
(which is why proline is tolerated at a helix N-terminus), and **length >= 6** because an alpha-helix
needs about 1.5 turns before an i-to-i+4 hydrogen bond pattern exists at all.

---

## 5. The premise inverts: the volume-blind rows are the benign ones

The question was justified by a gap: 1,842 rows of beta-branch chemistry sit below the baseline's bulk
thresholds and are invisible to the volume feature. That count is right. What it is worth is not.

| set | rows | fatal | fatal rate | distinct changes | genes |
|---|---|---|---|---|---|
| V to I and M to I — **invisible** to the bulk feature | 1,842 | 165 | **8.96%** | 306 | 41 |
| T to I — **visible** to the bulk feature (+50.6 cubic angstroms) | 1,817 | 290 | **15.96%** | 302 | 43 |
| all missense | 19,578 | 2,348 | 11.99% | 3,266 | 47 |

**The rows the volume feature cannot see are fatal less often than the panel average, and the rows it
can see are fatal more often than average.** The blindness is not a lost opportunity; it is the feature
correctly ignoring small changes. Any skill built to "recover the 1,842 invisible rows" would be
recovering mostly tolerated substitutions, and under the one-sided-assay caveat (D-045) a good part of
that 8.96% versus 15.96% gap could itself be editing failure rather than tolerance — V to I and M to I
change one or two heavy atoms and may simply be edited less efficiently. **That is a test this box
cannot run**, because there is no editing-success readout.

---

## 6. The mandatory increment analysis

Measure for every cell: MCC, logistic regression, grouped 5-fold cross-validation with folds split by
gene, threshold set so the number of rows called fatal equals the number actually fatal in that
population. `base3` = buried-bulk + RSA + volume change.

### All 19,578 missense rows, 2,348 fatal, 47 genes

| model | MCC | increment over its own comparator |
|---|---|---|
| buried-bulk alone | 0.0539 | — |
| buried-bulk + branch rule | 0.0607 | **+0.0068** |
| `base3` | 0.0336 | — |
| `base3` + branch rule | 0.0360 | **+0.0024** |
| `base3` + reference-is-methionine indicator (no geometry) | 0.0326 | -0.0010 |
| `base3` + helix-propensity delta, gated on helix interior | 0.0539 | +0.0203 |
| **`base3` + "in an experimental helix interior" indicator (no branching)** | **0.0602** | **+0.0266** |
| `base3` + methionine indicator + helix-interior indicator | 0.0592 | +0.0256 |
| branch rule alone | -0.0555 | — |
| relaxed rule (any alternative beta-branched, in helix interior) | 0.0210 with `base3` | -0.0126 |

### Rows that introduce isoleucine only, 3,659 rows, 455 fatal, 44 genes

| model | MCC |
|---|---|
| `base3` | 0.0362 |
| `base3` + branch rule | 0.0588 |
| `base3` + reference-is-methionine indicator | 0.0437 |
| `base3` + helix-interior indicator | 0.0086 |

Inside this population the "branch rule" is close to a methionine indicator crossed with a helix gate,
and the +0.0226 it shows is of the same size as the drop caused by the helix-interior indicator alone
(-0.0276). Both are inside the noise of a 44-gene 5-fold split with 455 positives.

### True beta-branch introduction only, 468 rows, 47 fatal, 29 genes

Reported but **not** to be used: the rule is nearly constant inside the population it defines, 47 fatal
rows spread over 29 genes, and `base3` alone scores **-0.1116** there, which is a sign the fit is
unstable rather than that physics is anti-predictive. Numbers in
`Q3-branch_rule_results.json`, key `increment`.

**Reading, stated plainly.** A gain that vanishes when buried bulk is included is not a gain. This one
does not quite vanish — it is +0.0024 on the full physics model and +0.0068 on buried bulk alone — but
it is an order of magnitude smaller than the +0.0266 available from a feature that knows nothing about
beta branching and only knows **"this residue sits in the middle of a helix somebody actually solved by
X-ray crystallography"**. The honest conclusion is that the curated element table is the valuable
artifact of this question and the beta-branch rule is not.

### What the helix-interior indicator is, and why it is not yet a finding either

+0.0266 is a real measured increment, but the feature it comes from differs from the rest of the panel
on: RSA, pLDDT, which genes have solved structures at all (41 of 47 accessions), and which *parts* of
those genes were ordered enough to crystallise. That last one is the D-038 and D-040 failure mode —
every per-gene criterion in this project turned out to be downstream of protein length, and nine
confident conclusions were retracted as selection or composition artefacts. **"Was this residue in a
region somebody could crystallise" is a selection variable, not a physical one.** It is handed to the
worker in `Q3-SPEC.md` as a candidate to be tested against a matched structural-coverage control,
and it is not claimed as a gain here.

---

## 7. The validation problem that affects every Track 1 number, including these

`features/residue_features.csv` covers **47 genes. 39 of them are exactly the 39 genes of
`ffff-proto5`**, the test box. The eight panel genes absent from proto5 are ELOF1, HPRT1, KRAS, MCL1,
PSMA6, RPS20, SNRPD1, SOX10.

So **the panel is a superset of the test box**, and every sweep in this document — and every sweep in
Track 1 built on this file — is computed on data that includes the box we will be scored on. The
validation box `ffff-val` does not exist yet (`aiscientist/BACKLOG.md`), and the HIERARCHY rule says
that blocks skill tuning.

Three things were done about it rather than noted and ignored:

1. **The rule's constants were not chosen by the score.** They were fixed from the helix hydrogen-bond
   geometry (section 4) and the sweep is reported for transparency, not as a selection.
2. **No file in proto5's `private/` was read.** Only `public.json`, for the gene and cell-line lists.
3. **The eight non-proto5 genes were measured as a de facto held-out set.** It has no power:

| stratum, 8 non-proto5 genes | rows | fatal | fatal rate |
|---|---|---|---|
| all missense | 1,056 | 103 | 9.75% |
| alternative = isoleucine | 162 | 7 | 4.32% |
| true beta-branch introduction | **18** | **0** | **0.0%** |

**Eighteen rows and zero fatal calls, in two genes.** Per the one-metric's-zero rule, that zero is a
property of the measure: 18 rows at a 10% base rate expects 1.8 fatal calls, so observing 0 is
unremarkable and carries no information about the rule. **The rule cannot be validated out of sample
with the data this project currently has.** That is a reason to build `ffff-val`, and it is the reason
this queen reports a negative verdict rather than a tuned rule.

---

## 8. The control the propensity story fails: the same rule inside beta strands

If the mechanism is the one in `Q3-propensity_sources.md` section 1 — a beta branch collides with the
coiled backbone of a **helix** and loses rotational freedom — then the same gate applied to an
**extended beta strand**, where the beta-carbon substituents point away from the backbone, should do
nothing. Kim & Berg's experimental sheet scale makes isoleucine the most sheet-favouring residue of all
twenty (-0.56 kcal/mol, glycine = 0.00), so if anything the substitution should be *stabilising* there.

Measure: UniProt `Beta strand` elements with PDB evidence, interior defined as end distance >= 2 and
element length >= 4 (strands are shorter than helices, so 6 would empty the stratum).

| stratum | rows | fatal | fatal rate | distinct changes | distinct with a fatal row | genes |
|---|---|---|---|---|---|---|
| all missense in an observed strand interior | 648 | 98 | 15.12% | 108 | 26 | 22 |
| branch introduced, strand interior | **24** | **9** | **37.50%** | **4** | **2** | 3 |
| not branch introduced, strand interior | 624 | 89 | 14.26% | 104 | 24 | 22 |
| alternative = isoleucine, any observed strand position | 504 | 58 | **11.51%** | 84 | 18 | 31 |

The ratio in strands is **2.63**, *higher* than the 1.60 in helices, on 4 distinct changes with 2 fatal
rows. Two readings, and the second is the one to keep:

- The signal is **not** specific to the conformation whose physics the rule is built on. A propensity
  rule that fires equally in the conformation where its mechanism cannot operate is not measuring
  propensity; it is measuring "observed, ordered, buried structure".
- Taken at face value, 4 distinct changes with 2 fatal rows is below the project's own reportability
  bar twice over (D-308).

Note also that isoleucine introduction **anywhere** in an observed strand is fatal at 11.51%, *below*
the 11.99% panel base rate. The enrichment exists only after the interior gate narrows the set to 24
rows.

---

## 9. What this contribution CANNOT say

This section is the deliverable, not the disclaimer.

1. **It cannot say that beta-branch introduction in a helix interior is lethal.** The matched ratio is
   1.60 on 12 distinct protein changes, 6 of which have any fatal row, and it falls to 1.18 or 1.23
   when either TFRC M436I or BAX M20I is removed. By the project's own D-308 standard this is not a
   finding.
2. **It cannot say the rule is useless either.** A 1.60 matched ratio on 12 changes is not evidence of
   absence. The honest statement is **"undetermined, and undeterminable at this sample size"** — the
   class is 468 rows because our cytosine base editors reach only 26 of 380 possible substitutions and
   valine is never introduced (0 rows) while threonine is introduced 12 times (D-015, D-020, D-306).
   The physical hypothesis is untested here, not refuted.
3. **It cannot separate the branch from the methionine.** Of 468 branch-introducing rows, 456 are M to
   I. Methionine is unusual in its own right: a long flexible unbranched side chain ending in a sulfur
   atom, often buried, often a packing filler, and the initiator residue of every protein. Any effect
   attributed to "losing the unbranched state" could equally be "losing a sulfur" or "losing a flexible
   plug". **No substitution in this panel introduces a beta branch from a residue other than
   methionine or alanine**, so the two cannot be told apart with this data at all.
4. **It cannot claim a FULL read of the propensity literature.** Every per-residue number in
   `Q3-propensity_table.csv` is a **SECONDHAND** database transcription (AAindex); the Science 1990,
   Nature 1993 and PNAS 1999 primary papers were **NOT-OPENED**; four further primary measurements
   (Chakrabartty 1994, Rohl 1996, Minor & Kim 1994, Smith 1994) were read at **ABSTRACT** only, three
   of them paywalled and two served by PubMed Central as scanned PDFs. The transcription was verified
   against a mechanical re-parse (80 of 80 values), which checks my copying, **not** AAindex's.
5. **It cannot say which direction the propensity even points for M to I.** The experimental
   O'Neil-DeGrado coiled-coil scale says the helix gets 0.27 kcal/mol harder to form; the computed
   Koehl-Levitt scale says 0.17 kcal/mol easier. The literature disagrees in sign on the only
   substitution the rule applies to. These are not two agreeing estimates and they are not one
   estimate either — they are one experiment and one computation that contradict each other.
6. **It cannot transfer a peptide propensity into a protein core.** Both experimental scales were
   measured at a solvent-exposed guest site in a small designed host peptide. 41.5% of isoleucine-
   introducing rows are buried, and the fired rows average RSA 0.199. The scale was never measured
   there.
7. **It cannot distinguish tolerated from never-edited.** Every one of the 72 fired rows has a single
   guide RNA and the assay is one-sided (D-045): at an editing-failure rate of roughly a third, a
   near-zero log fold change is ambiguous. The 54 non-fatal fired rows are **not** 54 demonstrations
   that the substitution is tolerated.
8. **It cannot claim the helix-interior indicator's +0.0266 as a gain.** It is a measured increment
   whose feature is confounded with burial, model confidence, and which parts of which proteins were
   crystallisable. Until it is tested against a structural-coverage-matched control it is a candidate,
   and this project has retracted nine conclusions that looked exactly this good at this stage.
9. **No number in this document is an out-of-sample number.** 39 of the 47 panel genes are proto5's
   genes. The de facto held-out set has 18 branch-introducing rows and 0 fatal calls. Any score here
   that is later compared with a proto5 score is comparing a set with its own superset.
10. **It cannot explain why the beta-sheet side behaves like the helix side.** The Kim & Berg sheet
    scale makes isoleucine the single most sheet-favouring amino acid (-0.56 kcal/mol against glycine
    = 0.00), so introducing isoleucine into an observed beta strand should be neutral-to-stabilising
    and should **not** be enriched for lethality. Measured (section 8), the branch-introducing rows in
    an observed strand interior are fatal at **37.50%** against **14.26%** for other substitutions in
    the same strand interiors — a *higher* ratio than the helix result the propensity story predicts.
    It rests on 4 distinct changes with 2 fatal, so it is not a finding; but it is a direct sign that
    what the gate is picking up is **structural context and burial, not conformational propensity**.
    A rule built on propensity should not fire equally well in the one conformation where its own
    mechanism does not apply.
