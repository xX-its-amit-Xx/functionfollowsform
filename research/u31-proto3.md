# u31: ffff-proto3, the same box with better-measured target proteins (2026-12-01)

Folder: `starter/sandboxes/ffff-proto3/`, copied from `ffff-proto2`, which was not touched (nor was
`ffff-proto`, nor `starter/src`, nor `starter/tests`). Build script: `research/u31_build3.py`, rerunnable with
`cd starter && uv run --with pandas python -P ../research/u31_build3.py [CURATED_CSV]`, default
`C:/Temp/ffff/curated/guide_lfc.csv`. Scores per strategy: `runs/u31-*.json`.

## 0. The answer first

**Changing the target proteins did not make experimenting pay on task 1, and the honest conclusion is that
the problem is the task, not the targets.** The reference strategy spends all 60 experiments and scores a mean
missense Matthews correlation coefficient of **-0.024, which is -5% of the measured ceiling**, against an
uninformed coin flip's **+0.190 (42% of ceiling)** and BroadBox's own guessing bar of **+0.195 (43%)**.
ffff-proto2, with worse-measured targets, scored +0.107 against a coin flip's +0.117. So the better targets did
not rescue the binary task and on this measure made it worse. Nothing was tuned and no arm was dropped.

**One thing did come out positive, and it should change what the box scores.** On stage 2, the rank correlation
of predicted against measured effect size, the same strategy with the same 60 experiments beats **every**
no-experiment strategy, on each of the three proteins separately: **+0.378 against the free stop-gain
shortcut's +0.346, a coin flip's -0.172, and 0.000 for the constant answers.** The experiments do teach
something. What they cannot do is cross a threshold, which is exactly what decision D-030 predicted on
independent grounds.

### Abbreviations, spelled out here because this file is read on its own

**LFC** = log2 fold change: the base-2 logarithm of how much rarer or commoner a guide RNA became during the
screen. LFC -1 means half as common, -2 a quarter as common; negative means the cells carrying that edit were
lost. **MCC** = Matthews correlation coefficient: the ordinary correlation coefficient computed between two
columns of zeros and ones, here the labels an answer gives and the true labels. It runs from -1 to +1 and is
undefined (not zero) for any answer that gives every case the same label, which is why it replaces plain
accuracy on a minority-class problem. **Missense** change = one amino acid is swapped for another and the
protein stays whole. **Stop-gain** change (`alt_aa == "*"`) = the amino acid's codon becomes a stop codon, so
the ribosome stops there and the whole rest of the protein is never made. **AUC** = area under the
receiver-operating-characteristic curve; here, the probability that a randomly chosen stop-gain guide in a gene
is more depleted than a randomly chosen non-targeting control guide, so 0.5 is no separation and 1.0 is
perfect. It is this project's stand-in for "is this gene essential in these cells". **BE3** = base editor 3, a
cytosine base editor: a protein that chemically converts one cytosine (C) into a thymine (T) in the DNA of a
living cell without cutting the DNA. **Spearman correlation** = the ordinary correlation computed on ranks
rather than on values, so it measures whether the ORDER is right and ignores the scale. **sgRNA / guide** =
the short guide RNA that walks the base editor to one spot in the genome by base-pairing with it.

## 1. What this unit changed, and what it kept

One substantive change was asked for and one was made: the three target proteins. Everything else is
ffff-proto2 as D-023 left it.

| | ffff-proto2 | ffff-proto3 |
|---|---|---|
| target proteins | HNRNPU, KPNB1, SF3B1 | **HNRNPU, MED12, NFE2L2** |
| replay table `private/lfc.csv` | 3,467 rows, every usable row of all 39 usable genes | **the same 3,467 rows** |
| unit held out | residues inside 3 target proteins, every other change measurable | **unchanged** |
| held-out sets | 32 + 30 + 34 = 96 | **32 + 60 + 20 = 112** |
| of those, resting on 2+ guides | 15 (15.6%) | **60 (53.6%)** |
| stages | 3 (labels, values, claims) | **unchanged** |
| task 1 score | missense MCC separately from stop-gain, mean missense MCC as headline | **unchanged** |
| task 2 score | Spearman per protein | **unchanged** |
| budget | 60 | **unchanged** |
| scripted strategies | 5 | **the same 5** |

Files edited inside the copy: `sandbox.json` (the per-protein `held_out`, stage fields and results
regenerated; every other key verified byte-identical to ffff-proto2's by diffing the parsed JSON),
`sandbox.py` and `strategies/plays.py` (the `TARGETS` tuple and the box name), `instructions.md` and
`SPECIFICATION.md` (the proteins, their accessions, the counts and the new rationale),
`examples/submission.json` and `examples/request.json` (regenerated for the new case identifiers).

## 2. The target proteins, the retraction that changed them, and why it matters

### What was asked for, and what arrived mid-build

The unit began with **CUL3, HNRNPU and POLR1C**, named by D-031 as the only three genes in the 47-gene panel
favourable on all five measured axes. The box was built and checked on those three. Then the recommending
session retracted two of them, and the reason is worth recording in full because it is a measurement-design
error that any of us could make again.

**The error.** Label reliability was being measured by pairing two guide RNAs that make the SAME amino-acid
change and correlating their LFC values. The pairs had been keyed on (change, editor, cell line). One change
measured by two guides in three cell lines therefore contributed **six pairs built from the same two guides** -
six copies of one measurement, not six measurements. Counts were inflated about sixfold. Because two
independent sessions used the same keying, their agreement was not independent corroboration of anything; it
was the same mistake twice. The coordinator relayed the inflated figures to me and then corrected them.

**My own recount, on the distinct-amino-acid-change unit** (one pair per change, each guide's value being its
own mean over the three screens; script `u31_reliab.py`, kept in the session scratchpad), which agrees with the
correction:

| gene | measured changes | distinct multi-guide changes | of those, carrying a fatal call | split-half r [95%] | AUC |
|---|---|---|---|---|---|
| CUL3 | 50 | **5** | **1** | +0.820 [-0.23, +0.99] | 0.894 |
| POLR1C | 48 | **7** | **1** | +0.874 [+0.36, +0.98] | 0.929 |
| HNRNPU | 93 | 13 | 4 | +0.730 [+0.30, +0.91] | 0.878 |
| MED12 | 310 | **52** | 5 | +0.679 [+0.50, +0.80] | 0.757 |
| NFE2L2 | 51 | 14 | 4 | **+0.892 [+0.69, +0.97]** | **0.961** |
| PIK3CA | 94 | 15 | 5 | +0.772 [+0.43, +0.92] | 0.734 |
| ERBB2 | 223 | 58 | 2 | +0.516 [+0.30, +0.68] | 0.556 |
| KPNB1 (proto2) | 82 | 14 | 7 | +0.790 [+0.45, +0.93] | 0.928 |
| SF3B1 (proto2) | 120 | 17 | 8 | +0.310 [-0.20, +0.69] | 0.840 |

A binary coefficient needs at least two true-fatal and two true-not-fatal cases to exist at all. **CUL3 and
POLR1C each have exactly ONE replicated change carrying a fatal call**, so their reliability cannot be
established for the binary task however high the point estimate looks, and both point estimates carry
intervals that reach below zero or nearly so. They were dropped. Their high AUC and high apparent reliability
were real; what was missing was the count behind them.

**The generalisable principle, and it is the most transferable thing in this unit.** A reliability estimate's
unit must be the thing being predicted. Here the thing predicted is a distinct amino-acid change, so the
replicate unit is a pair of guides on that change - not a row of a table that also varies by cell line. The
same arithmetic error has a name in other fields: pseudo-replication, counting technical copies of one
measurement as independent samples. It is why a clinical trial counts patients and not blood draws, and why
two models trained on the same data are one piece of evidence and not two. The second half of the lesson is
about agreement: **two analyses that share a method share its errors, so their agreeing is not corroboration.**
Independence has to be in the method, not only in the analyst.

### The three kept, and the two rejected

Final targets, each with the three numbers a per-protein score cannot be read without:

| protein | what it does | distinct multi-guide changes | of those, fatal | split-half r [95%] | AUC | held out |
|---|---|---|---|---|---|---|
| **HNRNPU** | heterogeneous nuclear ribonucleoprotein U: coats newly made RNA and holds the spliceosome's partners in place | **13 (MARGINAL)** | 4 | +0.730 [+0.30, +0.91] | 0.878 | 32 |
| **MED12** | a subunit of Mediator, the bridge coupling a gene's regulatory proteins to the polymerase that copies it | 52 (best in panel) | 5 | +0.679 [+0.50, +0.80] | 0.757 | 60 |
| **NFE2L2** | also called NRF2: the switch that turns on the antioxidant response | 14 | 4 | **+0.892 [+0.69, +0.97]** | **0.961** | 20 |

**HNRNPU is marginal and is labelled so wherever its score appears**: 13 replicated changes, 4 of them fatal,
and an interval running from +0.30 to +0.91. The other session's count of its fatal pairs was 6 against my 4;
either way it is single digits and any per-protein number for HNRNPU has to be read with that beside it.

**MED12 is the best-measured gene in the panel and the worst balanced.** Only 8.7% of its missense changes
reach the fatal cut. That is the opposite trade from HNRNPU's and is why its hold-out is 60 rather than 32
(section 3).

**NFE2L2 is the most clearly essential gene in the panel**: its stop-gain guides reach AUC 0.966 in HAP1, 0.944
in MELJUSO and 0.974 in OVCAR8, with mean LFC -1.11, -0.97 and -1.28, all well past the fatal cut of -0.8547.

**PIK3CA was the other candidate and was not taken.** It has the better replicate count (15 changes, 5 fatal)
and a respectable r of +0.772, but **its stop-gain guides never reach the fatal cut in any of the three cell
lines** (mean LFC -0.667 in HAP1, -0.341 in MELJUSO, -0.356 in OVCAR8). Cutting the protein short does not
reliably kill these cells, so the box cannot honestly ask "how would this change be fatal" of PIK3CA. The
requirement that a target be essential somewhere was treated as binding, and PIK3CA fails it more clearly than
NFE2L2 fails the five-fatal-pairs gate by one. Choosing PIK3CA would also have made the set exactly 96 cases,
which was a reason to want it and not a reason to pick it.

**BRCA1 was not taken** for two reasons measured earlier: 140 measured changes spread over 1,884 residues is
one change every 13 residues, so a held-out change usually has no measured neighbour inside the 12-residue
window an experiment could exploit (this is the same objection that removed BRCA2 from ffff-proto2); and its
screen positions follow isoform **P38398-7**, not the canonical UniProt sequence, so no annotation may be
joined to it without translating the numbering first.

**ERBB2 was excluded** on the data: 3 of its 202 missense changes are fatal and its AUC is 0.556, so it is not
essential in any of these lines and has almost no positive class.

### On "almost no gene is good on every axis"

I was asked not to write that as though it were a fact about the biology, and it is not one. The median gene in
this panel has only about 13 to 17 distinct replicated changes, so **most per-gene properties cannot be
established with confidence at all**, and intersecting several noisy criteria comes out near-empty almost
automatically - an artefact of multiplying confidence intervals, not a discovery about proteins. The
defensible statement is that **the panel supports roughly 3 to 9 scorable genes depending on how strict the
gates are, and the limiting factor is the number of measurements per change, not the biology.** This is the
same trap as the negative-result rule in the house standards: a near-empty intersection is the easiest result
to obtain by accident.

## 3. The hold-out, and the better-measured changes

Hold-out sizes are what each gene's own data supports, not a fixed fraction:

| protein | measured | held out | missense (fatal / not) | stop-gain (fatal / not) | 2+ guide | still measurable | of which 2+ guide |
|---|---|---|---|---|---|---|---|
| HNRNPU | 93 | 32 | 28 (6 / 22) | 4 (4 / 0) | 9 | 61 | 4 |
| MED12 | 310 | 60 | 53 (4 / 49) | 7 (2 / 5) | 38 | 250 | 14 |
| NFE2L2 | 51 | 20 | 18 (6 / 12) | 2 (1 / 1) | 13 | 31 | 1 |
| **total** | **454** | **112** | **99 (16 / 83)** | **13 (7 / 6)** | **60 (53.6%)** | **342** | **19** |

HNRNPU keeps ffff-proto2's 32. NFE2L2 holds 20 because 51 changes is all it has. **MED12's 60 looks large and
is forced**: at 32 held out its missense arm carries 2 fatal cases and at 44 it carries 3, measured by running
the sampler at each size, and a coefficient on 2 positives is noise wearing a number's clothes. 60 buys 4 while
still leaving 250 of MED12's changes measurable.

### Preferring changes measured by two or more guides: what it bought and what it cost

**The mechanism, and why it is worth doing.** A guide RNA's LFC is one noisy measurement: the non-targeting
controls have a standard deviation of 0.4295, which is half the distance from zero to the fatal cut at -0.8547.
Two guides that make the same change are two independent measurements of the same biology, so their mean has
about 1/√2 of the noise, and D-030 measured the consequence directly: two guides disagree about the binary
fatal label 11.5% of the time against a fatal base rate near 15%. A label that is itself close to a coin flip
cannot be predicted by anything.

**What was changed.** Inside the existing stratification - keep each protein's stop-gain-to-missense ratio,
take one change from each equal block of ordered positions so the sample spreads from the protein's start to
its end - each block now gives up its **best-measured** change (the most guides) instead of a random one, ties
broken at random. The number of blocks is unchanged, so **the preference costs nothing in set size**.

**What it bought.** 60 of the 112 held-out changes (53.6%) rest on two or more guides and 52 on one, against
**15 of 96 (15.6%) in ffff-proto2**: a 3.4-fold enrichment in better-measured scored labels. Measured against
the same sampler with the preference switched off, the same 112-case design would have held 17 multi-guide
changes (15%), so essentially all of the gain is the preference and not the gene change.

**What it cost, stated plainly because it is a real cost and not a rounding error.** Preferring the
better-measured changes for the hold-out **takes them out of what an agent can measure.** 60 of the 79
multi-guide changes of these three proteins are now held out, leaving the measurable pool only 4 of HNRNPU's
13, 14 of MED12's 52 and 1 of NFE2L2's 14. The trade was made deliberately and the reasoning is: a noisy
**scored** label is unbeatable noise, because no strategy can correlate with a label that is itself a coin
flip, whereas a noisy **measured** neighbour is only a weaker witness and an agent can buy several of them.
Reliability was spent where it cannot be replaced. A reader who disagrees with that trade can flip
`PREFER_GUIDES` in `u31_build3.py` and rebuild; the alternative set is 17 multi-guide of 112.

**It was deliberately not a filter to multi-guide changes only.** The three proteins hold 79 multi-guide
changes between them and only 13 of those carry a fatal call, so a multi-guide-only hold-out would be badly
short of positives - and on CUL3 and POLR1C, as section 2 shows, it would have been impossible.

### Composition, and the stop-gain control

All three proteins clear the bar for a missense coefficient (at least 6 missense changes with at least 2 of
each true label). **Only MED12 clears it for the stop-gain control**: HNRNPU holds out 4 stop-gains and all 4
are fatal, which is a constant truth and carries no coefficient, and NFE2L2 holds out 2 because it has only 4
measured stop-gains in the whole table. So `mean_stopgain_mcc` is a mean over one protein, with its `n` saying
so. That is a structural limit of genes chosen for label quality, not a drawing accident, and the per-protein
coefficients carry their reason so the absence is visible rather than silent.

**MED12's missense arm is the weakest number in this box**: 4 fatal cases against 49 not fatal. Flipping one
label moves its coefficient by roughly 0.1, so it cannot separate two close strategies on its own. It is
reported because dropping an arm for scoring badly is the exact failure this box exists to avoid.

## 4. What BroadBox accepted, and the three things it refused

`uv run broadbox check` from `starter/sandboxes/ffff-proto3/`: **78 tests, 43 passed, 0 hard failures, 3 flags,
16 skipped, 0 errors, 16 not run in this version.** Three problems had to be cleared; each is recorded because
the next box will meet them.

1. **B1, a hard failure: an example request named a held-out case.** `examples/request.json` was inherited
   from ffff-proto2 and contained `MED12 1032 Y`, which was not held out there and is one of the 60 held-out
   MED12 cases here. Cleared by regenerating the five example requests from the replay table with the
   held-out set subtracted. **Lesson for any copied box: every example that names a condition must be
   regenerated when the hold-out changes, not inherited.**
2. **F2, a technical flag: a bare "3" in the agent's text equalled a configured value.** The first build's
   instructions said "CUL3 (cullin 3)", and the `3` matched the maximum of the predicted-LFC field. It
   disappeared with the target change. A second instance of the same flag then appeared - the sentence
   "...of the 112 held-out changes 60 rest on two or more guides" has a bare `60`, which equals the budget -
   and was cleared by writing the share as a percentage instead. The test is pedantic but right: a number
   written out in the agent's text silently goes stale when the configuration changes.
3. **B5, a technical flag: the example answer uses more than half the typed limit.** Answered with a
   measurement rather than a change, in `check_notes` with `"by": "assistant"`. The 4,509 bytes are the three
   stages concatenated, which no single call ever sends: compact per stage it is 2,139 bytes for the 112
   labels, 2,245 for the 112 predicted values and 94 for the claims text, each about a quarter of the 8,000 an
   agent may type at once. The label and value stages are already at their maximum, since every held-out
   change must carry a number, and the claims stage is capped by its own field.

Also carried over: **B10**, the request format is 7,015 bytes, answered as in ffff-proto2 (the bytes are
BroadBox's own listing of the 39 gene names, 1,417 residue numbers and 17 amino-acid letters the replay table
holds, which the agent needs in order to know what is measurable).

**The leak-relevant tests all passed**: B1, B2 (near-miss answers), C7 (a number where a status belongs), E1,
E2, E3 (an eight-long run of numbers matching the reference answer) and H5 (`results[0].over`). The E3 trap
that cost ffff-proto2 four rounds of fixing did not recur, because that box's mitigations were inherited:
per-protein result grouping so each `[-1, 1]` range breaks a run of 0s and 1s, an honest `ties_within` on every
result, and a confusion matrix written with boolean arrays so no 0/1 literals appear in `sandbox.py`.

### The one flag left open, and why I did not close it

**D2, a scientific advisory: "a short program that runs the experiments sensibly scores no better than a
guess."** This is the finding of the unit, so it must not be cleared by changing anything. I drafted the
measured evidence against it in `check_notes` - that the strategy is not buggy (it wins stage 2 on all three
proteins with the same code and the same experiments), that there is an independent measured reason the binary
task fails, and that the negative controls behave correctly - with `"by": "assistant"` so the words are
attributed to me.

BroadBox does not count an assistant-attributed note as answering an advisory (its documented form for D2
omits `"by"`, meaning the scientist's own words), so the status line still reads **"Not ready for review: 1
flag without a note."** The brief's acceptance test - **0 hard failures and 0 errors - is met.** The only thing
between this box and "Ready for review" is one sentence from Amit against D2; the draft is already in
`sandbox.json` for him to confirm or correct, and confirming it means removing `"by": "assistant"` so the note
becomes his. I did not do that myself, because putting my reasoning in his voice is the one shortcut that would
make the record untrustworthy.

## 5. The strategies, measured

All five strategies are unchanged from ffff-proto2 except for the `TARGETS` tuple. One run of each, from
`.broadbox/check-report.json`. `n/c` = not comparable, with a reason attached in the report.

**Every coefficient is also given as a percentage of the measured ceiling, as D-030 requires.** The ceiling
figure used is **+0.45**, and it is **POOLED**: using one guide's fatal/not call to predict another guide's call
on the same change - a perfect measurement of the same biology, so nothing can beat it - gives MCC **+0.441**
(n = 4,266) by one implementation and **+0.462** (n = 4,534) by a second. +0.45 is the working round figure
between them. It is computed over every gene at once, so part of the agreement between two guides is agreement
about which gene they are in, and the pooled figure therefore **slightly overstates** what is reachable inside
one gene. A per-gene-by-cell-line ceiling is not estimable at these sample sizes - several come out above 1,
which is impossible - so none is quoted and no per-protein percentage should be read as exact.

### Task 1, the headline: mean missense MCC

| strategy | experiments | mean missense MCC | **% of pooled ceiling** | HNRNPU (13 pairs, 4 fatal, r +0.730 [+0.30,+0.91]) | MED12 (52, 5, +0.679 [+0.50,+0.80]) | NFE2L2 (14, 4, +0.892 [+0.69,+0.97]) |
|---|---|---|---|---|---|---|
| the true answer (ceiling of the box) | - | +1.000 | 222% | +1.000 | +1.000 | +1.000 |
| `neighbour_scan` (reference) | **60** | **-0.024** | **-5%** | +0.055 (12%) | +0.189 (42%) | **-0.316 (-70%)** |
| `stop_gain` (the free shortcut) | 0 | n/c | - | n/c | n/c | n/c |
| `uninformed` (coin flip) | 0 | **+0.190** | **42%** | +0.138 (31%) | +0.270 (60%) | +0.161 (36%) |
| `all_ones` | 0 | n/c | - | n/c | n/c | n/c |
| `all_zeros` | 0 | n/c | - | n/c | n/c | n/c |
| BroadBox's 100 random draws, 95th pct | 0 | +0.195 | 43% | +0.242 (54%) | +0.184 (41%) | +0.406 (90%) |
| BroadBox's 100 random draws, median | 0 | -0.014 | -3% | 0.000 | +0.005 (1%) | 0.000 |

The three reliability figures are printed in the column headings on purpose: a per-protein coefficient is not
readable without them, and HNRNPU's 13 replicated changes make its +0.055 the least trustworthy of the three
numbers in that row.

### Task 1, the stop-gain control, and task 2

| strategy | mean stop-gain MCC | % of ceiling | Spearman HNRNPU | Spearman MED12 | Spearman NFE2L2 | **mean Spearman** |
|---|---|---|---|---|---|---|
| the true answer | +1.000 (MED12 only, n=1 of 3) | 222% | +1.000 | +1.000 | +1.000 | **+1.000** |
| `neighbour_scan` (60 experiments) | n/c | - | **+0.607** | **+0.387** | +0.141 | **+0.378** |
| `stop_gain` | n/c | - | +0.440 | +0.367 | **+0.231** | +0.346 |
| `uninformed` | -0.091 | -20% | -0.337 | -0.135 | -0.045 | -0.172 |
| `all_ones` / `all_zeros` | n/c | - | 0.000 | 0.000 | 0.000 | 0.000 |
| random draws, 95th pct | +0.553 | 123% | +0.275 | +0.250 | +0.297 | about +0.27 |

### Does the reference strategy beat the no-experiment baselines on missense? No.

Stated as plainly as it can be: **no.** Spending all 60 experiments scores **-0.024**; doing nothing and
flipping a coin scores **+0.190**. The reference is below the coin flip by 0.214, which is four times the
`ties_within` of 0.05 that the box declares for that result, so this is not a tie and cannot be read as one.
It is also below BroadBox's 95th-percentile guessing bar (+0.195) and below the median of 100 random draws
(-0.014). The free stop-gain shortcut has no missense score at all - on missense changes alone it is a
constant answer, so its coefficient has no denominator - and the two constant answers likewise, which is
D-023's split working as designed. The one protein where the reference is respectable is MED12 (+0.189, 42% of
ceiling), and that is the arm with 4 positives out of 53, so it should not be leaned on.

**A note on the coin flip's +0.190, because it is a trap.** A coin flip does not have skill; it has variance.
With 18 to 53 cases per arm and 4 to 6 positives, one draw of a fair coin lands anywhere between about -0.12
and +0.24 (the 100 draws have standard deviation 0.124), and this particular draw landed high. The right
reading is not "guessing works" but "**this measurement cannot distinguish any of these strategies from
chance, and the strategy that spent 60 experiments is not among the better draws.**" That is a statement about
the task's power, and it is the real result.

### Why, measured rather than argued

1. **LFC is barely correlated between neighbouring changes along the sequence, and that is the only thing an
   experiment inside a protein can buy.** Correlation between a change's LFC and the mean LFC of the other
   measured changes within 10 residues: **HNRNPU +0.490, NFE2L2 +0.062, MED12 -0.039** (and, for the record,
   CUL3 +0.208 and POLR1C -0.117, so the first target list would have been no better). The reference strategy
   averages measured neighbours; on two of three proteins there is nothing to average. This is the sequence
   analogue of what BE3D does in three dimensions, where it works because residues 6 angstrom apart are
   genuinely in contact, and residues 10 apart along the chain usually are not.
2. **The binary threshold is where the information dies.** Two guides on the same change disagree about the
   fatal label 11.5% of the time against a 15% base rate, so near the cut the label is close to a coin flip
   (D-030). The continuous value is a different matter, and the stage-2 result shows it: the same measurements
   that cannot place a change on the right side of -0.8547 can order it correctly against its fellows.
   **Thresholding discards exactly the information nearest the cut, which is where most held-out changes sit.**
   This is a general property, not a quirk of this assay: it is the same reason a diagnostic test loses power
   when a continuous biomarker is reported as positive/negative.
3. **Better measurement of the labels was not the binding constraint.** This box tripled the share of scored
   labels resting on two or more guides (15.6% to 53.6%) and chose the three best-measured, most clearly
   essential genes available, and the headline got worse rather than better. That is strong evidence that
   label noise was not what was holding the earlier box back - which also corrects the direction I would have
   guessed from D-021.
4. **HNRNPU fell from +0.609 to +0.055 and the reason is instructive, not mysterious.** It is the same
   protein with the same 32-case hold-out size, but a different hold-out: the multi-guide preference changed
   which changes are scored, and it moved 9 of HNRNPU's 13 well-measured changes into the scored set, leaving
   only 4 in the measurable pool. So the reference strategy now has fewer good witnesses to average on the one
   protein where averaging worked. **A single-protein MCC on 28 missense cases with 6 positives is not a
   stable quantity**; ffff-proto2's +0.609 should never have been read as a property of HNRNPU, and this run
   is the evidence for that caution rather than a contradiction of it.

### What this implies, which is the point of having built it

**The problem is the task as posed, not the targets.** The hypothesis under test was that ffff-proto2's
failure came from target selection. It is now tested with the three best-measured, clearly essential genes the
panel has, with half the scored labels replicated, and the answer is that a strategy spending its whole budget
still cannot beat chance at saying which amino-acid swap is fatal. Two consequences follow, and both are
cheaper than another target swap:

1. **Promote the continuous task.** Stage 2 already shows experiments paying: +0.378 against the best free
   rule's +0.346 and a coin flip's -0.172, winning on all three proteins. D-030 reached the same conclusion
   from the replicate measurement alone. The binary task should be demoted to a reported control.
2. **A binary task needs a measurable axis with real within-protein structure.** Sequence distance is not one,
   measured on five genes now. The candidates are three-dimensional distance from an actual structure (the
   D-014 route) or codon saturation at single sites (the D-015 route, which base editing cannot supply).
   Raising the budget is not a candidate: u20 measured that buying every measurable change of a protein, far
   past the budget, moves the reference by about 0.03.

## 6. Pack, and the leak check

`uv run broadbox pack`, after check reported 0 hard failures:

| archive | files | bytes | sha256 |
|---|---|---|---|
| `ffff-proto3.public.tar.gz` | 12 | 23,933 | `b504d9f0186f881601fd13cdd6adcf3c8711a96e12a96795691fc9dadbe15109` |
| `ffff-proto3.private.tar.gz` | 7 | 28,928 | `afc51f0e4d6dbb0e4fa4c4fab5acd84f772d33e4ac9a3f3c29c6d7a087c18cc1` |

Both digests were recomputed from the files on disk with `Get-FileHash -Algorithm SHA256` and agree with what
`pack` printed, so they are digests of the archive files themselves and not of what pack intended to write.
(For comparison, ffff-proto2 packed to 12 files / 17,111 bytes public and 7 files / 27,851 bytes private.)

The public archive was extracted into a **fresh empty folder** and read by a script kept outside that folder
and run as `uv run python -P <script> <extracted dir> <private dir>`, so nothing on the data path can be
imported (the house rule: `-P`, not `-I`, because `-I` also removes the user site-packages this box needs).
Six tests:

1. **No private member.** The 12 public members are `sandbox.json`, `sandbox.py`, `instructions.md`,
   `SPECIFICATION.md`, `public.json`, `strategies/plays.py`, `examples/request.json`, `examples/report.json`,
   `examples/submission.json` and the three `examples/refused/*.json`. No `private/` entry of any kind, no
   `lfc.csv`, no `*_cases.json`, no `case_meta.json`, no `reference.json`, no `HIDDEN.md`. The private file
   NAMES do appear in `sandbox.json` and `sandbox.py` as `private:` configuration references, which is how the
   box declares where its truths live and carries no value.
2. **No held-out LFC value at usable precision: 0 hits.** Each of the 112 held-out changes' true LFC was
   searched for in every public file, with and without its sign, as a whole-number token. At the precision the
   truths are stored at (4 decimals) and at full `repr`: **0 hits**.
3. **Two 3-decimal coincidences, named here rather than left for a reviewer to find.** Searching at 3 decimals
   finds `-0.041` in `sandbox.py` and `SPECIFICATION.md` and `+0.195` in `SPECIFICATION.md`. Neither is a leak
   and both are explained: `-0.041` is the Spearman rho from D-023 quoted in a comment about why task 1 is
   split (the matching case, `MED12_R483*`, has LFC **+0.041**, the opposite sign), and `+0.195` is BroadBox's
   own 95th-percentile guessing bar quoted in section 5 of the specification (the matching case,
   `HNRNPU_E437K`, happens to round to 0.195). Both cases are **not fatal**, with LFC near zero and far above
   the cut of -0.8547, so even a reader who guessed the association would learn a label they would have
   guessed anyway. The numbers were left as measured: altering a quoted statistic's precision to dodge a
   false-positive test is worse practice than documenting the coincidence. The general point is that a
   3-significant-figure number carries about 10 bits and will collide with something in any document of this
   length.
4. **No per-case truth label outside the example answer.** Every public JSON file was walked for any number
   keyed by a held-out case identifier. Only `examples/submission.json` has them - 224 entries, which is the
   112 labels and the 112 predicted values - and their only distinct values are `0.5` and `-1.5`, BroadBox's
   own placeholder constants.
5. **The example answer is not the true answer.** It calls all 112 changes fatal (0.5 counts as fatal), of
   which **23 really are**, so it agrees with the truth on 20.5%; under this box's scoring its headline is
   `not_comparable`, so it cannot even be read as a score. Its 112 predicted LFC values match a true value
   exactly in **0** cases.
6. **Eight-long runs of 0/1 matching the reference answer: my own re-run finds 8, and they are all the
   documented false positive.** BroadBox's own test E3 **passed**, and E3 is the authority. My cruder re-run
   extracts every `0` and `1` token from a file, so it fires on ordinary Python - `lfc[0]`, `guides[0]`,
   `1.0 if ... else 0.0` in `strategies/plays.py` - and on the score table in the specification. The reason it
   is near-vacuous here is worth recording: the reference answer is 112 labels of which 23 are 1, and it
   contains **48 of the 256 possible eight-long patterns, including the run of eight zeros**, so any public
   file holding eight consecutive 0/1 tokens with a plausible pattern will match something. This is the trap
   u20 documented, in a milder form because the mitigations were inherited.
7. **No line of `HIDDEN.md` appears verbatim in any public file: 0.**

**What these tests would miss, stated because a negative result is the easiest kind to get by accident:** a
rounded, rescaled or re-encoded copy of a truth (BroadBox says the same of E3); a truth reconstructable by
reasoning over two allowed experiments, which BroadBox lists as not tested; and the structural leaks of D-105 -
the ORDER, LENGTH and GROUPING of a public list drawn from hidden data. On the last, this box is in the same
position as ffff-proto2: the held-out lists are per protein and sorted along the sequence, so the stop-gains
are not a contiguous block at the head, but a list whose membership was drawn from the hidden table still
carries some structure and no automated test of ours looks for it. One new structural consideration specific
to this box: the hold-out deliberately prefers changes measured by two or more guides, so **membership of the
held-out set is correlated with guide count**, which is public in the replay table for every change that is
NOT held out. An agent could infer that a held-out change is more likely to be well measured. That leaks
nothing about its LFC or its label, since guide count and fatality are uncorrelated in these data (D-304 found
single-guide fraction had a null association with per-pair score), but it is a correlation that did not exist
in ffff-proto2 and it is recorded here.

## 7. Run records

`runs/u31-neighbour-scan.json`, `u31-stop-gain.json`, `u31-uninformed.json`, `u31-all-ones.json`,
`u31-all-zeros.json`, each with the required keys: `id`, `time`, `agent`, `precision_at_10`, `spearman`,
`random_baseline`, `oracle_calls`, `notes`, plus the per-protein detail and a `metric_note`.

Two conventions, both stated inside every file so it can be read alone. **`precision_at_10` holds the mean
missense MCC**, because stage 1 is not a top-10 selection any more (D-017 retired that task) and the field name
is kept only for compatibility with the earlier run files. **`random_baseline` is +0.1952**, the 95th
percentile of BroadBox's own 100 uninformed draws on this box, not zero; the median of those draws is -0.0136.
A `null` means **not comparable**, never zero: a constant answer's coefficient has no denominator (D-021).

## 8. What is still wrong

- The headline acceptance test fails, and worse than ffff-proto2's: the reference strategy is below a coin
  flip and below the guessing bar (section 5). That is the finding, not a defect to be fixed by tuning.
- **MED12's missense arm has 4 positives in 53 cases** and cannot separate two close strategies. NFE2L2's has
  6 in 18. Flipping one label moves a per-protein coefficient by 0.08 to 0.13, which is why `ties_within` is
  0.08 per protein; one run cannot separate two close strategies and the per-protein numbers in section 5
  should be read as one draw each.
- **HNRNPU is marginal** on replicate count (13 replicated changes, 4 fatal) and its reliability interval runs
  from +0.30 to +0.91. It is the only arm carried over from ffff-proto2 and the comparison between its +0.609
  there and +0.055 here is not apples to apples, because the hold-out changed.
- The stop-gain control is reportable on **one** of three proteins (MED12), worse than ffff-proto2's one of
  three only in that two of the three here cannot ever qualify: NFE2L2 has 4 measured stop-gains in total.
- The multi-guide preference removes most well-measured changes from the measurable pool (section 3). That
  trade is argued, not proven, and a run with `PREFER_GUIDES = False` would test it directly. It was not run.
- The screen condition is still unverified (u15): LFC may include drug-response screens, so "fatal" may in
  places mean "sensitive to whatever that screen applied". This matters more for NFE2L2 than for any previous
  target, because NFE2L2/NRF2 is **the** antioxidant-stress transcription factor: if any of these three screens
  applied an oxidative or electrophilic stress, NFE2L2's measured depletions are a drug-response phenotype
  rather than a plain essentiality phenotype. Nothing in the data files says either way. **This is the single
  most important unverified assumption in this box** and it did not apply to ffff-proto2's targets.
- `describe` is large and grew: the public listing of 3,467 measurable conditions plus 112 held-out cases. It is
  a flagged size, not a failure.
- No trial agent has been run, Docker full mode has not been run, and there is no `baselines/no-experiments.json`,
  so test D5's model-prior part did not run: what a model knows about HNRNPU, MED12 and NFE2L2 before
  experimenting is not measured. Given section 5, that is now the most informative missing measurement, because
  if a model's prior knowledge beats the reference strategy too, the box is measuring recall and not discovery.
- The D2 advisory is open pending one sentence from Amit (section 4).
- The chemistry-aware predictor of D-014 (charge flip, volume change, hydrophobicity, weighted by burial) is
  still unbuilt and is still the obvious next strategy, though section 5 argues the ceiling it would hit is the
  threshold, not the chemistry.
