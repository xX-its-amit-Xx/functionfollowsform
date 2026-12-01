# Measurement-adequacy map for the 47 screen genes

**This replaces every gene list and every exclusion list in this project.** Both streams spent the
day building gates to decide which genes were good enough to score, and *every exclusion either of
us proposed was withdrawn*. The exercise was never "finding the good genes" — it was
**discovering which genes we have enough measurements for**.

A gene list implies a judgement about biology. A map states a fact about the data. So **no gene
here is described as unable to support a task.** The two honest labels are *shown capable* and
*not yet measured enough to say*.

## The unit, which took three attempts between two sessions

The question is whether a gene shows any lethal signal, so the independent unit is **one distinct
replicated change** (at least two distinct guides within one editor, cell line, screen and
library), counted once, scored fatal if fatal in **at least one** cell line.

Two units we each tried first, and why both are wrong:

- **Each gene's best-*sampled* cell line** (my first attempt). A gene essential in one line is
  tolerated in another (D-016), so the line with most measurements is not where lethality shows.
  Worse — ffff-cases found it can **invent a categorical zero that does not exist**: CUL3's
  best-sampled line has 0 fatal pairs while its HA1E line has 2. We were excluding genes on zeros
  the aggregation itself had created.
- **All lines pooled as independent trials** (their first attempt). That treats one change
  measured in 6 lines as 6 trials, inflating n sixfold — D-309's error in a new place.

## Why a zero needs power

With *n* replicated changes in a gene and a panel-wide probability *p* that such a change is fatal
somewhere, the chance of observing zero is **(1−p)ⁿ**. A gene showing no lethal signal is
informative only if *n* was large enough that a signal would probably have appeared. Otherwise
"no signal" and "no measurement" are indistinguishable, and only the first could justify
exclusion.

**And "never measured" is a third thing again**, categorically different from both: if no change
in a gene was targeted by two or more distinct guides in any single screen, there is no replicate
to compare and the question cannot be asked of this screen. Not *no signal* — *no measurement
capable of showing one*. This is the only distinction in the map that is a fact about the data
rather than about either stream's method.

- Panel replicated changes: **622**
- Fatal in at least one line: **155**
- So **p = 0.2492**
- **A zero needs n ≥ 11 replicated changes to be informative at 0.05.**

## Result

- **Shown capable** (a fatal signal was observed): **37**
- **Not yet measured enough to say**: **6** — BAK1, CD81, HPRT1, HRAS, NRAS, PEX10
- No signal *with* adequate measurement — the only category that could justify exclusion: **0** — NONE
- **Borderline**, p-value near alpha so the verdict flips on implementation choices: **NONE**
- **NEVER MEASURED** — no change in the gene was targeted by two or more distinct guides in any single screen, so the question cannot be asked of this screen at all: **4** — KRAS, PMAIP1, RPS20, SNRPD1
- **Genes excluded: 0.** The empty list is the result, not an omission.

- Positively qualified on both capability *and* label reliability: **ARNT, CD33, ERBB2, FOXA2, HNRNPU, MCL1, MED12, NF2, NFE2L2, PAX8, PIK3CA, RNH1, SOX10**

## Declare this bias when drawing a held-out set

The replicated-change count correlates **+0.844** with protein length, so any set chosen by
measurement adequacy is chosen largely **by protein length** and will over-represent long
multi-domain genes. That is a bias to declare, not a quality criterion. If length balance matters,
draw within length strata — and state plainly that short genes cannot currently be assessed.

## Per gene

| gene | length | missense replicated | missense fatal | all replicated | P(zero) | task 1 | reliability |
|---|---|---|---|---|---|---|---|
| EEF2 | 858 | 27 | 14 | 30 | - | shown capable | undetermined |
| BRCA2 | 3418 | 19 | 14 | 23 | - | shown capable | undetermined |
| BRCA1 | 1884 | 22 | 12 | 27 | - | shown capable | undetermined |
| SF3B1 | 1304 | 15 | 10 | 17 | - | shown capable | undetermined |
| ERBB2 | 1255 | 51 | 9 | 58 | - | shown capable | confidently above floor |
| MED12 | 2177 | 44 | 8 | 52 | - | shown capable | confidently above floor |
| NF1 | 2818 | 24 | 8 | 26 | - | shown capable | undetermined |
| PELP1 | 1180 | 55 | 7 | 57 | - | shown capable | undetermined |
| PIK3CA | 1068 | 15 | 7 | 15 | - | shown capable | confidently above floor |
| KPNB1 | 876 | 11 | 7 | 14 | - | shown capable | undetermined |
| NFE2L2 | 605 | 13 | 6 | 14 | - | shown capable | confidently above floor |
| PEX6 | 980 | 43 | 5 | 48 | - | shown capable | undetermined |
| FBXO42 | 717 | 21 | 5 | 22 | - | shown capable | undetermined |
| ICAM1 | 532 | 23 | 4 | 28 | - | shown capable | undetermined |
| ARNT | 789 | 20 | 4 | 23 | - | shown capable | confidently above floor |
| SLC25A28 | 364 | 12 | 4 | 13 | - | shown capable | undetermined |
| YAP1 | 504 | 22 | 3 | 25 | - | shown capable | undetermined |
| CD33 | 364 | 10 | 3 | 13 | - | shown capable | confidently above floor |
| SOX10 | 466 | 20 | 2 | 20 | - | shown capable | confidently above floor |
| FOXA2 | 457 | 19 | 2 | 22 | - | shown capable | confidently above floor |
| RNH1 | 461 | 11 | 2 | 12 | - | shown capable | confidently above floor |
| HNRNPU | 806 | 9 | 2 | 13 | - | shown capable | confidently above floor |
| NF2 | 595 | 7 | 2 | 10 | - | shown capable | confidently above floor |
| FAS | 335 | 4 | 2 | 4 | - | shown capable | too few changes to rate |
| MCL1 | 350 | 15 | 1 | 15 | - | shown capable | confidently above floor |
| STEAP3 | 488 | 14 | 1 | 16 | - | shown capable | undetermined |
| PAX8 | 450 | 13 | 1 | 16 | - | shown capable | confidently above floor |
| BCL2L2 | 193 | 7 | 1 | 7 | - | shown capable | too few changes to rate |
| POLR1C | 346 | 7 | 1 | 7 | - | shown capable | too few changes to rate |
| BAX | 192 | 6 | 1 | 9 | - | shown capable | undetermined |
| BCL2L1 | 233 | 5 | 1 | 7 | - | shown capable | too few changes to rate |
| TFRC | 760 | 5 | 1 | 10 | - | shown capable | undetermined |
| CUL3 | 768 | 4 | 1 | 5 | - | shown capable | too few changes to rate |
| ELOF1 | 83 | 3 | 1 | 3 | - | shown capable | too few changes to rate |
| TNFSF10 | 281 | 3 | 1 | 5 | - | shown capable | too few changes to rate |
| NUDT5 | 219 | 2 | 1 | 4 | - | shown capable | too few changes to rate |
| PSMA6 | 246 | 1 | 1 | 1 | - | shown capable | too few changes to rate |
| PEX10 | 326 | 9 | 0 | 9 | 0.0758 | not yet measured enough to say | undetermined |
| CD81 | 236 | 5 | 0 | 5 | 0.2386 | not yet measured enough to say | too few changes to rate |
| BAK1 | 211 | 2 | 0 | 2 | 0.5637 | not yet measured enough to say | too few changes to rate |
| HRAS | 189 | 2 | 0 | 3 | 0.5637 | not yet measured enough to say | too few changes to rate |
| HPRT1 | 218 | 1 | 0 | 1 | 0.7508 | not yet measured enough to say | too few changes to rate |
| NRAS | 189 | 1 | 0 | 1 | 0.7508 | not yet measured enough to say | too few changes to rate |
| KRAS | 189 | 0 | 0 | 0 | - | NEVER MEASURED - no replicated MISSENSE change exists in this screen (a gene may still carry a replicated stop-gain, as PMAIP1 does: Q11Ter) | not rated |
| PMAIP1 | 54 | 0 | 0 | 1 | - | NEVER MEASURED - no replicated MISSENSE change exists in this screen (a gene may still carry a replicated stop-gain, as PMAIP1 does: Q11Ter) | too few changes to rate |
| RPS20 | 119 | 0 | 0 | 0 | - | NEVER MEASURED - no replicated MISSENSE change exists in this screen (a gene may still carry a replicated stop-gain, as PMAIP1 does: Q11Ter) | not rated |
| SNRPD1 | 119 | 0 | 0 | 0 | - | NEVER MEASURED - no replicated MISSENSE change exists in this screen (a gene may still carry a replicated stop-gain, as PMAIP1 does: Q11Ter) | not rated |

