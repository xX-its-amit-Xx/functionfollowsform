# Per-gene reliability, with intervals and on the correct sample size

**This supersedes the per-gene table in `ceiling_by_gene.md` (D-308).**

## The error, which I shared with ffff-cases

I collected one replicate pair per (change, editor, cell line). A change measured by two guides
across six editor-and-line combinations therefore contributed **six** pairs built from the **same
two sgRNAs**. Two consequences, the second worse than the first:

1. Sample size inflated about six-fold, so every per-gene interval I implied was ~2.4x too narrow.
2. Pooling lines let **between-cell-line variance** inflate the correlation. If a gene is lethal in
   HAP1 and tolerated in MELJUSO, both guides report that faithfully - so they agree, and the
   agreement is real biology, not measurement precision. Reliability must measure how well a guide
   reproduces *itself*, which only a within-line comparison does.

Corrected: the independent unit is one distinct change within one gene and one cell line. The
**median gene has 13 such changes**, not hundreds.

## Why intervals change the decision rather than decorating it

D-308 excluded CD81, PEX10, STEAP3 and TNFSF10 because their point estimates fell below a 0.2
floor. With honest intervals those estimates cannot carry an exclusion - several span almost the
whole possible range. **Excluding a gene on a point estimate of 0.198 whose interval reaches +0.8
is a decision made on noise**, and noise baked into a design rule is worse than noise in a
reported statistic, because the rule propagates silently into everything scored afterwards.

**The criterion must be asymmetric** (ffff-cases's formulation, adopted): INCLUDE a gene whose
interval lies confidently above the floor; do **not** EXCLUDE a gene whose point estimate merely
falls below it. *Not demonstrably reliable* and *demonstrably unreliable* are different claims,
and only the first is supported by data this thin.

## Result

- Genes rated: **44**
- **Confidently above the floor, safe to INCLUDE: 13** — ARNT, CD33, ERBB2, FOXA2, HNRNPU, MCL1, MED12, NF2, NFE2L2, PAX8, PIK3CA, RNH1, SOX10
- **Confidently below the floor: 0** — NONE
- Undetermined, which is *not* a failure: **16** — BAX, BRCA1, BRCA2, EEF2, FBXO42, ICAM1, KPNB1, NF1, PELP1, PEX10, PEX6, SF3B1, SLC25A28, STEAP3, TFRC, YAP1

## What survives from D-308: the COUNT gate

A count is decidable where a correlation is not. A gene with too few fatal calls among replicate
pairs cannot support a binary task, and no interval is needed to say so - the fatal calls either
exist or they do not. Rechecked here on **uninflated per-line counts** (gate: at least
5 fatal replicate pairs in at least one cell line).

**Genes failing the count gate, so unable to support task 1: 31** — ARNT, BAK1, BAX, BCL2L1, BCL2L2, CD33, CD81, CUL3, ELOF1, FAS, FBXO42, FOXA2, HPRT1, HRAS, ICAM1, MCL1, NF1, NF2, NRAS, NUDT5, PAX8, PEX10, PMAIP1, POLR1C, PSMA6, RNH1, SLC25A28, SOX10, STEAP3, TNFSF10, YAP1

## Per gene

| gene | distinct changes | old inflated count | median per-line r | best-powered r | 95% interval | verdict | max fatal pairs | task 1? |
|---|---|---|---|---|---|---|---|---|
| FAS | 4 | 24 | 0.9686 | 0.993 | - | too few changes to rate | 1 | **no** |
| BCL2L2 | 7 | 42 | 0.8848 | 0.9605 | [+0.75, +0.99] | too few changes to rate | 1 | **no** |
| CUL3 | 5 | 30 | 0.8634 | 0.9135 | [+0.16, +0.99] | too few changes to rate | 1 | **no** |
| POLR1C | 7 | 42 | 0.8996 | 0.8983 | [+0.45, +0.98] | too few changes to rate | 1 | **no** |
| NF2 | 10 | 60 | 0.5537 | 0.8317 | [+0.42, +0.96] | confidently above floor | 2 | **no** |
| CD33 | 13 | 78 | 0.7253 | 0.7864 | [+0.42, +0.93] | confidently above floor | 3 | **no** |
| SOX10 | 20 | 120 | 0.5261 | 0.7634 | [+0.48, +0.90] | confidently above floor | 2 | **no** |
| ARNT | 23 | 138 | 0.7613 | 0.7613 | [+0.51, +0.89] | confidently above floor | 3 | **no** |
| PAX8 | 16 | 96 | 0.6241 | 0.759 | [+0.42, +0.91] | confidently above floor | 1 | **no** |
| HNRNPU | 13 | 78 | 0.7453 | 0.7582 | [+0.36, +0.92] | confidently above floor | 6 | yes |
| NFE2L2 | 14 | 84 | 0.8416 | 0.7485 | [+0.36, +0.92] | confidently above floor | 5 | yes |
| NUDT5 | 4 | 24 | 0.568 | 0.7241 | - | too few changes to rate | 2 | **no** |
| MCL1 | 15 | 90 | 0.8267 | 0.7204 | [+0.33, +0.90] | confidently above floor | 1 | **no** |
| RNH1 | 12 | 72 | 0.7016 | 0.7201 | [+0.25, +0.92] | confidently above floor | 1 | **no** |
| ELOF1 | 3 | 18 | 0.9033 | 0.701 | - | too few changes to rate | 1 | **no** |
| PIK3CA | 15 | 90 | 0.6709 | 0.6698 | [+0.24, +0.88] | confidently above floor | 6 | yes |
| KPNB1 | 14 | 84 | 0.6942 | 0.655 | [+0.19, +0.88] | undetermined | 7 | yes |
| BCL2L1 | 7 | 42 | 0.8291 | 0.6255 | [-0.24, +0.94] | too few changes to rate | 2 | **no** |
| SLC25A28 | 13 | 78 | 0.5172 | 0.6105 | [+0.09, +0.87] | undetermined | 2 | **no** |
| FOXA2 | 22 | 132 | 0.4631 | 0.584 | [+0.22, +0.81] | confidently above floor | 1 | **no** |
| MED12 | 52 | 312 | 0.6404 | 0.5709 | [+0.35, +0.73] | confidently above floor | 10 | yes |
| ERBB2 | 58 | 348 | 0.5479 | 0.5701 | [+0.37, +0.72] | confidently above floor | 5 | yes |
| BAX | 9 | 54 | 0.5296 | 0.5543 | [-0.17, +0.89] | undetermined | 1 | **no** |
| PEX10 | 9 | 54 | 0.1195 | 0.5264 | [-0.21, +0.88] | undetermined | 0 | **no** |
| TFRC | 10 | 60 | 0.7225 | 0.5176 | [-0.17, +0.87] | undetermined | 5 | yes |
| EEF2 | 30 | 180 | 0.4909 | 0.4799 | [+0.14, +0.72] | undetermined | 9 | yes |
| BRCA2 | 23 | 138 | 0.4807 | 0.4728 | [+0.08, +0.74] | undetermined | 10 | yes |
| ICAM1 | 28 | 168 | 0.389 | 0.4411 | [+0.08, +0.70] | undetermined | 4 | **no** |
| NF1 | 26 | 156 | 0.4085 | 0.4077 | [+0.02, +0.69] | undetermined | 4 | **no** |
| TNFSF10 | 5 | 30 | 0.0997 | 0.3901 | [-0.75, +0.95] | too few changes to rate | 0 | **no** |
| PEX6 | 48 | 288 | 0.4986 | 0.3655 | [+0.09, +0.59] | undetermined | 5 | yes |
| BRCA1 | 27 | 162 | 0.5494 | 0.3353 | [-0.05, +0.63] | undetermined | 12 | yes |
| SF3B1 | 17 | 102 | 0.4102 | 0.3173 | [-0.19, +0.69] | undetermined | 10 | yes |
| FBXO42 | 22 | 132 | 0.6019 | 0.3031 | [-0.14, +0.64] | undetermined | 3 | **no** |
| STEAP3 | 16 | 96 | 0.223 | 0.2801 | [-0.25, +0.68] | undetermined | 0 | **no** |
| HRAS | 3 | 18 | -0.2421 | 0.2741 | - | too few changes to rate | 0 | **no** |
| PELP1 | 57 | 342 | 0.4172 | 0.2617 | [+0.00, +0.49] | undetermined | 6 | yes |
| YAP1 | 25 | 150 | 0.258 | 0.1642 | [-0.25, +0.53] | undetermined | 2 | **no** |
| CD81 | 5 | 30 | 0.2036 | -0.0042 | [-0.88, +0.88] | too few changes to rate | 0 | **no** |
| BAK1 | 2 | 12 | None | None | - | too few changes to rate | 0 | **no** |
| HPRT1 | 1 | 6 | None | None | - | too few changes to rate | 0 | **no** |
| NRAS | 1 | 6 | None | None | - | too few changes to rate | 0 | **no** |
| PMAIP1 | 1 | 6 | None | None | - | too few changes to rate | 0 | **no** |
| PSMA6 | 1 | 6 | None | None | - | too few changes to rate | 1 | **no** |

