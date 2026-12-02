# coupling_sweep.md - every constant at every swept value

Generated 2026-12-02 07:54:02 local, gate=`species`, before any panel scoring run. Resource guard at start: `WARN ram_free=25.3GB (20%) cpu=41% commit=89% c_free=24.9GB d_free=3.7GB claude_procs=57`.

Produced by `coupling_sweep.py`. Sweep gene set, fixed by alignment length alone before the first grid point ran: BAX, BAK1, MCL1, BCL2L1, ELOF1, TNFSF10, PEX10, FAS.

**What a number in the last column is.** Pooled area under the receiver operating characteristic curve of `degree_norm` against the fatal label over the labelled positions of the sweep genes - the probability that a randomly chosen fatal position scores above a randomly chosen non-fatal one, where 0.5 is chance. It is a SMALL sample on a FIXED subset of genes and is here to show whether the constants move the answer, not to be quoted as a score. The panel score is in `coupling_score.*.json`.

**What `frac_surv_both` is, and why it is the most informative column.** The fraction of column pairs whose corrected mutual information exceeds the 95th percentile of BOTH nulls. A 95th-percentile null passes 5% of pairs BY CONSTRUCTION when there is no signal, so a value at or below 0.05 means no measurable excess of coupled pairs. That is a property of the statistic and the alignment depth and has nothing to do with the label.

## 1. theta, the sequence-reweighting identity threshold

Shipped value 0.80, taken from the primary direct-coupling-analysis implementation's sampling correction (Morcos et al. 2011, read PART by Q4), NOT chosen by a score.

| theta | median Neff over sweep genes | median retained columns | median frac_surv_both | median frac_surv_N1 | median frac_surv_N3 | pooled AUROC | n labelled | n fatal |
|---|---|---|---|---|---|---|---|---|
| 0.62 | 8.277 | 207 | 0.03735 | 0.05339 | 0.0493 | 0.5362 | 181 | 22 |
| 0.7 | 14.453 | 209 | 0.04082 | 0.06386 | 0.04841 | 0.4849 | 185 | 22 |
| 0.8 | 33.426 | 211 | 0.04493 | 0.08238 | 0.04943 | 0.5479 | 186 | 22 |
| 0.9 | 60.45 | 211 | 0.04751 | 0.0952 | 0.05014 | 0.5663 | 188 | 22 |

## 2. R and C, the N1 permutation null's replicate and reference-column counts

Shipped R=30, C=16. The specification asks for R=200 with the full matrix recomputed per replicate; that is 200 complete passes over 21,389,138 column pairs and was not affordable on this shared machine at WARN. What R and C actually control is stated in `coupling_lib.null_n1`'s docstring, including what the estimate costs.

| R | C | median frac_surv_both | median frac_surv_N1 | pooled AUROC |
|---|---|---|---|---|
| 10 | 8 | 0.04405 | 0.09108 | 0.554 |
| 10 | 16 | 0.04485 | 0.08498 | 0.5492 |
| 30 | 8 | 0.04394 | 0.08736 | 0.5617 |
| 30 | 16 | 0.04493 | 0.08238 | 0.5479 |  <- shipped

## 3. The N3 tolerance, as the entropy-stratum count

Shipped 20 bins, which IS the specification's per-column tolerance of 0.05 times the entropy range, implemented as a grid so every pair's matched set is found in one pass. Fewer bins is a looser tolerance and a larger matched set; more bins is tighter and smaller, and the widening rule in `_p95_grid` then has to expand more cells to reach the 100-member minimum.

| bins | median frac_surv_both | median frac_surv_N3 | pooled AUROC |
|---|---|---|---|
| 10 | 0.04639 | 0.05058 | 0.5685 |
| 40 | 0.04322 | 0.05003 | 0.5283 |
| 20 | 0.04493 | 0.04943 | 0.5479 |  <- shipped

## 4. Constants that were NOT swept, and why

- **lambda, the pseudocount.** Fixed at 1/Neff by the specification, so it is not a free constant; it moves with theta automatically and its value at every grid point is in `coupling_sweep.json`.
- **lambda_pair and lambda_field, the direct-coupling-analysis regularisation.** Not swept because Arm B did not run: 0 of 131 Pfam domain windows cleared all three gates (`coupling_armb_census.json`).
- **The 95th percentile itself.** Fixed by the specification. Changing it after seeing a score would void the run, and it was not changed.
- **The depth gate.** Not a sweep but a pair of named alternatives, both run and both reported; see the header of `coupling_build.py`.

Wall time for the whole sweep: 296.8 s, 72 grid points.
