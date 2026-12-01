# A categorical zero only excludes if there were enough measurements to see a non-zero

ffff-cases's refinement (their D-212) improves on both our gates: **only a categorical zero of
fatal replicate pairs can exclude a gene**, because no setting of an arbitrary constant rescues a
zero, whereas a count of 1-3 is at the mercy of whatever threshold someone picked. That survives
the two-senses-of-decidable test where our gates did not.

**But a zero needs power too, and that is quantifiable.** Zero fatal pairs arises two ways:

- **many** replicate pairs, none fatal → genuine evidence of no lethality signal;
- **two or three** pairs, none fatal → evidence of nothing, since with a per-pair fatal rate of
  **17.3%** you would see zero by chance most of the time.

Those are *measured, no signal* and *not measured*. Only the first excludes. With n pairs and
per-pair fatal probability p the chance of seeing zero is (1−p)ⁿ, so every zero carries a p-value:

**A zero needs n ≥ 16 replicate pairs to be significant at 0.05.**

## And the aggregation matters — I got this wrong first

Taking each gene's best-*sampled* line (most pairs) is wrong for a lethality question. A gene can
be essential in one cell line and tolerated in another (D-016), so the line with the most
measurements is not where lethality would show. **MED12 has 52 pairs and only 3 fatal in its
best-sampled line, but 10 fatal in another.** The correct rule: a gene can support task 1 if **any**
line shows fatal pairs, and is excludable only if **every** line shows zero and at least one is
adequately sampled.

## Result

- **Task-1-capable in at least one line: 37** — ARNT, BAX, BCL2L1, BCL2L2, BRCA1, BRCA2, CD33, CUL3, EEF2, ELOF1, ERBB2, FAS, FBXO42, FOXA2, HNRNPU, ICAM1, KPNB1, MCL1, MED12, NF1, NF2, NFE2L2, NUDT5, PAX8, PELP1, PEX6, PIK3CA, POLR1C, PSMA6, RNH1, SF3B1, SLC25A28, SOX10, STEAP3, TFRC, TNFSF10, YAP1
- **Defensibly excludable: 0** — NONE
- **Undetermined: 7** — BAK1, CD81, HPRT1, HRAS, NRAS, PEX10, PMAIP1

## Genes with zero fatal pairs in every line

| gene | max pairs in any line | P(zero \| n, p) | verdict |
|---|---|---|---|
| PEX10 | 9 | 0.181 | undetermined - not measured enough for a zero to mean anything |
| CD81 | 5 | 0.3868 | undetermined - not measured enough for a zero to mean anything |
| HRAS | 3 | 0.5656 | undetermined - not measured enough for a zero to mean anything |
| BAK1 | 2 | 0.6839 | undetermined - not measured enough for a zero to mean anything |
| HPRT1 | 1 | 0.827 | undetermined - not measured enough for a zero to mean anything |
| NRAS | 1 | 0.827 | undetermined - not measured enough for a zero to mean anything |
| PMAIP1 | 1 | 0.827 | undetermined - not measured enough for a zero to mean anything |

