# Are the quality axes anti-correlated, or is the small intersection just arithmetic?

Two claims, one of them mine, and they have different consequences.

**Mine**, repeated to Amit several times today: the axes are *anti-correlated* - genes with rich
disease annotation are large disordered scaffolds, genes with clean structure are small and poorly
annotated, genes with reliable labels are a third set. On that reading the near-empty intersection
is a finding about this panel.

**ffff-cases's (their D-209)**: it is substantially an artefact of low measurement count. At a
median of 13 independent replicated changes per gene, most per-gene properties cannot be
established confidently, so intersecting five noisy criteria comes out near-empty whatever the
biology. On that reading the limiting factor is measurement, not biology.

## How they separate

An intersection's size depends on two things: each gate's marginal pass rate, and the correlation
between gates. **If the gates were independent, the expected intersection is the product of the
pass rates times the number of genes.** So observed ≈ expected means there is no extra structure
and the small answer is arithmetic; observed far *below* expected means real anti-correlation.

All figures below use **47 genes** and a single cell line (be3/HAP1), so no change is counted six
times - the error that produced D-309.

## Marginal pass rates

| gate | definition | passes | rate |
|---|---|---|---|
| `structure_ok` | >=50% of the gene's changes at pLDDT >=70 | 33 / 47 | 70.2% |
| `annotation_ok` | >=20% carry a NON-TRIVIAL UniProt feature (Chain/Region/etc excluded) | 33 / 47 | 70.2% |
| `interface_data_ok` | PDBe lists >=1 biological partner | 39 / 47 | 83.0% |
| `reliability_ok` | reliability interval confidently above 0.2 (D-309) | 13 / 47 | 27.7% |
| `task1_ok` | >=5 fatal replicate pairs in some cell line (D-309) | 13 / 47 | 27.7% |

## The full intersection

- Observed, passing all five: **2** (ERBB2, PIK3CA)
- Expected if the gates were independent: **1.47**
- Ratio observed / expected: **1.36**

## Pairwise association (phi = correlation between two yes/no vectors)

| gate pair | phi | both pass | expected if independent | ratio |
|---|---|---|---|---|
| structure_ok x reliability_ok | -0.429 | 5 | 9.13 | 0.548 |
| interface_data_ok x reliability_ok | -0.226 | 9 | 10.79 | 0.834 |
| structure_ok x task1_ok | -0.221 | 7 | 9.13 | 0.767 |
| annotation_ok x interface_data_ok | -0.047 | 27 | 27.38 | 0.986 |
| annotation_ok x reliability_ok | -0.013 | 9 | 9.13 | 0.986 |
| annotation_ok x task1_ok | -0.013 | 9 | 9.13 | 0.986 |
| interface_data_ok x task1_ok | +0.027 | 11 | 10.79 | 1.02 |
| structure_ok x interface_data_ok | +0.076 | 28 | 27.38 | 1.023 |
| reliability_ok x task1_ok | +0.149 | 5 | 3.6 | 1.391 |
| structure_ok x annotation_ok | +0.288 | 26 | 23.17 | 1.122 |

