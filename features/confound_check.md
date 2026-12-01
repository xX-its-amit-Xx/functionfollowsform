# Protein length is a confound. Control for it before believing a per-gene comparison.

Two streams published a spurious anti-correlation today and both had the same cause.
**Protein length drives at least four per-gene properties at once:**

- **AlphaFold confidence DOWN** — a long protein has more disordered stretches, and disorder is
  exactly what the model reports low confidence on.
- **targetable residues UP** — more protein means more guides and more measured changes.
- therefore **replicated changes UP**, which decides whether a gene's label reliability can be
  *established* at all (a different thing from whether it is high).
- **ClinVar richness UP** — a longer gene accumulates more catalogued variants.

So length manufactures apparent trade-offs between structure quality, label reliability and
disease annotation that are not trade-offs at all: one common cause, several apparent inversions.
This stream read it as "the quality axes are anti-correlated" (D-310, withdrawn); the cases
stream read −0.881 between ClinVar richness and structural confidence as a real inversion (their
D-203, withdrawn — it fell to −0.594 and non-significance once length was controlled).

## What a partial correlation does

To ask whether x and y are related *beyond* what length explains, remove from each the part length
predicts — regress x on length and keep the residual, same for y — and correlate the residuals.
In one step:

```
r(x,y | L) = (r_xy − r_xL · r_yL) / sqrt((1 − r_xL²)(1 − r_yL²))
```

If a strong raw correlation collapses towards zero under that, length was the explanation.

All figures below: **47 genes**, one cell line (be3/HAP1), Spearman throughout since
none of these relationships should be assumed linear.

## How strongly length predicts each property

| property | Spearman vs length | t |
|---|---|---|
| confident structure fraction | -0.433 | -3.19 |
| functional annotation fraction | +0.109 | 0.73 |
| number of measured changes | +0.920 | 15.561 |
| replicated changes available | +0.854 | 10.885 |
| reliability (best-powered line) | +0.228 | 1.556 |
| biological partners known | -0.003 | -0.021 |

## Per-gene comparisons, raw and controlled

| comparison | raw | x vs length | y vs length | **partial** | t raw | t partial | verdict |
|---|---|---|---|---|---|---|---|
| confident structure fraction x reliability (best-powered line) | -0.132 | -0.433 | +0.228 | **-0.038** | -0.886 | -0.253 | length explains it |
| confident structure fraction x replicated changes available | -0.561 | -0.433 | +0.854 | **-0.407** | -4.498 | -2.96 | survives controlling for length |
| confident structure fraction x functional annotation fraction | +0.216 | -0.433 | +0.109 | **+0.294** | 1.465 | 2.037 | survives controlling for length |
| biological partners known x reliability (best-powered line) | -0.226 | -0.003 | +0.228 | **-0.231** | -1.536 | -1.574 | survives controlling for length |
| biological partners known x confident structure fraction | +0.204 | -0.003 | -0.433 | **+0.224** | 1.379 | 1.527 | survives controlling for length |
| interface fraction of measured positions x confident structure fraction | +0.462 | -0.388 | -0.433 | **+0.354** | 3.454 | 2.51 | survives controlling for length |
| replicated changes available x reliability (best-powered line) | +0.204 | +0.854 | +0.228 | **+0.018** | 1.384 | 0.121 | length explains it |

## How to use this

`residue_features.csv` now carries `protein_length` and `n_distinct_changes_in_gene` on every
row, so any per-gene comparison can be controlled without recomputing anything. Import `partial`
from this module and pass the two per-gene columns plus length. **A per-gene claim in this
project should not be reported without it.**

