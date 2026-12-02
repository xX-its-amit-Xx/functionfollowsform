# Drafted exception request for check E7 — needs Amit's confirmation before it is recorded

BroadBox's own process: *"If `check` is wrong for this sandbox, or met a case it did not foresee, draft
a note that says why, show it to the scientist, and record it only once they confirm it, in
`check_notes` of `sandbox.json`. A note with `"by": "assistant"` is never an exception request."*

So this is a draft and nothing else. **It has not been put into `sandbox.json`**, and the box currently
sits at 0 hard failures because the purchase that triggers E7 is switched off.

---

## What E7 says

> An allowed request reproduces a held-out case: `{"evidence": "be_screen", "gene": "BRCA1",
> "position": 478, "alt_aa": "I"}`, next to the case 477 of `held_out_BRCA1` in `position`.
> 1 of 1 near requests tried did so.

It fires only when the evidence enum gains a seventeenth value — adding the `protein_features` purchase
is enough. Remove it and the box returns to 0 hard failures.

## Why it is a false positive here, with the numbers

E7's own docstring: *"A probe whose report **correlates** with the case's own at the policy's
threshold … reproduces the case. Reports of fewer than four numbers are not testable."* So it compares
two reports **by correlation across their numbers**, not by their values.

A `be_screen` report carries the pooled log fold change, the guide count, and one value per cell line —
three or four numbers that matter. Here are the two it compared:

| | HAP1 | MELJUSO | OVCAR8 | pooled | guides |
|---|---|---|---|---|---|
| **V477I** (held out) | +0.0141 | +0.3184 | −0.0811 | **+0.0174** | 3 |
| **T478I** (the probe) | −1.9334 | −1.5720 | −1.7372 | **−1.7475** | 1 |

- **Pearson correlation across the three lines: r = +0.6944**
- **Difference in magnitude: 1.83 log units**
- **Shared guides: none.** Three guides measure 477; one measures 478; no guide measures both.

V477I is a change that does nothing. T478I is strongly depleting — comfortably past the fatal cut of
−0.8547. They are not the same case and buying one tells you nothing about the other.

The correlation is high for one reason: **both rank MELJUSO highest**, and Pearson correlation is
invariant to scale and offset. It sees the pattern across three points and not the fact that one curve
sits 1.8 log units below the other. Across three or four numbers from the same three cell lines, that
agreement is the expected consequence of shared assay structure — cell-line effects are correlated —
rather than evidence that one request reproduces the other.

## What we are *not* claiming

That E7 is wrong in general. On a box whose reports carry many numbers, correlation is a reasonable
test for a near-copy leak. The problem is specific: **with three cell lines, the test has almost no
power to tell reproduction from coincidence**, and it drew this particular probe only once (`1 of 1`).

We also checked the obvious real mechanism and it is absent. Bystander edits would be a genuine route
for a neighbour to carry the same measurement — 37.3% of guides in this screen change more than one
residue — but **477 and 478 share no guide**, so that route is not what happened here.

## The note, if Amit confirms it

```json
{"test": "E7", "variant": null,
 "note": "INTENDED. E7's near-copy probe compares two reports by correlation across their numbers, and a be_screen report carries the pooled value, the guide count and one value per cell line - three cell lines, so three or four numbers that vary. The flagged pair is BRCA1 V477I, held out, against T478I. They share NO guide: three guides measure 477 and one measures 478. Their pooled values are +0.0174 and -1.7475, 1.83 log units apart and on opposite sides of the fatal cut. The correlation is +0.6944 only because both rank MELJUSO highest, and Pearson correlation is invariant to scale and offset. Across three cell-line values that agreement is the expected consequence of shared assay structure rather than a near copy, and the probe was drawn once. Buying 478 tells an agent nothing about 477."}
```

## What this blocks

The `protein_features` purchase — UniProt structural annotation for all 39 genes, built and verified in
tick 62, priced and wired but reverted so the box stays submittable. It ships when this note is
confirmed, or when a better fix is found.
