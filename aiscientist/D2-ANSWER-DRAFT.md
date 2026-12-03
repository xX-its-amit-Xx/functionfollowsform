# Drafted answer to check D2 - needs Amit's confirmation before it is recorded

D2 is routed to the **scientist**, not the assistant, so BroadBox will not take my note for it. This is
a draft for Amit to confirm or change. It has NOT been put into `sandbox.json`.

## What D2 says

> The reference strategy `plays.chain_scan` is not above uninformed answers on `mean_missense_mcc`.
> It scores no value; the 95th percentile of the random answers is 0.337 and the floor is 0.000.

## Why this is true, and why it is the box's central finding rather than a defect

**The bar is 0.337, and it is that high for a reason we measured.** Task 1 is scored on **30 changes**.
With that few, a coin flip alone reaches Matthews correlation +0.3801 at the 97.5th percentile and
-0.3894 at the 2.5th (`harness/task_baselines.py`, 20,000 draws). So anything below about +0.38 on this
task is **inside the range a guesser reaches by luck**. A reference strategy that scores +0.30 has not
demonstrated knowledge; it has demonstrated that 30 is a small number.

**Matthews correlation** (MCC) is one number summarising a yes/no prediction against a yes/no truth: +1
is perfect, 0 is chance, -1 is perfectly backwards. It is used here instead of plain accuracy because
only about one change in eight is fatal, so a model that answers "survives" every time would score 87
per cent accurate and be useless.

**And the honest reading is that this is the result, not a problem with the reference.** The box asks
whether an agent can predict which single amino-acid change kills a human cell. Our own best skill
reaches Spearman +0.3114 on the validation genes and +0.1125 on the graded ones, with the second
interval spanning zero. A free public tool, VEP PolyPhen, reaches +0.0885, and its sibling SIFT reaches
-0.0043 - **chance**. Nothing we or anyone else has tried on this data is far from the floor. A
reference strategy that cleared 0.337 would be the surprising result.

## What we are NOT saying

That the task is impossible, or that the box cannot separate agents. It separates them on **budget
behaviour** and on **whether they discovered or retrieved** - 13 of 14 web-variant agents fetched the
published answer key rather than predicting anything, which is why the web is now off by default. Stage
1's 30-change scoring set is the part that cannot distinguish skill from luck, and that is a fact about
the screen's coverage of held-out genes rather than about the strategy.

## The options, for Amit to choose between

1. **Record it as intended** (my recommendation). The flag is accurate, the reason is measured, and the
   finding belongs in the review rather than being tuned away. Suggested note below.
2. **Widen the stage-1 scoring set** so the chance band narrows. This needs more held-out changes than
   the three validation genes currently supply, and it changes the box the day before review.
3. **Replace `chain_scan`** with a stronger reference. We do not have one that clears 0.337, so this
   would mean reporting a reference we had chosen for its score - the opposite of what this box is for.

## The note, if Amit confirms option 1

```json
{"test": "D2", "variant": null,
 "note": "INTENDED, and it is the finding rather than a defect. Task 1 is scored on 30 changes, and over 20,000 draws a coin flip alone reaches Matthews correlation +0.3801 at the 97.5th percentile (harness/task_baselines.py). So the 0.337 bar BroadBox computes is the bar a guesser clears by luck, not a bar that measures knowledge. Nothing tried on this data is far from the floor: our best skill reaches Spearman +0.3114 on the validation genes and +0.1125 on the graded ones with that interval spanning zero, VEP PolyPhen reaches +0.0885, and VEP SIFT reaches -0.0043, which is chance. A reference strategy that cleared 0.337 would be the surprising result. The box separates agents on budget behaviour and on whether they discovered or retrieved - 13 of 14 web-variant agents fetched the published answer key - and stage 1's 30-change scoring set is a fact about how little held-out data the screen leaves, not about the strategy. Replacing chain_scan with something that scored better would mean choosing a reference for its score, which is what this sandbox exists to detect."}
```
