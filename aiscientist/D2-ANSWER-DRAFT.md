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

---

## ADDED 2026-12-02 (tick 71): the advisory's actual question, answered with measurement

D2 raises a flag AND a scientific advisory. The advisory asks something sharper than the flag:

> **"A short program that runs the experiments sensibly scores no better than a guess. What other
> evidence shows that your experiments teach something?"**

That is the right question, and "the task is hard" is not an answer to it. A box earns its keep only if
**buying an experiment tells the agent something it did not already know.** Here is that tested
directly, on the validation genes only, from this box's own `private/lfc.csv` through
`continuous_target.universe()`.

**The test.** For each measured change, predict it from *other* changes an agent could have bought
nearby - never from itself - and see whether that prediction tracks the truth. Then compare against
predicting from the whole gene's mean, which is what an agent knows for free once it knows which gene
it is looking at.

**Matched on the same 148 changes**, so the windows are comparable (the first run was not: the
3-residue window had 148 changes and the 75-residue window 346, and comparing those directly is the
error this project has now made and caught five times):

| what the agent could buy | Spearman | 95% interval |
|---|---|---|
| mean of other changes within 3 residues | +0.1067 | [-0.069, +0.259] |
| mean of other changes within 10 residues | +0.1826 | [+0.046, +0.322] |
| **mean of other changes within 25 residues** | **+0.1995** | **[+0.052, +0.346]** |
| mean of other changes within 75 residues | +0.1791 | [+0.010, +0.339] |
| mean of the whole gene, no locality | -0.1149 | [-0.274, +0.021] |

**THE EXPERIMENTS TEACH SOMETHING, AND IT IS LOCAL.** Buying near an unmeasured residue predicts it at
about +0.20, with an interval clear of zero. Knowing only which gene you are in predicts nothing: that
row's interval includes zero.

**AND THE SIGNAL IS NOT A GUIDE ARTIFACT, which is the obvious objection.** A base-editing guide
changes more than one residue in 37.3 per cent of cases, so two changes a few residues apart can share
a guide and therefore share a measurement. If that were the whole story the correlation would be
STRONGEST at the smallest window and vanish beyond a guide's reach of roughly six or seven residues.
It is the opposite: **weakest at 3 residues, peaking at about 25.** Twenty-five residues is far wider
than any guide and about the span of one secondary-structure element or domain sub-region - which is
also why a structure-based skill works on this data at all.

**What this does not show.** It does not show the agent can reach the +0.337 bar on stage 1; nothing we
have tried does, and that is D2's point, which stands. It shows the experiments carry real local
information, so an agent that spends well is rewarded over one that spends blindly - which is what the
advisory asked for, and is a different claim from scoring well on 30 changes.

**One correction worth recording.** The first run of this test reported the whole-gene mean at -0.1933
with an interval excluding zero, which would have been a striking claim. It was an artifact of
comparing windows on different change sets; matching them dissolved it. A leave-one-out gene mean is
near-constant inside a gene, so its correlation against individual changes is decided by how three
group-level values happen to rank against 346 individual ones - a between-gene statistic wearing a
within-gene coat. EEF2 has the highest mean of the three (+0.4217) and a LOWER median than NF1
(+0.1569 against +0.1746), because its spread is the widest (SD 0.7901); that disagreement between
mean and median order is how the spurious negative arose.
