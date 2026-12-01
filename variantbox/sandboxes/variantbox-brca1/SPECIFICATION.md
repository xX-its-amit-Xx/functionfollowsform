# Specification: VariantBox BRCA1
Authors: Patrick Prochazka

## 1. What should the agent discover?
Question: Which measurements should an agent purchase to best reconstruct the measured-domain BRCA1 missense-SNV landscape, preserving exact DNA identities, under a limited laboratory budget?
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: recorded saturation genome editing in human HAP1 cells; a common frozen sequence model is used to compare acquisition decisions.
Oracle (where the feedback comes from): recorded measurements
The hidden system is: a real physical system (default)
The agent is told it is: the real thing, with real names
Hidden information
- The agent knows from the start: variant identities, reference sequence, assay descriptions, availability and the frozen predictor.
- It learns only by experiment: a purchased variant's available assay scores and deposited replicates, when present.
- It is never shown: unpurchased measurements, private evaluation feedback during the run, or other runs' observations.
- Where else this exists: published; source provenance is kept private during a run. Pretraining memorization cannot be ruled out.
What a well-read agent could guess with no experiments: sequence-based biological priors. A zero-credit reference is measured; it does not prove absence of memorization.

## 3. What experiments can it run?
One experiment: register an exact variant and numerical expectations, purchase its available results, then record an interpretation. Free model previews and agent-supplied hypothetical-outcome calculations use only purchased reports.
Example (invented numbers; only the form matters): | preview one listed variant | predicted score 0.314159, uncertainty 0.271828; not a measurement |
Results before the final answer: yes, after each experiment (default)
Budget: 500

## 4. What should it submit?
Final submission: finalize the shared engine's predictions for every listed target and provide an interpretation read by reviewers. The evaluator reconstructs the locked predictor from the purchase history, so the agent cannot replace it with another predictor.

## 5. How will we evaluate success?
Held-out cases: none. Evaluation uses every measured variant not purchased in this run; no permanently unbuyable set. Coverage gaps are excluded from accuracy scoring.
Evaluation: main result is macro Spearman over assay scores on measured unpurchased variants, higher is better. Report assay errors and reduced/increased average precision, zero-credit predictions on the same targets, and checkpoints.
Shortcuts: purchased variants never contribute scored rows. No external result lookup or cross-run observations are allowed. Changing which variants remain changes the evaluation population and is reported as a limitation.

## 6. How do we know the sandbox works?
Why the experiments are informative: only purchased measurements update the common predictor. How much experiment selection improves remaining predictions is an empirical question; no particular acquisition strategy is prescribed.

This specification translates the previously accepted VariantBox design. Its final review sheet awaits the scientist's confirmation; it does not claim an independent clinical interpretation.
