# Five tracks, and what each must deliver

Amit, 2026-12-02. Tracks 1-3 are specified in HIERARCHY.md and running. This file adds 4 and 5.

| # | track | owns | status |
|---|---|---|---|
| 1 | First principles | physics and chemistry of a substitution, no data | running |
| 2 | Evolutionary | sequence and structure to function | running |
| 3 | Network and death | orthogonal data, interactomes, routes to apoptosis | running |
| 4 | **Oracles and foundation models** | every external model we could call, benchmarked | queued |
| 5 | **Validation and box improvement** | vetting the box, expanding the menu, monitoring | partly running (assay-menu workflow) |

---

## Track 4 — Oracles and foundation models

**The question.** Of every model that could score a variant, a sequence, a structure or a cell state:
which can we actually call, under what licence, and does any of them beat the bar we already have?

**The bar, so nobody wastes a week beating nothing.** Our physics baseline reaches mean missense MCC
**+0.091**, which is **20% of the +0.441 pooled ceiling** (D-030). And a collaborator has ALREADY
tested the obvious move - an ESM-2 150M log-likelihood-ratio feature - and it **lost**: −0.055 on a
hillclimb and −0.016 on a grid, because it overfits two training proteins and loses on the third
(D-053). So "add a protein language model score as a feature" is a known failure here. A model earns
its place only by beating that, measured on the **validation** box, never the test box.

**Models to survey exhaustively.** Amit named Evo 2, Marin (1B DNA), the Perturb-seq model family,
CellGemma, AlphaGenome, and Ensembl's own variant effect predictor. Cover at least:

- **DNA / genome foundation models**: Evo 2, Evo 1, AlphaGenome, Enformer, Borzoi, Nucleotide
  Transformer, HyenaDNA, Caduceus, Marin.
- **Protein language models**: ESM-2, ESM-3, ESM-1b, ProtTrans, ProGen, and the inverse-folding
  models (ESM-IF, ProteinMPNN) which score a sequence *given* a structure and so answer a different
  question from a plain language model.
- **Variant effect predictors**: Ensembl VEP and its plugins, AlphaMissense, EVE, popEVE, PrimateAI-3D,
  CADD, REVEL, MetaRNN, gMVP, and the splice models SpliceAI and Pangolin.
- **Stability predictors**, which matter most to us because destabilisation dominates our measurable
  mechanism space at 2.29x against an interface's 1.15x: ThermoMPNN, FoldX, Rosetta ddG, DDGun,
  Stability Oracle, and anything benchmarked on the megascale stability dataset.
- **Structure**: AlphaFold 2 and 3, Boltz, ESMFold, and complex prediction, since an interface
  mechanism needs a *complex*, not a monomer - our monomer burial feature is blind to interfaces by
  construction.
- **Single-cell and perturbation models**: CellGemma, scGPT, Geneformer, scFoundation, GEARS, STATE,
  and anything trained on Perturb-seq that predicts a transcriptional response to a perturbation.
  These are the only models that could predict a *death route* rather than a fitness number.

**For each model, answer these and nothing else matters until they are answered:**
1. **Can it run here?** Locally, on the Explorer cluster, or only as a hosted API? What hardware?
   Saying honestly "needs a GPU we do not have" is a result; a stub that pretends is not.
2. **Licence.** Commercial restrictions, redistribution, and whether its weights are open at all.
3. **What was it trained on?** This decides whether it can be validated at all. A predictor trained
   on ClinVar cannot be scored against ClinVar; one trained on deep mutational scanning data cannot be
   scored against the same scans. Name the training set or mark it unknown.
4. **What does it take and return?** A variant, a sequence, a structure, a cell state? Our changes are
   keyed (gene, protein position, substituted amino acid) - say what mapping is needed, and note that
   BRCA1 follows isoform P38398-7, not the canonical sequence.
5. **Could it be an ORACLE rather than a feature?** BroadBox supports a `damp` oracle: a model trained
   on experimental data standing in for the lab. A model that predicts a readout we do not have - a
   stability change, a binding change, a transcriptional response - is worth far more as a purchasable
   experiment than as one more number in a rule.

**Deliverables.** `aiscientist/track4-oracles/CATALOGUE.md` with a row per model answering 1-5; two or
three adapters in `aiscientist/skills/` for the models that actually run; and a benchmark of each
against the validation box, reported with its measure and against the pooled ceiling.

**Reinforcement learning on the Explorer cluster** is a stretch goal, and it is gated on a real
reward signal. We do not have one yet: our labels are contaminated by editing failure at roughly a
third (D-045), and the binary label is entangled with guide count (D-051). Training against a reward
we know to be partly artefact would bake the artefact in. So track 4 must first say what a trustworthy
reward would be. Cluster rules: Explorer jobs are charged to a lab account, so `explorer-status` first
and the fair-use limits in the machine-env skill apply.

---

## Track 5 — Validation and box improvement

**The question.** Is the box measuring what we think, and what would make it measure more?

This track vets the box *independently of* the AI-scientist design, so it cannot be captured by the
thing it is judging. Its work so far: the clean-room test that found the submitted box had no build
recipe (D-052), and the assay-menu expansion now running.

**Standing jobs.**
1. **Keep the validation box honest.** `ffff-val` has targets disjoint from the test box; assert it
   mechanically. Every skill is tuned here and the test box is touched once (HIERARCHY.md).
2. **Expand the experiment menu** so the budget is a real decision: multiple assays, multiple cell
   lines, multiple conditions, and for every mechanism an agent can propose, a follow-up assay that
   verifies or refutes it.
3. **Monitor every run.** Each agent trial's notebook, its spending pattern and its score go to
   `runs/` and the dashboard, so how an agent changed its mind is visible, not just what it scored.
4. **Attack the box.** Every scored quantity gets asked: what is the cheapest way to score well
   without doing the science? That question has already found three shortcuts - gene reputation
   (D-013), the stop-gain detector (D-023) and the guide count (D-051).

---

## Dashboard, for two audiences at once

Every track's results land on the dashboard in two registers, because the people reading it differ:
- **The glance**: per track, one line on what it is for, what it has delivered, and its best measured
  number against the ceiling. Readable by someone who has never seen the project.
- **The deep read**: the agent's own notebook, its spending decisions in order, every source with how
  it was read, and the retraction history - because nine confident conclusions were withdrawn here and
  hiding that would misrepresent how the work actually went.
