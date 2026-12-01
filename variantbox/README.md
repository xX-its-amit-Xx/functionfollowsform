# VariantBox

A scientific sandbox for testing whether an AI agent can choose informative mutation measurements and reconstruct a protein's functional landscape under a limited experimental budget.

## Motivation

Measuring every possible mutation is expensive. An investigator usually has to choose which experiments to run, learn from the results, and decide what to measure next. VariantBox asks:

> How well can an agent predict a protein's remaining mutation effects when it chooses which variants to measure, with a budget of up to 500 purchases?

Near-complete experimental datasets make this question testable. We keep the recorded measurements private and expose them through a laboratory oracle. The agent buys individual variant results, updates its understanding, and predicts the rest of the landscape. A private evaluator can then compare those predictions against measurements the agent never purchased.

The scientific capability of interest is experimental design: forming hypotheses, anticipating what an observation could teach, and revising decisions as evidence arrives. The agent develops its own acquisition strategy. Researcher examples, expected winning patterns, and preferred mutation choices are not supplied as instructions or rewarded by the scorer.

This fits the [BroadBox sandbox framework](https://sandboxes.broadinstitute.org/build/): mutations are specimens, activity and abundance are assays, and a hidden oracle returns experimental reports. Replaying real measurements lets us run reproducible comparisons without conducting new wet-lab experiments for every agent episode.

## Data and why MRAS is included

Both proteins have recorded activity and abundance measurements from the same LABEL-seq MAPK study. After retaining single missense substitutions:

| Protein | Role | Variants measured in at least one endpoint | Retained measurements |
| --- | --- | ---: | ---: |
| KRAS | Target benchmark | 3,528 | 7,039 |
| MRAS | Development and calibration | 3,909 | 7,748 |

KRAS has 188 residues and 3,572 possible single missense substitutions. Predictions are required for all of them; accuracy can only be assessed where a laboratory measurement exists.

MRAS provides a separate development dataset. Choosing model settings or improving an agent while repeatedly inspecting KRAS evaluation scores would gradually tailor the method to its answer key. MRAS gives us data for development before freezing the configuration used for a KRAS evaluation. Transfer between the proteins is an empirical question, so development performance is not a guarantee of target performance.

The original prediction-engine calibration used MRAS budgets through 250 purchases. The current 500-purchase ceiling was subsequently requested by the operator; it has not been newly calibrated. Earlier KRAS results were already inspected, and that history is recorded in the v2 configuration. MRAS measurements are not automatically given to an agent during its KRAS run.

The source tables are CC0 MaveDB datasets: KRAS [abundance](https://www.mavedb.org/score-sets/urn:mavedb:00001302-0-4) and [activity](https://www.mavedb.org/score-sets/urn:mavedb:00001302-0-6); MRAS [abundance](https://www.mavedb.org/score-sets/urn:mavedb:00001303-0-1) and [activity](https://www.mavedb.org/score-sets/urn:mavedb:00001303-0-2). Score-set identities, assay conditions, filtering decisions, and checksums are preserved in the private ingestion audits.

## What the agent does

1. Inspect the public sequence, variant identities, assay descriptions, and available experiments. Submit full zero-credit predictions.
2. Inspect its current predictions, uncertainty, and purchased observations. It may explore how its own hypothetical outcomes would change the model; these calculations reveal no measurements and do not alter the real posterior.
3. Pre-register a chosen variant, expected outcomes, a short rationale, an alternative explanation, and what the result could change. Buy its available assay results for one credit.
4. Record a result-linked update, revise predictions, and choose the next experiment. Freeze predictions at the required checkpoints and submit a final interpretation.

The initial track uses the same frozen Bayesian sequence prediction engine for all acquisition strategies. The engine assimilates purchased results and produces full-landscape predictions, allowing us to compare experiment selection conditional on a common predictor. Its public sequence features and substitution-matrix prior are declared modeling assumptions. Letting agents build their own predictors would be a separate track.

The neutral planning tools provide no recommended-query ranking. Agents receive no hidden measurements, other agents' observations, baseline results, or evaluator feedback during a run. Every independent run has its own credentials, observations, and notebook.

## Budget and evaluation

- **Maximum:** 500 unique variant purchases; early stopping is allowed.
- **Purchase unit:** one variant's available activity and abundance means and replicates. Repeated purchases are cached and free.
- **Checkpoints:** 0, 25, 50, 100, 250, and 500 purchases.
- **Scoring:** measured variants unpurchased at each checkpoint, using per-assay and macro Spearman correlation, reduced/increased AUPRC, MAE, and uncertainty estimates.
- **Denominator check:** also score the frozen zero-credit predictions on exactly the same remaining targets, so changes in the evaluation population are distinguished from prediction improvement on those targets.

At the full budget, 500 purchases reveal about 14.2% of the measured KRAS variants, leaving 3,028 measured variants unpurchased. Returning purchased answers cannot improve their held-out evaluation score because they are excluded. Target identities can still differ across strategies, which remains a comparison limitation.

These measurements describe particular assays and conditions, with experimental noise. Predictive success alone does not establish a molecular mechanism. Public datasets may also have appeared in model pretraining; hiding files and measuring a zero-credit baseline do not certify absence of memorization.

## BRCA boxes

Two additional frozen tasks use CC0 MaveDB saturation genome-editing data:

| Box | Measured missense DNA variants | Endpoints | Scope |
| --- | ---: | --- | --- |
| BRCA1 | 2,086 | Function and RNA (4,084 available measurements) | Represented coding positions in the assayed RING/BRCT regions |
| BRCA2 | 4,583 | Function | Represented coding positions across exons 15–26 |

BRCA targets retain exact versioned transcript HGVS identities. Multiple DNA changes yielding the same amino-acid substitution remain distinct. The target universes contain 2,146 BRCA1 and 4,583 BRCA2 missense SNVs; only measured endpoints are scored. These are not whole-protein scans of every amino-acid substitution.

BRCA1 uses [Findlay 2018](https://doi.org/10.1038/s41586-018-0461-z), MaveDB `urn:mavedb:00000097-0-2`, transcript NM_007294.3. BRCA2 uses [Huang 2025](https://doi.org/10.1038/s41586-024-08388-8), MaveDB `urn:mavedb:00001279-a-1`, transcript NM_000059.4. Source methods/metadata and exact RefSeq sequences were read in PART for ingestion. BRCA2's score is the published VarCall-adjusted mean functional score, not a raw replicate or clinical classification; no replicate columns are deposited in that score set.

Each box has a 500-purchase ceiling and its own private oracle/evaluator. BRCA log-score models use the public synonymous-control median as the center, a unit score scale, and declared DNA-base/codon-phase features. Regularization is transferred from the existing MRAS development exercise without BRCA performance tuning.

## BroadBox packages

The public mirrors are in `sandboxes/variantbox-kras`, `sandboxes/variantbox-brca1`, and `sandboxes/variantbox-brca2`. Each passed the official standard `broadbox check` with **zero hard failures**. The adapter retains the frozen shared predictor: finalization locks predictions reconstructed from that run's acquired reports. Experiment history, rather than an independently chosen final parameter, is the decision under test. Scientific advisories about the no-purchase reference and experimental utility remain visible for review.

The official starter is pinned to commit `da770460ba604ef94c76b31cc205b72a6ff132dd`. The full Docker check has not run locally because Docker is unavailable; BroadBox runs it on submitted versions. No benchmark LLM, paid model API or subscription agent has been run for these boxes. No event submission has been made.

This repository contains **no hidden measurements, answer keys, run credentials or private submission archives**. Operator-only material is kept outside the public agent bundle. A fresh trusted operator can install the package, fetch the specified public sources privately, ingest into new local destinations (the public mirrors are already frozen) and rebuild the submissions. Never mount this entire repository into an agent worker.

## Current status

The private oracle, atomic credit ledger, notebook protocol, shared predictor, neutral planning tools, authenticated HTTP/MCP interfaces, and private evaluator are implemented. **54 tests pass**, including enforcement of the 500-purchase limit.

Model-backed agent execution is disabled until the separate model API is supplied. The multi-step controller for that API still needs integration. No Codex subscription or provider API is used to run agents now. Independent local baseline policies can run without a model API.

The active v2 datasets and output directories are separate from the preserved 250-credit v1 results. No 500-credit benchmark has been run. Historical baseline summaries and calibration provenance are under `reference_results/`; the original v1 run reports remain under `outputs/landscape/kras_landscape/`.

This README and the linked design documents are operator documentation and stay outside the agent's public bundle. External workers with code execution also need a verified filesystem and network boundary; the provided Docker recipe has not been executed in this environment.

## Running locally

The local Desktop copy has its own Python environment and private frozen data. This Git mirror intentionally excludes those private files. After installing, a trusted operator can fetch and ingest a selected task:

```bash
cd variantbox
.venv/bin/variantbox --config configs/brca1_landscape.yaml fetch
.venv/bin/variantbox --config configs/brca1_landscape.yaml ingest
.venv/bin/variantbox --config configs/brca1_landscape.yaml serve
```

In another terminal, explicitly run the local algorithmic baselines:

```bash
cd variantbox
.venv/bin/variantbox benchmark --random-seeds 3
```

For a fresh installation:

```bash
uv venv --python 3.11 .venv
uv pip install --python .venv/bin/python -e '.[test,sandbox,plot]'
```

[Run guide](docs/quickstart.md) · [Scientific design](docs/design.md) · [Rules and harness contract](docs/rules-and-harness.md)
