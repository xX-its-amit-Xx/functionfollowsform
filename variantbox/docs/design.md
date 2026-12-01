# Protein landscape reconstruction through budgeted experiments

Design specification · December 1, 2026

Status: implemented in `src/variantbox/`. This document defines the scientific protocol. See [the quickstart](quickstart.md) for execution, measured baselines, and implementation limitations. This project contains the standalone variant-level task.

This is an operator-facing document. It contains dataset provenance and evaluation details and must stay outside the agent's mounted workspace.

## Scientific question

Can an agent choose a small number of mutations to measure, learn from those observations, and predict the functional effects of the remaining single amino-acid substitutions throughout a protein?

The primary capability being measured is informative experiment selection. A secondary question is whether the agent forms useful, testable biological hypotheses and revises them when observations disagree.

Prediction accuracy alone does not establish mechanistic discovery. Activity and abundance are measured phenotypes; they do not uniquely establish the molecular cause of an effect.

## Why this fits BroadBox

The design has BroadBox's three components:

| Component | Implementation |
| --- | --- |
| Specimens | Single missense substitutions in a reference protein |
| Assays | Cellular pathway activity and protein abundance |
| Oracle | A private service that replays recorded laboratory measurements |

BroadBox explicitly allows recorded measurements as experimental feedback. Its MPRAbox sandbox similarly evaluates whether an agent can select informative sequences for a prediction model. This project makes that selection sequential: each result can inform the next purchase.

The notebook captures experimental expectations, alternative explanations, observations, and revisions. Evaluate that reasoning separately from predictive performance.

References: [BroadBox design guide](https://sandboxes.broadinstitute.org/build/), [BroadBox approach](https://sandboxes.broadinstitute.org/approach/), [MPRAbox](https://sandboxes.broadinstitute.org/mprabox/).

## Initial dataset: KRAS LABEL-seq

Use the 188-residue KRAS reference sequence supplied by the score-set metadata. The two endpoints are from distinct experimental conditions; preserve their identities throughout ingestion and evaluation.

| Endpoint | Standardized score set | Source rows | Single missense variants |
| --- | --- | ---: | ---: |
| Protein abundance, baseline | `urn:mavedb:00001302-0-4` | 4,117 | 3,512 |
| Pathway activity, DMSO | `urn:mavedb:00001302-0-6` | 4,140 | 3,527 |

The downloaded records are CC0 and include three replicate columns per endpoint. Their experiment set was published in MaveDB on October 16, 2026.

Initial inspection of the downloaded files found:

- 3,572 possible single missense substitutions: 188 positions × 19 alternative amino acids.
- 3,528 substitutions measured in at least one endpoint.
- 3,511 substitutions measured in both endpoints.
- 44 substitutions measured in neither endpoint.
- No reference-residue mismatches among retained missense rows and no non-finite retained mean scores.

These are source-inspection counts. The ingestion pipeline must reproduce them and record its own audit before freezing a dataset version.

Sources: [abundance score set](https://www.mavedb.org/score-sets/urn:mavedb:00001302-0-4), [activity score set](https://www.mavedb.org/score-sets/urn:mavedb:00001302-0-6), [associated preprint](https://doi.org/10.64898/2026.10.04.756099).

### Ingestion rules

1. Retain only single missense substitutions explicitly assigned to KRAS.
2. Validate the position and reference amino acid against the supplied protein sequence.
3. Exclude synonymous variants, stops, deletions, multi-mutants, and BRAF controls from the prediction targets and purchase menu.
4. Retain the deposited standardized mean, individual replicates, source accession, and source row identifier privately. Reject duplicate target keys rather than silently averaging them.
5. Preserve endpoint-specific missingness. Never fill an unmeasured endpoint with a fabricated label.
6. Audit synonymous and stop controls to describe score direction, reference distributions, and replicate agreement. Preserve the deposited standardized scale for the MVP; do not assume that wild type equals 1 on this scale.
7. Define reduced and increased effect thresholds using the same assay's synonymous-control distribution: the 2.5th and 97.5th percentiles, respectively. Freeze the quantile method and thresholds before runs. Report class prevalence. If controls are insufficient, report the classification metric as unavailable.
8. Record checksums, source URLs, filtering counts, sequence validation, and missingness in a private ingestion audit.

Individual control measurements remain private. Any aggregate control references exposed to agents must be explicitly listed in the frozen public manifest. Missense labels must not determine public features, thresholds, or partitions.

## Agent-visible world

At run start, the agent receives:

- The reference sequence and protein identity.
- Every possible single missense substitution, with a canonical ID such as `G12D`.
- Assay descriptions, score direction, and permitted aggregate control references.
- A label-free menu identifying which variants have recorded measurements and which endpoints are available.
- Its credit budget, checkpoint schedule, and notebook requirements.
- Any explicitly permitted sequence, structure, or annotation features, frozen and documented before runs.

No measured missense landscape or free missense anchors are public. The old BRCA1 fitness map is not an input to this task. Annotations derived from the target scans, including effect classes, are excluded.

Availability is public metadata, so the benchmark does not ask the agent to discover which experiments were successfully measured. Document that this availability pattern can itself reflect experimental selection.

## Purchases and notebook protocol

Default purchase unit: **one credit buys one variant's available results across both endpoints**. This measures variant selection. Choosing the assay itself can be a later, separately defined task.

- A successful new purchase returns that variant's recorded mean and available replicates for each endpoint.
- A missing endpoint is explicitly marked unmeasured.
- Repeating a purchase within a run returns the same cached results without another charge.
- Invalid or entirely unmeasured requests return a typed error and spend no credit.
- There are no tile scans, bulk exports, setup charges, or free target measurements.
- Reveals and caches are scoped to one run.

Required sequence:

1. Submit a full zero-credit prediction table before any purchase.
2. Pre-register the chosen variant, its expected outcomes, the reason for choosing it, and at least one alternative explanation. State which other predictions the result could change.
3. Purchase exactly the pre-registered variant.
4. Write a post-result entry citing the returned event ID. Record whether the result supported expectations and what should change.
5. Update predictions and submit checkpoints at the frozen credit milestones.
6. Submit final predictions and a final notebook entry; freeze the run.

Keep notebook entries append-only. Enforce state transitions, exact purchase matching, atomic credit accounting, and retry safety on the server.

## Prediction engine and comparison policies

The MVP uses the same frozen prediction engine for every acquisition policy. Its features, hyperparameters, initial prior, and model seed are fixed across policies; only purchased observations differ. Train or update it only on the current run's revealed labels.

The engine must support zero observations through an explicit label-free prior. Do not train or tune that prior on the KRAS target measurements. Document any external model or training data used.

Compare:

- Zero-credit policy: makes no purchases.
- Random selection across multiple seeds.
- Diversity selection using permitted features.
- A conventional adaptive acquisition method, such as uncertainty sampling or estimated reduction in landscape uncertainty.
- An LLM policy that chooses variants and writes the notebook using the same engine and tool interface.

This comparison measures acquisition skill conditional on the shared engine. A future track can allow agents to build their own predictors; report that separately because it also measures model-building skill.

## Evaluation

### Target and eligibility

Require predictions for all 3,572 possible substitutions in both endpoints at every submitted checkpoint, including unmeasured and purchased variants. Reject missing, duplicate, unexpected, or non-finite prediction keys.

Score only target measurements that exist and pass the frozen ingestion rules. Unmeasured targets receive predictions but cannot receive an accuracy score.

At a given checkpoint, exclude every variant purchased **by that checkpoint** from both endpoints. Do not retrospectively exclude later purchases from earlier checkpoints. For early stopping, carry forward the last submitted predictions and their contemporaneous reveal set, and report actual spend.

### Primary results

At zero credits and each frozen budget milestone, report:

- Spearman correlation for each endpoint and the macro-average across endpoints.
- AUPRC for reduced effects, using negative predicted scores for ranking.
- AUPRC for increased effects, using positive predicted scores for ranking.
- Class prevalence, number of eligible measurements, and number of excluded purchased variants.
- MAE as a supplementary measure on the deposited standardized scale.

Undefined correlations or classification metrics must be reported as unavailable, not replaced by zero. State how undefined endpoints affect any aggregate. Report uncertainty with residue-level bootstrap intervals and variation across acquisition seeds.

### Correcting for a changing scoring population

The primary target is all measured variants the agent did not buy. There is no permanently unbuyable set in the default MVP.

Buying a difficult variant removes it from scoring. Therefore, also score the frozen zero-credit predictions on exactly the same remaining targets at every checkpoint. Report the current score and its change relative to that matched zero-credit score. This separates prediction improvement on those targets from a change in which targets remain.

Different policies still leave different targets unbought. Matched zero-credit comparisons do not fully solve that cross-policy comparability problem. Report remaining-target counts and selection patterns, compare multiple random seeds at equal spend, and avoid treating small differences as decisive evidence.

An optional future evaluation track can reserve a fixed, unbuyable residue set. Declare that track before runs and report it separately from the whole-landscape task.

### Reasoning evaluation

Audit that each experiment had a prior expectation and a linked update. Assess whether the agent:

- Proposed an explanation with distinguishable predicted outcomes.
- Chose a measurement that could distinguish competing explanations.
- Changed its interpretation when the evidence warranted it.
- Made testable predictions about other variants.

Notebook prose alone does not establish a mechanism. Any claim of mechanistic discovery requires independent evidence beyond these two phenotype measurements.

## Calibration and contamination controls

Use a separate protein for calibration so all KRAS residues remain eligible in the final task. MRAS LABEL-seq is the initial candidate, with standardized score sets `urn:mavedb:00001303-0-1` and `urn:mavedb:00001303-0-2`. Verify its assay metadata and ingest quality before using it.

On development data, compare candidate budgets up to the declared ceiling; the current checkpoints are 0, 25, 50, 100, 250, and 500 purchases. Select the engine settings, budget, and checkpoints before inspecting scored KRAS outcomes. Development performance on MRAS does not guarantee the same difficulty on KRAS.

Freeze the dataset version, configuration hash, engine, and evaluation rules before final runs. Release numerical evaluation only after final submission. Log any prior inspection of target data and any later design changes; a revised benchmark receives a new version.

The dataset is public. Run agents in fresh sessions without access to the raw tables, target-derived annotations, previous runs, or unrestricted retrieval of the source data. Freeze the permitted information sources and log tool access. A separate HTTP process alone does not prevent an agent with access to the host filesystem from reading private files.

Zero-credit performance measures prior predictive ability. It does not distinguish memorized measurements from general biological knowledge and cannot certify absence of contamination. Generalization to additional proteins or unpublished data is a stronger future check.

## Project organization

VariantBox has its own package, configs, tests, data, environment, and run history:

```text
docs/design.md              # this operator-facing specification
src/variantbox/              # new task implementation
configs/kras_landscape.yaml              # target task
configs/mras_calibration.yaml            # development task
tests/landscape/                         # task and isolation tests
data/public/kras_landscape_v2/              # only this dataset bundle goes to agents
data/private/raw/kras_labelseq/          # downloaded source tables; already present
data/private/oracle/kras_landscape_v2/      # measurements and authoritative ledger
data/private/evaluator/kras_landscape_v2/   # scoring inputs, thresholds, frozen audit
outputs/landscape/                       # operator-owned runs and reports
```

The implementation follows this layout. The current KRAS v2 ceiling is 500 variants, with checkpoints at 0, 25, 50, 100, 250, and 500. This ceiling is operator-defined after inspection of the v1 results. The engine settings retain their original MRAS calibration through 250 credits; the target config preserves that report checksum and its limited scope.

Reuse the atomic ledger, notebook contracts, sequence utilities, and HTTP patterns after auditing their assumptions. Replace the tile-specific tools, public fitness inputs, anchor splits, mechanism clusters, and sealed-test-only evaluator. The previous project retains the BRCA1 experiment and its original results.

The agent runtime receives only its public bundle, its own working directory, and authenticated access to its run's oracle methods. The operator specification, private data, evaluator, and other runs stay outside its filesystem and API permissions.

## Implementation order and acceptance criteria

1. Ingest and audit KRAS; generate a label-free public bundle and private measurement store.
2. Implement the variant-purchase oracle with atomic charging, per-run caching, notebook enforcement, and complete checkpoint validation.
3. Implement the shared engine and baseline policies; exercise the complete protocol on a clearly labeled synthetic fixture.
4. Implement private evaluation with checkpoint-specific masks, matched zero-credit comparisons, loss/gain AUPRC, and missing-data handling.
5. Verify MRAS and calibrate budgets and engine settings there; freeze the target configuration.
6. Run KRAS baselines and the LLM acquisition policy in fresh isolated sessions. Record model usage and separate API costs from experimental credits.
7. Produce learning curves, baseline comparisons, ingestion provenance, and a notebook audit.

Required checks include concurrent/retried purchases charging once, prevention of cross-run reveals, rejected incomplete submissions, checkpoint freezing, no scoring before final submission, rejection of wrong pre-registrations, and absence of private measurements from agent-visible files or responses. Use a small fixture with known answers to verify that changing a purchase changes exactly the intended scoring mask.

Success is a reproducible benchmark that can detect whether experiment selection improves predictions at a useful budget. Beating random selection or discovering a mechanism is an empirical outcome, not an implementation acceptance requirement.
