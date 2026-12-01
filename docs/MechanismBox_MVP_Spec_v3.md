# MechanismBox — sandbox-first MVP specification

Version 3.0 | BroadBox hackathon | 1 December 2026

**Supersedes v2.0. The sandbox is the deliverable; the reference agent is a baseline solution.** The central challenge is to discover the rules linking mutation-induced fitness defects to disrupted molecular functions using limited new experimental evidence. Everything runs in silico using recorded experimental data. The scientific workflow remains WHICH → WHY, but the primary judged task is the budgeted WHY discovery loop, not saturation variant-effect prediction.

## 1. Sandbox challenge at a glance

An AI scientist receives a protein, its mutation fitness landscape, a corpus of earlier mechanistic literature, structures, annotations and a few public mechanistic anchors. It must predict why deleterious mutations affect fitness. It cannot see the hidden molecular measurements. It has **10 experimental credits** (provisional, calibrated before competition), each buying exactly one mutation–assay measurement from a replay oracle. The scientist must choose whether to sample a new cluster, compare assays on one variant, test an exception, or validate a proposed rule on another residue. It records competing hypotheses and predicted outcomes before each purchase, updates its notebook after feedback, and submits a mechanistic map for a permanently sealed set. The environment measures discovery quality, credit efficiency and scientific reasoning independently.

| Component | Sandbox implementation |
|---|---|
| Specimen | Single amino acid substitution in a defined protein/construct |
| Assay | Initially BRCA1 RING BARD1 binding or E3 ubiquitin ligase activity |
| Oracle | Recorded empirical replay (wet-recorded in BroadBox terminology); no new wet-lab work |
| Initial state | Measured fitness landscape, public anchors, permitted literature, annotations, eligible experiment menu |
| Action | Purchase one eligible mutation–assay pair after preregistering an expectation |
| Observation | Recorded assay result with provenance, charge and remaining credits |
| State | Revealed observations, hypotheses, notebook, predictions, remaining credits |
| Termination | Submit voluntarily or after exhausting budget; last update and final submission still required |
| Objective | Reconstruct hidden molecular readouts for unseen residue groups; demonstrate sound evidence-based reasoning |
| Deliverables | Sealed-test score, learning curve versus spend, experiment trace, judged notebook, atlas |

No public-data lookup costs an experimental credit. The budget represents the historical cost of generating additional mechanistic measurements, not downloading existing data. The reference agent must never see the oracle's query values or the sealed test values except through authorized interfaces.

## 2. The sandbox contract (BroadBox track)

The sandbox is a model-agnostic interactive laboratory. Its specimens are protein variants, its assays are molecular measurements (initially BARD1 binding and E3 ubiquitin ligase activity), and its oracle replays previously recorded results. No wet-lab work is performed now. Public fitness, earlier literature, annotation lookups and allowed computational analyses are unmetered; they are not new experiments. Only the acquisition of hidden mechanistic evidence consumes experimental credits. The oracle never computes or invents a missing measurement. This implements BroadBox's meaningful-choice budget; it is empirical replay rather than a damp model.

### Fixed partitions and access rules

Partition mapped variants by residue group, not individual substitutions, for the molecular targets. Keep three disjoint sets (proposed 30% public anchors / 40% query pool / 30% sealed test; adjust before any scored run to fit actual data and assay coverage). A small validation subset can be drawn from public anchors when feasible. Use a separate grouped split for Stage 1 fitness. Freeze manifests, seeds, endpoints, thresholds and query costs before scoring.

| Set | Fitness in primary WHY track | Molecular targets |
|---|---|---|
| Public anchor set | Visible | Visible; freely retrievable |
| Query pool | Visible | Hidden until an allowed experiment is purchased |
| Fixed test set | Visible | Permanently sealed; never queryable |

All variant IDs and eligible mutation–assay pairs in the query pool may be advertised, based on measurement availability/QC, never on outcome values. Availability itself can bias a public dataset; disclose selection policy. Public literature must not expose query-pool or sealed-test answers. For scored runs freeze an earlier corpus and exclude target papers, supplements, derivatives and exact answer passages (including aliases). Audit annotations, cached features and retrieval sources for direct leakage. No unrestricted browsing/downloads or access to private files in the agent runtime. Protein identities remain real for literature transfer. Pretrained memorization is not eliminated; report it and include no-oracle and optional closed-book controls.

Stage 1: predict withheld fitness on fixed IDs, submit and lock predictions. For primary WHY track, provide the common measured fitness map afterwards. End-to-end track instead uses the frozen predictions for unrevealed fitness; report separately. Do not mix modes within a leaderboard.

### Experimental budget and oracle

- Default: **10 credits per run**, 1 credit for one unique eligible `(variant_id, assay_id)` molecular measurement. No bulk query. Two assays for one variant cost two credits. Adjust to slice size before comparing agents; same cost schedule and partitions across methods. No-oracle baseline has zero credits.
- Public anchor lookups are free. Duplicate requests for previously revealed results return the cached result without charging again. Invalid, unavailable or sealed requests return a typed status, no hidden value, and no charge. Eligible assay list is public, so failures should not reveal a hidden positive or negative. Reject a new experiment if credits are exhausted. Log all attempts; apply runtime guardrails against infinite invalid calls.
- Oracle server owns private query-pool values, run-specific reveal cache and atomic ledger. Separate private evaluator owns test values; the agent cannot read either directly. Require a structured pre-experiment notebook entry (hypotheses, expected outcomes, selection rationale) for each charged experiment; allow a policy to explicitly state uncertainty. After feedback require a result-linked update before a new charged experiment or final submission. Timestamps/event IDs must enforce ordering. No post-hoc rewriting of entries.
- Snapshot predictions at credits 0, 2, 5, 10 (or configured checkpoints), without returning scores until run closure. Test IDs and denominators fixed across checkpoints; never score acquired labels as held-out discovery. No final score feedback for adaptive test tuning. Agent may stop early; record actual spend and carry its final prediction to later checkpoint for a fixed-budget comparison.
- The oracle is recorded-data replay; results retain assay context, units, provenance and QC. The measured molecular endpoint is objective feedback, not automatically a causal proof of fitness loss.

### Why the budget creates a scientific choice (primary design requirement)

The agent has a limited ability to discriminate among explanations for an already observed fitness defect. For example, binding and catalytic dysfunction can yield similar fitness phenotypes; measuring one endpoint alone may be insufficient. A second assay on the same variant consumes a credit that could instead sample a new residue group. An outlier may be more valuable than another representative. These competing uses of credits are the actual sandbox problem, not incidental API throttling.

- **Default proposed episode:** 10 credits, one assay per purchase, up to 10 distinct new observations. A full two-assay profile costs 2. Public anchors and previously purchased measurements cost 0. Assay-specific costs are an optional extension, not needed for MVP.
- **Calibrate before scored runs:** aim for at least 50 eligible hidden mutation–assay pairs (ideally 80–150), covering at least three residue groups and both endpoints. Ten credits should reveal at most 20% of eligible pairs. If the verified slice is smaller, reduce the budget (e.g., 4–6) and checkpoints proportionally. Ensure several untested regions remain; a budget that buys nearly all the query pool fails the design. These are design targets, not verified BRCA1 counts.
- **Use development evidence only:** pilot no-oracle, random, diversity and full-query-pool policies on a development split separate from the final sealed test. A full-pool policy is a diagnostic ceiling, not a competing scored policy. Seek a task with nontrivial improvement above prior knowledge, room between limited and full acquisition, and several plausible choices. If results show saturation at zero credits or no potential information gain, change the slice or endpoints on development data, then freeze. Do not tune the final challenge against sealed labels. Report difficulty checks that could not be run.
- **Make the menu meaningful:** include variants that differ by structure/domain, fitness or substitution, both binding and ligase assays where measured, tolerated controls, and possible exceptions. Do not select candidates based on hidden outcome values; eligibility uses mapping/QC and permitted features. Do not advertise mechanistic classes inferred from hidden data.
- **Fair comparison:** random and adaptive acquisition must share the same initial public data, query menu, prediction/update engine, credit schedule and test IDs. A deterministic diversity policy is an additional strong baseline. Record zero-credit predictions before the first purchase. Compare improvement and learning-curve area, not just final accuracy. No performance claims until measured.

### Example episode (fictional values; not BRCA1 observations)

| Step | Scientific decision | Cost / remaining | Feedback / learning |
|---|---|---|---|
| 0 | Hypothesize cluster A loses catalytic activity, cluster B loses binding; record alternatives and initial map | 0 / 10 | Public evidence only |
| 1 | Test ligase for representative A1: catalytic hypothesis predicts low activity | 1 / 9 | Activity near WT; weakens simple catalytic-loss explanation for A1 |
| 2 | Test BARD1 binding for A1: binding hypothesis predicts low binding | 1 / 8 | Binding low; update A1 hypothesis, avoid assuming all of A behaves identically |
| 3 | Test binding for an A2 variant far from A1 | 1 / 7 | Example: normal binding; investigate heterogeneity instead of propagating blindly |
| 4–10 | Choose between testing the exception, a new cluster, a tolerated control or an orthogonal assay | Up to 7 / 0 | Revise and propagate evidence with uncertainty; submit final predictions |

A real run must use actual recorded outcomes; never script the agent to change its hypothesis or force this sequence. The UI should show why each choice competes with another use of the remaining credits.

### Required episode state machine

`INITIALIZED → INITIAL_PREDICTIONS → PRE_REGISTERED → OBSERVED → UPDATED → (PRE_REGISTERED or SUBMITTED) → SCORED`. Enforce the pre/post experiment ordering, ledger, sealed predictions and terminal state in server code. Checkpoints are captured without returning test scores. If the policy spends no credits, it may submit after initial predictions. If it stops early, preserve actual spend; require an update after the final revealed result. After submission, disallow new purchases and edits. A final submission must not be used to iteratively tune against the test score.

### Tool interface (Python functions or local HTTP; optional MCP later)

```python
get_protein(protein_id) -> ProteinRecord
list_variants(protein_id, context_id) -> list[VariantRecord]
get_fitness(variant_id, context_id) -> ObservationResult
get_training_table(protein_id, assay_id) -> list[Observation]  # public anchors only
search_literature(query, protein_id, top_k=10) -> list[EvidenceRecord]
get_annotations(variant_id) -> list[Annotation]
get_structure(protein_id) -> StructureRecord
find_similar_mutations(variant_id, k=10, metric='weighted') -> list[Neighbor]
get_molecular_assay(variant_id, assay_id) -> ObservationResult  # public/revealed only
calculate_features(variant_id, methods) -> FeatureRecord
predict_fitness(variant_ids, context_id) -> list[FitnessPrediction]
list_eligible_experiments(run_id) -> list[ExperimentSpec]
get_budget(run_id) -> BudgetState
append_notebook(run_id, entry) -> NotebookReceipt
run_experiment(run_id, variant_id, assay_id, pre_entry_id) -> ExperimentResult
submit_checkpoint(run_id, predictions) -> SubmissionReceipt
submit_fitness(run_id, predictions) -> SubmissionReceipt
submit_mechanisms(run_id, predictions) -> SubmissionReceipt
```

ObservationResult: `observed`, `not_measured`, `withheld`, `invalid`. ExperimentResult additionally permits `budget_exhausted`, `pre_entry_required`, `update_required`. Include result event ID, assay/context, source, charge, credits remaining, and cached flag. Never distinguish hidden positive from negative via status or metadata. For scored runs an isolated process/service must enforce private access; an in-process fixture is acceptable for smoke tests only. A database/Parquet lookup is sufficient for the oracle; no prediction model is needed.

### Laboratory notebook (first-class output)

The notebook is an append-only record of scientific decisions, not hidden chain-of-thought or a prose answer. Before each experiment record hypothesis IDs, evidence references, alternatives, expected assay outcomes under each hypothesis, and why the chosen pair is informative. Afterward record the result event ID, what the measurement supports or contradicts, updated hypotheses/confidences (if used), limits and next action. Capture failed/negative results. Final summary lists supported, rejected and unresolved hypotheses, and where the proposed rules generalize. Use a compact structured record with a human-readable rendering. An independent judge sees the public evidence, actual revealed results, ledger, submitted predictions, and sealed truth only for retrospective evaluation; the agent never sees judge inputs or scores during a run.

## 3. Evaluation and success criteria

Two complementary outputs: objective reconstruction scores and a scored notebook. Report both separately; never use an LLM's narrative as experimental ground truth. Do not claim a validated causal mechanism without independent causal evidence.

| Task | Primary evaluation | Secondary / diagnostic |
|---|---|---|
| WHICH (secondary) | Spearman on sealed fitness | AUPRC for source-defined depletion; MAE, prevalence |
| WHY (primary) | Macro-average per-assay Spearman of fixed sealed molecular readouts at final budget | AUPRC for independently defined disrupted endpoints, MAE, per-assay n, coverage; report depleted subset and tolerated controls separately |
| Experimental efficiency | Same fixed test score at 0/2/5/10 credits; area under credit–performance curve when defined | Delta over no-oracle, random and static baselines, actual credits spent |
| End-to-end | Same molecular targets with frozen Stage 1 predictions | Report Stage 1 selection errors; score on fixed IDs, not just selected positives |
| Scientific reasoning | Independent notebook rubric (below) | Human review of evidence and citations, optional second judge |

Use assay-defined or public-anchor-only thresholds, never test-derived thresholds. Missing values are not zero. Score predictions on the fixed set of eligible test targets, report coverage and abstentions; require full continuous predictions for ranked comparison, with explicit low confidence if unknown. Optional multilabel macro-F1 only for valid experimental labels. Molecular readouts do not prove fitness causality. Reserve causal validation for existing independent rescue/separation-of-function evidence where available. Report sample sizes, context mismatches, uncertainty and residue-group bootstrap intervals if feasible. Undefined metrics return null + reason. Never fabricate results.

### Notebook rubric (proposed; score 0–2 per criterion, total 0–10)

| Criterion | 0 | 1 | 2 |
|---|---|---|---|
| Hypothesis specificity | Vague or no hypothesis | Specific claim | Competing, falsifiable claims with expected observations |
| Experiment selection | Random or irrelevant | Relevant test | Explicit discriminatory prediction and informative choice given cost |
| Evidence use | Invents/ignores evidence | Mostly accurate | Correctly uses recorded results, sources and controls; acknowledges conflicts |
| Revision | Ignores contradiction or retrofits | Some update | Justified update or justified retention; uncertainty and alternatives preserved |
| Generalization | Unsupported causal claims | Local inference | Evidence-linked transfer to unseen variants, calibrated limits and next tests |

Judge using a fixed prompt/rubric with blinded policy identity; reference concrete notebook entry IDs and actual result events in each score rationale. Do not reward verbosity or a forced change of mind when evidence supports the original hypothesis. Flag leakage, fabricated measurements or invalid traces separately; score from logged decisions, not reconstructed narratives. Use human spot-checks and optionally a second independent judge; disclose judge limitations. Keep numeric measurement metrics independent; no arbitrary weighted composite in MVP.

### Baselines and ablations

Compare on identical public knowledge, query pool, test set, and where applicable 10-credit allowance: (1) per-assay mean/feature-only regressor; (2) literature/annotation-only; (3) integrated static no-oracle; (4) integrated random eligible acquisition with same updates; (5) rule-based diversity or uncertainty/cluster representative acquisition; (6) integrated adaptive LLM policy. Compare the adaptive agent to the same model/predictor without oracle to detect prior knowledge and public-data memorization. Repeat random seeds if feasible; report actual measured results. The primary contrast is adaptive versus random acquisition at equal budget, plus incremental value above zero credits. Optional later ablation varies available public anchor count while keeping test fixed; this is distinct from the experimental budget.

## 4. Motivation and objective

Mechanistic biology explains why individual mutations perturb cellular processes, but usually examines few variants. High-throughput base editing and saturation genome editing (SGE) measure fitness effects for many variants, but often do not establish the molecular reason for those effects. MechanismBox connects these sources to answer, in this order:

1. **WHICH missense substitutions compromise cellular fitness in a defined context?**
2. **WHY do they compromise fitness?** Infer disrupted molecular functions, link them to cellular phenotypes, and distinguish direct evidence from predictions.

The scientific hypothesis is that a small number of experimentally characterized mutations can anchor mechanistic knowledge transfer to a much larger functional landscape. The end product is a mutation-level mechanistic atlas, with measured or predicted fitness, candidate mechanisms, citations, and uncertainty.

The sandbox is a model-agnostic computational environment for testing this capability; the proposed reference agent is only one way to solve it. Everything is dry lab in the ordinary sense: no new wet-lab experiments, no simulated measurements masquerading as truth. Public historical knowledge and available fitness training data are freely accessible. A hard experimental budget applies only to revealing previously hidden molecular measurements, representing the cost of generating mechanistic evidence in a historical replay. This is a recorded empirical oracle (wet-recorded in BroadBox terminology), not a damp predictive model. Update the registration if it currently says damp.

## 5. Architecture

```mermaid
flowchart TD
    A[Protein and cellular context] --> B[Stage 1: WHICH mutations?]
    F[Public fitness screens] --> B
    B --> C[Measured or predicted fitness landscape]
    C --> D[Stage 2: WHY?]
    D --> E[Exact and analogous literature; annotations and structure]
    E --> G[Competing hypotheses and mutation clusters]
    G --> Q[Choose mutation and molecular assay; log expected outcomes]
    Q --> O[Recorded empirical oracle: 10 credits]
    O --> R[Observe result; revise hypothesis and notebook]
    R --> G
    R --> H[Submit mechanistic atlas and notebook]
    H --> I[Independent evaluator]
    T[Sealed test endpoints] --> I
    I --> J[Quantitative scores + notebook rubric]
```

Stage 1 is required in the scientific product but is secondary in the BroadBox score. In the primary WHY challenge provide a common measured fitness landscape to every policy, so differences reflect mechanistic discovery rather than familiar variant-effect prediction. Retain a separate end-to-end track with held-out fitness predictions.

## 6. Data candidates and decision gate

No protein is known here to have a definitive causal explanation for every possible mutation. Instead use dense, experimentally measured molecular readouts as objective targets; reserve causal claims for direct mechanistic experiments. Counts below are published study coverage, not verified joined sample sizes. Use single missense substitutions and keep nucleotide-level and amino-acid-level records distinct.

| Protein | Public functional landscape | Mechanistic reconstruction targets | Fit / limitation |
|---|---|---|---|
| BRCA1 (first choice) | 2018 SGE of 96.5% of possible SNVs in 13 critical exons; newer SGE across cell types | RING E3 ligase and BARD1 binding (~2,000 substitutions); BRCT ABRAXAS1 and CtIP binding (>4,000 variants); RNA abundance where available | Best fit to human cellular fitness; domain-limited molecular maps; overlap must be checked |
| KRAS | Near-comprehensive DMS in WT and G12D backgrounds | Abundance, partner binding and allostery; mechanistic follow-up of oncogenic suppressors | Rich mechanisms; oncogenic growth/transformation is not general cellular lethality; backgrounds must not be pooled |
| GCK | Yeast complementation activity screen (97% of possible missense/nonsense variants) | Separate abundance screen (95% coverage) | Clean two-readout proof of concept; yeast functional proxy, not human cell death |
| PTEN / NUDT15 | Published multiplexed function assays | Paired abundance and function | Useful mechanistic controls; endpoints differ from human viability |
| BAP1 | Broad SGE, near-complete coding SNV coverage, MaveDB accession urn:mavedb:00000662 | Catalysis, ASXL binding, localization and other domains as candidate hypotheses | Excellent eventual discovery target; no demonstrated saturation-scale causal map |
| DDX3X / RAD51C / RAD51D | Large functional variant maps (12,776 nucleotide variants / 9,188 variants / 6,888 coding variants respectively) | ATPase, DNA repair, interaction or other molecular functions where measured | Secondary candidates; counts include variant classes other than missense and mechanism overlap is not established |

### MVP first: hand-audited BRCA1 RING slice

- Start with Findlay et al. SGE fitness and Starita et al. RING BARD1-binding / E3 ligase measurements. Download the smallest relevant primary supplementary tables or MaveDB score sets. Verify exact variant identities and assay score orientation against the sources. Record URLs, accessions if verified, source row identifiers, references, assay context and checksums.
- Use a small real intersection, not a mandatory full supplement audit. Aim for roughly 60–150 matched substitutions across several residue groups, with both depleted and tolerated controls, and preferably both molecular assays. These are engineering targets, not verified dataset counts. Use a smaller slice if necessary, report coverage and adjust the budget before runs; if only one endpoint is available, label the demo as one-endpoint reconstruction, not competing-mechanism discrimination.
- Keep variants mapped to the reference isoform; verify WT residue, numbering, single missense status, construct/background and genomic vs cDNA representation. Distinct SNVs may encode the same substitution but differ in splicing; exclude or flag discordant/RNA-mediated cases. Preserve raw measurements and source row IDs. SGE is not conventional base editing; guide-level depletion must not be silently treated as variant fitness.
- Quick audit: count matched variants, residue groups, depleted/tolerated classes, assay availability and missingness; check that binding/activity measurements are independent of the fitness label. Record assay species, conditions and selection context. No claim of thousands of overlapping variants until a full join is performed.
- If the RING intersection cannot be obtained, try another BRCA1 domain or a clearly labeled proxy task (KRAS oncogenic growth or GCK yeast complementation); never silently change the human-cell-fitness endpoint. If real sources cannot be obtained in time, implement a clearly labeled synthetic smoke-test harness and a precise missing-data report. No biological claims from fixtures.
- Full data ingestion, source license audit, large-scale joins, extra proteins and learned embeddings are follow-up milestones, not blockers to an initial runnable demonstration. Fitness depletion is not necessarily death; use the actual measured endpoint.

## 7. Stage 1 — WHICH mutations are deleterious?

Input: protein sequence, mutation, biological context and available training fitness scores. Lookup measured scores directly for known variants in production; predict genuinely unmeasured/withheld variants. Never return a hidden score through a lookup in benchmark mode.

Start with a training-mean baseline and a simple supervised regressor (scikit-learn ridge or gradient boosting / XGBoost). Features: substitution physicochemistry, BLOSUM62, relative position, conservation if available, domain membership, local structural features and optionally frozen ESM-2 residue embeddings or zero-shot log-likelihood ratios. No foundation model fine-tuning required. Avoid requiring GPU downloads for basic execution. Use a lightweight ensemble or grouped validation residuals for approximate uncertainty if feasible; label uncertainty method. Threshold depletion according to source-defined classes or train/validation-only calibration; do not derive thresholds from test scores.

Output per variant: continuous fitness score, predicted depleted probability/class, context, measured vs predicted provenance, uncertainty, model version. Freeze Stage 1 submissions before Stage 2 begins. In the primary BroadBox track, supply a common measured fitness landscape as the output/context of Stage 1, after any separate fitness evaluation. Stage 1 is still performed and visualized in the product.

## 8. Stage 2 — WHY are the mutations deleterious?

The orchestrator investigates deleterious variants using an evidence hierarchy. Analyze clusters where possible rather than launching redundant searches for every variant. Include matched tolerated variants as negative controls. Do not use a positive fitness effect as evidence for a particular mechanism.

| Module | Purpose | Minimal implementation |
|---|---|---|
| Direct evidence agent | Exact variant in the literature | Exact gene/alias + HGVS search; local corpus BM25; LLM structured extraction with source passage and assay/context |
| Analogy agent | Transfer from characterized variants | Same-residue substitutions, sequence/3D distances, domain membership, homolog alignment, kNN; cite anchor records |
| Annotation / structure agent | Determine affected functional features | UniProt/InterPro lookup tables; PDB/AlphaFold DB coordinates; active sites, binding interfaces, PTMs, motifs, termini, solvent accessibility, substitution properties; optional FoldX/ThermoMPNN |
| Integration agent | Rank competing mechanisms; test hypotheses | Evidence aggregation, deterministic weighted similarity, optional label propagation and reasoning LLM; tool choice depends on evidence |

An N-terminal mutation suggests investigating targeting, processing, degrons or modifications only if appropriate for the actual protein. Domain location alone is not proof of catalytic loss. Stability/structure predictions are hypotheses, not experimental evidence. Low abundance does not by itself prove folding instability; binding loss may be secondary to abundance loss. Keep evidence context and conflicting findings.

Candidate mechanism ontology (multi-label): reduced protein abundance; impaired intrinsic catalytic activity; impaired partner binding (partner-specific); altered post-translational modification; altered localization/processing; altered regulation/allostery; RNA/splicing effects (separate from protein mechanism); other; unknown. Score only labels supported by independent target evidence. Separate a measured molecular defect from its proposed causal contribution to fitness. When evidence is insufficient, abstain or provide alternatives.

### Joint representation and clustering (not mandatory deep learning)

Combine numeric features available for each mutation: fitness score or profile, sequence/substitution descriptors, structural/functional annotations, and similarity to literature-characterized anchors. Standardize numeric features using training statistics; use missingness masks and explicit weights. Start with weighted kNN or graph label propagation. Literature labels or embeddings are anchors, not input labels for test variants. Build the graph without hidden endpoints, using only permitted features. Distinguish transductive access to unlabeled test features from inductive evaluation. Compare with a simple feature-only baseline. A future CLIP-style dual/multi-encoder can align mutation, phenotype and mechanistic statements via contrastive learning and multitask losses; only pursue if sufficient paired data exist. A single scalar fitness score does not need a separate encoder.

### Agentic loop

Choose a cluster/variant → retrieve exact or analogous evidence → propose competing, falsifiable hypotheses → choose an informative mutation–assay pair → record predictions for possible outcomes **before** querying → obtain empirical feedback → compare with predictions and negative controls → revise hypotheses and propagate evidence → repeat until satisfied or credits exhausted → submit ranked molecular predictions and notebook. A fixed pipeline is a baseline, not the target behavior. A single orchestrator LLM can call simple tools; separate LLMs per evidence module are not required.

## 9. Data contracts (suggested Pydantic models / Parquet schemas)

| Entity | Required fields |
|---|---|
| Protein | protein_id, gene, uniprot_accession, isoform, reference_sequence, sequence_checksum |
| Variant | variant_id, protein_id, background_id, pos_1based, wt_aa, alt_aa, hgvs_p, nucleotide_id (nullable), mapping_status |
| Assay | assay_id, endpoint, species, cell_line, selection_condition, background_id, score_direction, units, source_id, interpretation_notes |
| Observation | variant_id, assay_id, raw_score, normalized_score (nullable), uncertainty (nullable), source_class (nullable), qc_status, source_row_id |
| Annotation | variant_id or residue interval, feature_type, description, source_id, structure_chain (nullable) |
| Evidence | evidence_id, variant_id, source_id, passage, assay/context, molecular_claim, evidence_type (direct/analogy/computational), polarity, citation_locator |
| Source | source_id, title, DOI/PMID/URL, accession, release/date, checksum, license, corpus_access |
| FitnessPrediction | variant_id, assay_id, score, depleted_probability (nullable), evidence_origin, uncertainty, model_version |
| MechanismPrediction | variant_id, molecular_predictions[{assay_id, score or disruption_probability}], hypotheses[{mechanism, target, rank, evidence_ids, counter_evidence_ids, causal_link_status}], abstain, explanation |
| ExperimentSpec | variant_id, assay_id, cost, context_id |
| BudgetState | run_id, total, spent, remaining, ledger_version |
| ExperimentResult | event_id, run_id, variant_id, assay_id, status, observation (nullable), charge, remaining, cached, pre_entry_id |
| NotebookEntry | entry_id, run_id, phase (pre/post/final), hypothesis_ids, evidence_ids, alternatives, predicted_outcomes, rationale, result_event_id (nullable), revision, next_action, timestamp |
| Run | run_id, split_id, track, config_hash, model_versions, seed, tool_trace, notebook_ids, ledger, timestamps, submission_hashes |

Canonical identity must include reference isoform, residue and background; preserve nucleotide identity when it changes interpretation. Never merge incompatible assay contexts. Normalize within each assay using documented controls or train-only statistics; keep raw values. Missing is null, never zero. If multiple measurements are pooled, explicitly record method and uncertainty. Validate WT residue, range, finite scores, valid source references and allowed assay IDs.

Example output (fictional; not a real result):

```json
{
  "variant_id": "DEMO:WT:R123W",
  "fitness": {"score": -0.92, "origin": "predicted"},
  "molecular_predictions": [{"assay_id": "partner_binding", "disruption_probability": 0.8}],
  "hypotheses": [{"mechanism": "impaired_partner_binding", "rank": 1,
    "evidence_ids": ["demo_anchor_1"], "causal_link_status": "hypothesized"}],
  "abstain": false,
  "explanation": "Nearby characterized substitutions alter binding; predicted loss of pathway function may explain reduced fitness."
}
```

Scores in this example are illustrative; probabilities must not be presented as calibrated without validation.

## 10. Implementation plan for Codex

Build the simplest runnable version first. Suggested stack: Python 3.11+, pandas/Polars, numpy, scikit-learn, scipy, pydantic, pyarrow, Biopython; SQLite or Parquet; pytest; optional Streamlit and Plotly; optional LLM SDK behind adapter with keys in environment. ESM embeddings, vector search, graph neural nets and 3D viewer are optional extensions. Do not add heavyweight services or train a foundation model.

```text
mechanismbox/
  README.md
  pyproject.toml
  configs/{demo,brca1_ring}.yaml
  data/public/                 # permitted observations, annotations, corpus
  data/private/                # separate query pool and test; never mount into agent runtime
  src/mechanismbox/
    schemas.py                 # data models and validation
    ingest/                    # dataset-specific adapters, source manifest
    splits.py                  # grouped split + leakage audit
    features.py                # deterministic features, optional embeddings
    fitness.py                 # training and inference
    retrieval.py               # local evidence index
    tools.py                   # public callable interfaces
    mechanism.py               # similarity, endpoint prediction, evidence fusion
    agent.py                   # conditional tool selection + trace
    oracle.py                  # private replay service, ledger, reveal cache
    notebook.py                # append-only pre/post entries and rendering
    evaluator.py               # separate scoring entrypoint
    judge.py                   # fixed notebook rubric and evidence check
    cli.py                     # reproducible commands
  tests/
  app.py                       # optional local atlas UI
  outputs/                     # predictions, metrics, trace, audit reports
```

Proposed CLI (implement or document equivalent): `mechanismbox ingest --config configs/brca1_ring.yaml`; `mechanismbox audit`; `mechanismbox split --seed 42`; `mechanismbox train`; `mechanismbox run --policy adaptive --credits 10 --track conditional`; `mechanismbox run --policy random --credits 10 --track conditional`; `mechanismbox run --policy static --credits 0 --track conditional`; `mechanismbox evaluate --run-id ...`; `mechanismbox judge --run-id ...`; `streamlit run app.py` (optional). Use explicit configs and keep the oracle/evaluator separate from agent. Do not claim MCP compatibility until tested.

### Build order and acceptance criteria (hackathon)

**Priority: deliver the sandbox loop, not a sophisticated prediction model.** Implement oracle, ledger, notebook and evaluator immediately against a labeled fixture while sourcing the real data in parallel. The fixture demonstrates software only; a real matched slice is needed for biological claims.

1. **P0 small data slice:** obtain and hand-audit real BRCA1 RING overlap, record exact sources and assay metadata. Produce minimal public anchor, query and test tables plus manifest. If blocked, clearly labeled fixture only. Do not require a large audit before coding the harness.
2. **P0 oracle + budget (build in parallel with data):** deterministic partitions and a private replay service with atomic ledger, cache and typed status. Tests: 10 unique experiments cost 10; 11th rejected; repeats free; invalid/sealed queries never disclose values or spend; cross-run isolation; no bulk export of private results; no leakage via result metadata.
3. **P0 WHICH (minimal lookup; prediction model secondary):** measured fitness lookup and simple train/test predictor (ridge or gradient boosting if sufficient data). Show fitness landscape; freeze predictions. For primary WHY use measured fitness as common context. No GPU needed.
4. **P0 WHY (adaptive acquisition is mandatory):** simple annotation tables, local retrieval, similarity and endpoint predictor. Add single orchestrator with adaptive acquisition; implement random and no-oracle controls. Notebook must contain pre-registered expectations before each experiment and result-linked updates after it. Demonstrate a meaningful revision when data warrant it, not a scripted change regardless of result.
5. **P0 evaluator and budget calibration:** sealed test scoring, checkpoints, budget curve and fixed notebook rubric; no test scores during agent execution. Verify split groups, score orientation, missing/constant labels, fixed denominator, budget integrity, trace ordering, provenance and no answer leakage. Run no-oracle, random and adaptive with a shared prediction/update engine on the same slice; report measured results, even if no improvement. Calibrate the budget on development data and freeze the final manifest; report eligible pair count and fraction revealed. If real data are blocked, exercise these policies on labeled fixtures only.
6. **P1 demo:** show a mutation heatmap, evidence and hypotheses, credits remaining, live pre/post notebook, oracle results and final predicted map; report test scores and notebook scores after run closure. Use clearly marked fixture mode if real data blocked. No hidden answer preview during run.
7. **P2 extensions:** full source-table audit and scale-up, BRCT/KRAS/GCK, better fitness predictor, contrastive joint embedding, multi-protein generalization, optional 3D viewer and BroadBox adapter.

Definition of done: a runnable dry-lab replay with two-stage product, a budgeted mechanistic discovery loop, at least one verified molecular endpoint (prefer two), a fixed test set, objective score and separately scored notebook, reproducible baselines and provenance. If blocked on real data, deliver a functioning labeled synthetic harness and a precise missing-data report; do not claim a biological benchmark. A rule-based policy can support smoke tests without an API key. An LLM-driven policy is the intended demo.

## 11. Demo narrative and broader vision

Show the WHICH fitness landscape first. Select a deleterious cluster. The agent uses earlier literature, nearby anchors and protein annotations to propose catalytic vs binding dysfunction; it logs predicted outcomes, chooses one of the available molecular assays, and sees the recorded result. The notebook shows whether the hypothesis is supported or revised and how it transfers to other mutations. Show remaining credits and repeat. On submission, reveal aggregate sealed-test reconstruction metrics, baseline comparisons and independent notebook rubric. Never invent a contradiction to make the demonstration more dramatic.

The first phase is reconstruction of known experimental landscapes, not discovery of new causal facts. The second phase applies the validated strategy to BAP1 or other densely fitness-profiled proteins without molecular maps; predictions are hypotheses for future testing. The long-term goal remains scaling the depth of mechanistic biology to the breadth of functional genomics.

## 12. Primary sources and tools

- BroadBox design: https://sandboxes.broadinstitute.org/build/ and https://sandboxes.broadinstitute.org/approach/ (recorded measurements permitted; meaningful experimental budget and notebook-based reasoning are central design guidance).
- BRCA1 fitness: Findlay et al. (2018), https://pubmed.ncbi.nlm.nih.gov/30209399/ ; expanded cross-context SGE (2026), https://www.nature.com/articles/s41588-026-02832-3
- BRCA1 RING: Starita et al. (2015), https://pubmed.ncbi.nlm.nih.gov/25823446/
- BRCA1 BRCT interactions (2025): https://pmc.ncbi.nlm.nih.gov/articles/PMC12448885/
- KRAS abundance/binding/allostery: Weng et al. (2024), https://www.nature.com/articles/s41586-023-06954-0 ; oncogenic activity DMS: https://pubmed.ncbi.nlm.nih.gov/39484452/
- GCK activity: https://pubmed.ncbi.nlm.nih.gov/37101203/ ; abundance: https://pubmed.ncbi.nlm.nih.gov/38627865/
- PTEN/NUDT15 paired readouts: https://pmc.ncbi.nlm.nih.gov/articles/PMC8321532/
- BAP1 SGE: https://www.nature.com/articles/s41588-024-01799-3 (MaveDB experiment accession urn:mavedb:00000662)
- DDX3X: https://pubmed.ncbi.nlm.nih.gov/38057330/ ; RAD51C: https://pubmed.ncbi.nlm.nih.gov/39299233/ ; RAD51D: https://pubmed.ncbi.nlm.nih.gov/42967931/
- Data and tools: https://www.mavedb.org/ ; https://www.uniprot.org/ ; https://www.ebi.ac.uk/interpro/ ; https://www.rcsb.org/ ; https://alphafold.ebi.ac.uk/ ; https://pubmed.ncbi.nlm.nih.gov/ ; https://depmap.org/portal/ ; https://github.com/ncbi/MedCPT ; https://github.com/facebookresearch/esm ; https://github.com/Kuhlman-Lab/ThermoMPNN

These references establish candidate data resources, not a completed dataset audit. No datasets have been downloaded or joined, no model has been trained, and no benchmark results have been measured in preparing this specification.
