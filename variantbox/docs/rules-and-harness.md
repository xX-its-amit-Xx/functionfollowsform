# VariantBox: rules and harness contract

Status: the laboratory, ledger, notebook, shared prediction engine, private evaluator, and neutral MCP tools are implemented. Model execution through the built-in CLI is disabled. A separately supplied model API will be connected later; no model API protocol or credentials are assumed here.

This is an operator document. It contains evaluation details and must not be included in the agent's public bundle. Agent instructions must be prepared separately from the operator's chat, development notes, baseline results, and source data.

## Scientific task

Choose experimental measurements that help reconstruct the effects of all single missense substitutions in a protein. Agents design their own acquisition strategies. The rules prescribe no preferred mutations, amino acids, spatial sampling pattern, or biological conclusion. Researcher examples and expected outcomes are not instructions, rewards, or query-ranking rules.

The initial track holds the prediction engine fixed across agents, so measured performance isolates experiment selection conditional on that engine. The existing Bayesian sequence model uses public sequence features and a substitution-matrix prior; these are declared modeling assumptions, not hidden assay labels. An agent-built predictor would be a separate track.

## Frozen environment and budgets

- Reference protein: KRAS, 188 residues, 3,572 possible missense substitutions.
- Purchasable variants: 3,528 with at least one recorded endpoint. There are 7,039 recorded activity/abundance measurements in total.
- Experimental budget: up to 500 unique variants. One credit reveals one variant's available endpoints and replicates.
- Repeated requests for the same purchased variant are cached and free. Invalid or entirely unmeasured requests spend no credit.
- Missing endpoints remain unmeasured. No invented labels or free missense anchors.
- Prediction checkpoints: 0, 25, 50, 100, 250, and 500 purchases. Early stopping is allowed.
- Require predictions for every variant in both endpoints: 7,144 finite, unique prediction rows per snapshot.
- Model tokens, model calls, wall-clock time, and experimental credits are separate budgets. The future model API integration must declare and record its compute limits before comparisons.

## What the agent may see

The frozen public sequence, all variant identities, assay descriptions, measurement availability, declared aggregate control references, and its own run's purchased results and notebook. It may inspect current model predictions and model uncertainty for any selected variants or positions.

The model has no access to raw assay tables, unseen results, private thresholds, other runs, benchmark plots, source-table retrieval, evaluator feedback during a run, operator notes, or researcher strategy suggestions. The permitted information sources and exact instructions must be logged and fixed before a scored run.

Public protein identity and public literature can be present in a language model's pretraining. Hiding files does not certify absence of memorization; the zero-credit baseline does not prove it either. Any allowed external sources or pretrained predictors must be declared.

## Scientific workflow

1. Inspect the public world and submit zero-credit predictions before buying a result.
2. Freely inspect current predictions, uncertainty, and purchased evidence. Form hypotheses and compare possible experiments.
3. Optionally simulate consequences of **agent-supplied hypothetical outcomes** using the shared model. Simulations contain no new empirical evidence, consume no experimental credit, and never update the real posterior.
4. Before a purchase, record the exact variant, numerical expectations for each assay, a short research rationale, an alternative explanation, and what other predictions the experiment could change. No particular scientific hypothesis is required.
5. Purchase the registered variant. The oracle returns an event ID and only that variant's available measurements.
6. Append a post-result entry citing that event, summarizing the result and stating a revision. Then update the shared model using the actual purchased result.
7. Freeze full predictions at required checkpoints before proceeding.
8. Append a final interpretation and submit final predictions. The notebook and submissions then remain frozen.

Notebook requirements capture concise scientific decisions; they do not require disclosure of private chain-of-thought.

## Tool interface

| Tool | Experimental cost | Information or action |
| --- | ---: | --- |
| `describe_world` | 0 | Public reference, assay metadata, and notebook schema |
| `list_variants` | 0 | Paginated variant identities and available assays |
| `get_budget` | 0 | This run's state, credits, and due checkpoints |
| `read_observations` | 0 | Only this run's already purchased results |
| `read_notebook` | 0 | This run's append-only notebook |
| `prediction_preview` | 0 | Requested predictions and posterior uncertainty; filter by variants or positions; no recommended-query ranking |
| `simulate_measurement` | 0 | Consequences of supplied hypothetical outcomes on requested target predictions; explicitly not a measurement |
| `append_notebook` | 0 | Initial, pre, post, or final entry under server validation |
| `purchase_variant` | 1 for a new variant | Execute exactly the registered experiment |
| `submit_shared_predictions` | 0 | Freeze the shared engine's complete checkpoint or final prediction table; no accuracy feedback |

The agent can take multiple free planning steps before choosing a purchase. These tools do not decide its acquisition strategy. Hypothetical calculations cannot produce an observation event or satisfy the post-result protocol.

## Harness components

```mermaid
flowchart LR
    A[Future model API] <--> H[Neutral tool loop]
    H <--> P[Public world and per-run prediction model]
    H <--> O[Private oracle and credit ledger]
    H --> S[Frozen submissions]
    S --> E[Private evaluator and reports]
```

1. **Public world / planning layer:** `planning.py` and `mcp.py` load only the public bundle and the current run's purchased observations. They expose inspection and hypothetical calculations.
2. **Agent controller:** the future API adapter will repeatedly send permitted context and tool definitions to the model, dispatch an allowed tool call, and return its result. The API chooses the model and reasoning settings; the harness controls access, credits, state transitions, and logging. This adapter is not connected yet.
3. **Laboratory:** `lab.py` owns the hidden measurement store, per-run reveal cache, atomic SQLite ledger, notebook validation, and immutable submissions.
4. **Transport:** `api.py` supplies authenticated HTTP for laboratory operations. A run token is scoped to one run. Run creation uses a separate operator token that is never given to the model. The MCP bridge adds the public-world and planning tools; these are not all raw HTTP endpoints.
5. **Prediction engine:** `engine.py` updates only from purchased results. Every acquisition strategy in the initial track shares its frozen features and hyperparameters.
6. **Evaluator:** `evaluate.py` reads ground truth privately after final submission and checks the ledger, notebook ordering, hashes, masks, and shared-engine replay. `plotting.py` and `reporting.py` produce operator reports.

Server states are `INITIALIZED → INITIAL_PREDICTIONS → PRE_REGISTERED → OBSERVED → UPDATED`, repeating the experiment cycle until `SUBMITTED → SCORED`. Free planning does not consume experiments or advance this state machine.

## Scoring rules

Score experimentally measured variants not purchased **by that checkpoint**. Later purchases do not alter earlier masks. Unmeasured variants cannot be scored. Buying every measured variant would leave no evaluation targets and produce undefined metrics.

Report per-assay and macro Spearman correlation, reduced/increased AUPRC with prevalence, MAE, target counts, and uncertainty intervals. Also rescore the frozen zero-credit predictions on each checkpoint's exact remaining targets and report the change. Different strategies still leave different target identities; disclose this comparison limitation.

Evaluation is post-submission and outside the agent tool interface. No points are assigned for following a preferred sampling pattern. Notebook validity is an audit of protocol compliance, not proof of a biological mechanism.

## Multiple runs and separation

Every independent run starts with zero purchased observations and a separate notebook, token, and budget. No cross-run results or researcher feedback are injected into a scored agent. Development across episodes belongs on MRAS or another declared development protein. Freeze the agent/model configuration before evaluating KRAS; do not improve a policy using KRAS evaluation scores and then call those scores untouched test results.

The partial Codex and Anthropic pilots are preserved as historical interrupted runs and are excluded from completed-agent comparisons. Neither is resumed automatically.

An HTTP process alone is not filesystem isolation. External agents with code execution need a separate filesystem and network boundary that exposes only their public bundle, their own workspace, and scoped tools. The Docker recipe is provided but has not been executed in this environment. No external agent deployment or separate model API is currently active.

## Budget version history

The active `kras_landscape_v2` bundle has a 500-purchase ceiling, leaving 3,028 measured variants unpurchased if the full budget is used. It permits early stopping. Version 1 and its 250-credit results remain frozen under their original paths; `configs/kras_landscape_v1.yaml` selects that version. The larger ceiling was requested after the v1 results were inspected and has not been newly calibrated. No additional agent executions were started for this change.
