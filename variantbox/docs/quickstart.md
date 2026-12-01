# VariantBox run guide

The implemented task reconstructs KRAS activity and abundance from budgeted variant measurements. Use `variantbox` or `python -m variantbox` for the new task.

The KRAS bundle in this workspace is already ingested and frozen. Its 3,572 possible missense variants include 3,528 with at least one measured endpoint, giving 7,039 scored measurements before purchases. One credit buys one variant's available endpoints, including replicates. There are no free missense anchors and no permanently unbuyable set.

The maximum budget is 500 variants, with checkpoints at 0, 25, 50, 100, 250, and 500; early stopping is allowed. This is an operator-defined ceiling. The engine keeps its original MRAS-calibrated settings; that calibration tested budgets only through 250.

## Installation and source preparation

```bash
uv venv --python 3.11 .venv
uv pip install --python .venv/bin/python -e '.[test,sandbox,plot]'
```

On a fresh checkout, download and ingest both proteins:

```bash
.venv/bin/variantbox --config configs/mras_calibration.yaml fetch
.venv/bin/variantbox --config configs/mras_calibration.yaml ingest
.venv/bin/variantbox --config configs/mras_calibration.yaml calibrate
.venv/bin/variantbox fetch
.venv/bin/variantbox ingest
```

Ingestion refuses to overwrite a frozen bundle. Use new dataset IDs and output paths when creating a new benchmark version. Keep the committed KRAS settings for reproduction; changing calibration settings defines a different experiment.

Raw downloads, private measurements, ledgers, scoring thresholds, and ingestion audits live under `data/private/`. The agent sees only its public dataset directory, its own session credentials, and scoped oracle tools. Individual control values are private; synonymous medians are the only exposed control summaries. Scores retain the deposited standardized scale.

## Local lab and baseline agents

Start the server in one terminal:

```bash
.venv/bin/variantbox serve --port 8766
```

In another terminal, run the baselines:

```bash
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv/bin/variantbox benchmark --random-seeds 3
```

This provisions independent runs, executes each agent in a separate process using the HTTP API, freezes submissions, and performs operator-side evaluation. It makes no paid model calls. Results are written under `outputs/landscape/kras_landscape_v2/`.

For one run:

```bash
.venv/bin/variantbox provision --policy adaptive \
  --out outputs/landscape/kras_landscape_v2/adaptive.session.json
.venv/bin/variantbox run \
  --public data/public/kras_landscape_v2 \
  --session outputs/landscape/kras_landscape_v2/adaptive.session.json \
  --server-url http://127.0.0.1:8766 --policy adaptive
.venv/bin/variantbox evaluate --run-id RUN_ID
```

Replace `RUN_ID` with the provisioned ID. Session files are created with mode 0600 and are git-ignored. Choose a fresh session filename for each run. The agent's policy and seed must match the provisioned session. Runs can resume after interruption; a submitted run cannot reopen its budget.

The local HTTP workflow tests the tool boundary. A host process with unrestricted shell/filesystem access can still read host files. Use the deployment below for an external agent that has those capabilities.

## External agents through MCP

Provision a `llm` session and pass its credentials to the MCP adapter:

```bash
.venv/bin/variantbox provision --policy llm \
  --out outputs/landscape/kras_landscape_v2/agent.session.json
.venv/bin/variantbox mcp \
  --public data/public/kras_landscape_v2 \
  --session outputs/landscape/kras_landscape_v2/agent.session.json \
  --server-url http://127.0.0.1:8766
```

The adapter speaks stdio MCP. [The example MCP configuration](../configs/landscape_mcp.example.json) shows the command and arguments; replace its placeholder paths with absolute paths.

The tools are `describe_world`, `list_variants`, `get_budget`, `read_observations`, `read_notebook`, `append_notebook`, `purchase_variant`, `prediction_preview`, `simulate_measurement`, and `submit_shared_predictions`. The world description includes the typed notebook schema and field requirements. There is no tool to create another run, read another run, retrieve the answer key, or evaluate predictions.

The agent should submit shared zero-credit predictions, append a pre-registration, buy the registered variant, append a result-linked update, and submit the due checkpoints. It can stop early by writing a final interpretation and submitting final shared predictions. The shared engine uses only sequence features, permitted aggregate control medians, and the run's purchased measurements. No recommended-query ranking is supplied; agents choose from all available unpurchased substitutions.

## External model API integration

No built-in model runner is enabled. `variantbox run --policy llm` refuses before reading session credentials or contacting a model provider. A separate API will be supplied later; its model choice, request format, authentication, and compute limits are not assumed.

Use the authenticated lab and MCP bridge for integration. Agents can inspect selected current predictions and uncertainty, simulate agent-supplied hypothetical measurements without changing their real model, write notebook entries, and buy registered variants. The planning tools contain no recommended-query ranking. Independent local baseline policies still run without model calls.

See [the rules and harness contract](rules-and-harness.md) for access boundaries, state transitions, evaluation rules, and the division of responsibilities between the model API and the sandbox.

## Filesystem and network isolation with Docker

`Dockerfile` copies package source and dependency metadata. Private data, outputs, credentials, and operator documentation are excluded from the build context. The Compose agent mounts only the public bundle and one session file. Its internal network reaches the oracle but has no Internet egress. The oracle has no evaluator mount; the evaluator runs without a network.

Docker is not installed in the implementation environment, so this recipe has been inspected but not executed. The native HTTP/MCP workflows have been executed and tested.

First create the output directory, then start the oracle:

```bash
mkdir -p outputs/landscape/kras_landscape_v2
export LOCAL_UID=$(id -u) LOCAL_GID=$(id -g)
docker compose -f compose.yaml up --build -d oracle
docker compose -f compose.yaml exec oracle \
  python -m variantbox --config /run/config.yaml provision \
  --policy adaptive --out outputs/landscape/kras_landscape_v2/agent.session.json
docker compose -f compose.yaml run --rm agent
```

For evaluation:

```bash
docker compose -f compose.yaml run --rm evaluator --run-id RUN_ID
```

For an external MCP agent, provision with `--policy llm` and override the agent's command:

```bash
docker compose -f compose.yaml run --rm -T agent mcp \
  --public /public --session /run/session.json --server-url http://oracle:8766
```

The external agent process itself must also run with a restricted filesystem and network. Containerizing only its MCP adapter does not restrict a separate host agent's shell. The separate model API must be deployed outside the private oracle and evaluator; model execution is not enabled in this copy.

## Evaluation and observed baselines

Each checkpoint is scored on measurements for variants not purchased by that checkpoint. Later purchases do not change earlier masks. Early stops carry forward the contemporaneous predictions and reveal set. Predictions are required for unmeasured substitutions too, although those predictions cannot be scored.

Reports include per-endpoint Spearman, reduced/increased AUPRC and prevalence, MAE, residue-bootstrap intervals, counts, learning curves, and changes relative to the frozen zero-credit predictions rescored on the exact same remaining targets. Undefined metrics remain null. Macro averages require every endpoint to be defined.

Different policies leave different variants unbought, so their populations still differ. Matched comparisons reduce the denominator confound but do not remove it completely.

The following historical results used the original 250-credit v1 bundle. They do not measure performance at 500 credits. The v1 summaries are preserved under `reference_results/kras/`, and completed v1 run reports remain under `outputs/landscape/kras_landscape/`:

| Policy | Runs | Purchases | Final macro Spearman | Gain over zero-credit predictions on the same targets |
| --- | ---: | ---: | ---: | ---: |
| Static | 1 | 0 | 0.181 | 0.000 |
| Random | 3 | 250 | 0.457 ± 0.017 | 0.277 ± 0.012 |
| Diversity | 1 | 250 | 0.525 | 0.345 |
| Adaptive | 1 | 250 | 0.494 | 0.313 |

The ± values are sample standard deviations across random seeds. All six traces passed the ledger/notebook audit and exact shared-engine replay. These are initial baseline results; no LLM advantage or mechanistic discovery has been demonstrated. No engine or acquisition settings were tuned using these KRAS scores.

New v2 reports will use `outputs/landscape/kras_landscape_v2/`. No 500-credit benchmark has been run. Existing v1 reports remain under `outputs/landscape/kras_landscape/`. Preserved development provenance: `reference_results/mras/calibration.json`. Fresh calibration runs use `outputs/landscape/mras_calibration_v2/`. Notebook evaluation currently audits protocol integrity; it does not automatically grade the biological validity of prose.

## Tests

```bash
.venv/bin/python -m pytest -q
```

The new tests exercise source identity/reference validation, label-free public files, duplicate and invalid submissions, concurrent purchases across database connections, per-run credentials, missing endpoints, immutable checkpoints, early stopping, interrupted-run recovery, private threshold integrity, loss/gain metric orientation, engine replay, HTTP routes, and a real stdio MCP handshake/submission. This standalone project includes the landscape tests and Codex backend tests.

## Plot completed results

```bash
.venv/bin/variantbox plot
.venv/bin/variantbox evaluate --run-id RUN_ID
.venv/bin/variantbox plot --run-id RUN_ID
```

The first command plots the completed baselines; the last also includes an evaluated agent run. PNG, SVG, and curve-data JSON files are written under `outputs/landscape/kras_landscape_v2/plots/`. Incomplete runs cannot be plotted through this command. Random shading is one sample standard deviation across seeds, not a confidence interval.

To reproduce or plot the preserved 250-credit version, select `--config configs/kras_landscape_v1.yaml` before the command. The new v2 output directory starts empty, so `plot` needs completed v2 baseline runs first.
