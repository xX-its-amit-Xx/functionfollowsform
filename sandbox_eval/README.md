# sandbox_eval

Evaluation harness for the MechanismBox sandbox. Standard library only.

```
evaluation/molecular.py       primary WHY: macro per-assay Spearman on sealed molecular readouts
evaluation/credit_curve.py    experimental efficiency: 0/2/5/10 credit curve and policy comparison
evaluation/stage1.py          WHICH (secondary): lethal ranking, macro per-gene AUPRC
evaluation/stage2.py          WHICH (secondary): LFC regression, macro per-protein Spearman
evaluation/stage3.py          mechanism classification, macro F1 over supported classes
evaluation/validate_trace.py  ledger, budget, preregistration, sealed-pair leakage
evaluation/score_notebook.py  notebook rubric, five criteria, 0-2 each
evaluation/common.py          metric primitives and CSV validation
preparation/                  adapter for public LFC tables
examples/                     synthetic fixtures; software tests, no biological results
tests/                        28 unit tests, no dependencies
run_example.py                runs the whole suite on any operating system
scripts/                      Windows PowerShell wrappers
```

Quick start:

```
python run_example.py
python -m unittest discover -s tests
```

See the top-level README of the evaluation package for CSV schemas and metric
definitions.

Do not commit sealed labels, oracle values, private truth tables, API keys or
generated outputs. `outputs/`, `data/private/`, `private/` and `.env` are ignored.

## Real data

`ingest/hanna_be_screens.py` reads the Hanna et al. 2021 base editor screen
tables. `ingest/build_benchmark.py` partitions them by residue group and writes
the agent-visible and sealed halves into separate directories, then audits the
separation.

```
python ingest/hanna_be_screens.py --input <tsv directory> --output-directory data/interim
python ingest/build_benchmark.py --variants data/interim/variants.csv --output-directory data
```

Only `data/public/` may be mounted into the agent runtime. `data/private/` holds
the oracle and sealed test values and is covered by `.gitignore`.
