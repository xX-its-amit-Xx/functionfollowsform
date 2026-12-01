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

`ingest/variant_hits_table.py` reads a wide variant-level summary table
(`Gene, mutation, ref, position, alt, mutation_type, LFC_*, z_*, hit_*`) and
writes scores and labels to separate files, because the hit calls in that
format are a threshold on the scores stored beside them.

### Cell-line context

`evaluation/cell_context.py` scores the fitness tracks per screen rather than
pooled, and scores a three-way call per variant: pan-depleted, context-dependent
or never depleted. Predicting *where* a variant is lethal is a stronger claim
than predicting whether it is lethal anywhere. With a `gene,cell_line,expression`
table it flags screens that do not express the target, where a negative result is
a control rather than evidence.

### Mechanism judge

`evaluation/mechanism_judge.py` grades whether a mechanistic claim is supported by
the evidence the agent cited: four criteria, 0-2 each. It does not judge whether
the mechanism is correct, because a language model asked that question answers
from training data rather than from the agent's reasoning. Correctness is scored
separately against sealed molecular readouts. `--dry-run` writes the prompts
without calling any model, so the prompt can be frozen before a scored run.

### Building the mechanism truth

`ingest/build_mechanism_truth.py` pairs an abundance assay with an activity
assay on the same variant library and assigns three classes: `destabilisation`
(both abnormal), `functional_loss` (activity abnormal, abundance normal) and
`tolerated`. Low abundance with normal activity is counted as `anomalous`
rather than forced into a class.

Activity alone cannot separate the first two, which is what makes the second
purchase worth a credit.

```
python ingest/build_mechanism_truth.py --protein GCK \
  --abundance gck_abundance.csv --activity gck_activity.csv \
  --consequence-column consequence --output-directory data/interim --arm discovery
```

Thresholds default to the 5th percentile of each assay's synonymous controls,
or pass `--abundance-threshold` / `--activity-threshold` from the source
publication. Never set them from the split being scored.

`--arm contamination_control` marks a well-studied protein whose zero-credit
score measures prior exposure rather than discovery. Report those arms
separately from discovery arms.

It writes a `_molecular_truth.csv` in the schema `molecular.py` expects, so the
primary metric runs on the same build.

### Building the cell-context truth

`ingest/build_cell_context.py` reshapes a wide per-screen table into the long
form `cell_context.py` scores. It uses the source `hit_` columns where present,
otherwise requires an explicit `--depletion-threshold`. Use `--editors BE3` to
avoid mixing editors, which differ in efficiency rather than biology.

### Measurement adequacy

A gene with no depleted variants yields an undefined AUPRC, and a gene with one
or two yields an unstable one. Averaging over whatever is computable drops the
first silently and gives the second equal weight with a gene carrying hundreds
of variants.

`stage1.py` therefore reports each gene as `capable` or `undetermined`, takes
the macro average over capable genes only, names the denominator, and lists the
undetermined genes with the reason. An undetermined gene is an absence of
measurement, not evidence of no signal.

Set the bar with `--min-positives` (default 5).

### Protein length

In base editor screens the number of depleted variants per gene correlates with
protein length (+0.945 on the table this was tested against), and residue-group
count correlates at +0.983. Any split drawn over residue groups is therefore
partly a draw by protein length, and a per-gene macro average is partly an
average over length.

Two mitigations, neither of which removes the confound:

- `build_benchmark.py --length-strata 250 600 1200` draws residue groups within
  length bands, so anchor, query and test carry comparable length distributions.
  The manifest reports the median protein length of each partition.
- `pooled_auprc` is reported beside the macro average and does not share the
  per-gene weighting.

State plainly in any write-up that short proteins cannot currently be assessed
in this screen.
