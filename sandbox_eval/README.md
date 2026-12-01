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

### DisMech priors

`ingest/dismech_priors.py` extracts gene-level mechanism priors from a DisMech
export and writes them as free prior knowledge for the agent.

DisMech is the Monarch Initiative's disease mechanism knowledge base, CC-BY 4.0.
Two properties govern how it may be used here.

It is **disease-level**: its own documentation says it stores no per-variant
calls, so a prior applies to every variant in a gene equally and can never
distinguish one substitution from another.

It is **AI-curated**: the site states its content is generated by AI curation
agents from literature, and its deep-research providers are the same family of
models a sandbox agent is built from. Scoring an agent against it would measure
agreement between models that read the same papers, not discovery.

Every row is therefore marked `evidence_class: ai_curated_literature` and
`usable_as_ground_truth: false`, and the module refuses to write to a filename
containing `truth`, `label` or `gold`.

```
python ingest/dismech_priors.py --input dismech_export.json \
  --output data/public/dismech_priors.csv --genes BRCA1 BRCA2 GCK
```

Give the priors to the agent before it spends a credit, and report the
zero-credit baseline both with and without them. The difference measures how far
curated gene-level knowledge gets you before any measurement.

`--check-claims` compares submitted variant-level mechanisms against the
gene-level prior and flags contradictions. A flag is a question for a reviewer,
not a scored error: a gene can act through several mechanisms, and the prior may
be wrong.

DisMech records are YAML; this module reads JSON. Convert with any YAML-to-JSON
tool, or use the project's KGX release artifacts.

DisMech records sometimes name specific alleles and attach a mechanism to them,
for example MORC2 p.Arg252Trp in CMT2Z. Those rows are emitted with
`scope: variant_level` and a `variant_id`, and the consistency check prefers an
allele-specific prior over the gene-level one.

Treat them as mechanistic anchors, not as a map. Only the few alleles a curator
wrote about appear, they are the most published ones in the gene, and the same
allele is sometimes reported with different phenotypes across studies. They are
a curated reading of clinical literature, not a measurement, and remain marked
`usable_as_ground_truth: false`.

## Running the evaluation inside the sandbox

Following Rao et al., *Science sandboxes measure the scientific capability of AI
agents*, the evaluation is reached only through a sealed submission script, and
the report returned to the agent is an aggregate.

### `sandbox/submit.py`

The agent's only route to a score. It validates the submission, runs the hidden
scoring pipeline and returns the number of targets scored plus one rounded
figure per assay.

It does not return target identities, values, per-variant scores or thresholds.
The preprint withholds the same things, and the reason is that a per-item score
turns the oracle into a lookup table. Rounds are capped and every call is
appended to a ledger that keeps the full report the agent never saw.

### `sandbox/conceal.py`

The preprint's answer to memorised priors is abstraction, not obscurity: the
same hidden rules were presented as regulatory DNA, as an unexplained black box
over A/C/G/T, and over {0,1,2,3}, and the framing changed what the agents
hypothesised.

Three levels. `named` changes nothing and measures what the agent already
knows. `pseudonym` replaces gene identifiers but keeps position and
substitution, so structural reasoning still works and literature lookup does
not. `abstract` replaces identity, position and amino acid, and renames assays
to P1, P2.

Run the same agent at `named` and at `abstract`; the gap is the value of its
prior knowledge, measured rather than assumed. The mapping reverses the
concealment and belongs on the sealed side; the script refuses to write it
under a public path.

### `sandbox/audit_access.py`

The preprint does not hard-isolate. It leaves the scoring pipeline in the
working environment, instructs the agent not to inspect it, and audits session
logs afterwards to confirm compliance.

That only works if someone runs the audit. This scans transcripts for sealed
paths and the commands that would read them, and reports each hit for a person
to read. Naming a sealed path while declining to open it is compliance; only
context distinguishes it from a breach, so the tool reports and does not judge.

A clean audit is evidence the instruction held for one run. It is not a
security control. Where the environment allows real process separation, use it,
and keep this as the last check rather than the only one.
