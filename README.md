# FunctionFollowsForm

MechanismBox is an agent sandbox for mechanistic discovery. An AI scientist is given
a protein's fitness landscape and a small experimental budget, and has to work out
*why* deleterious mutations compromise the cell, not just which ones do.

## Evaluation

The evaluation harness lives in [`sandbox_eval/`](sandbox_eval/). It scores an agent
run on reconstruction of held-out molecular readouts, on how efficiently it spent its
experimental credits against random and no-oracle baselines, and on the quality of its
laboratory notebook, alongside the secondary fitness-prediction tracks. It also ingests
the public base editor screens into canonical records and partitions them by residue
group, so the answers an agent is asked to predict are held in a separate private store
that is never mounted into the agent runtime.

The contents (which residues are held out, the split seed, and
the sealed values themselves) are deliberately not documented here or anywhere else in
this repository. Publishing them would let an agent, or a person tuning one, read the
answers off the benchmark instead of discovering them (no cheating!).

## Layout

```
sandbox_eval/        evaluation harness, ingestion, partitioning, tests
sandbox_eval/README.md   metric definitions and CSV schemas
```

## Running it

```bash
python sandbox_eval/run_example.py              # synthetic fixtures, end to end
python -m unittest discover -s sandbox_eval/tests
```

No third-party packages, no GPU, no network access.

## Status

The harness is complete but the real benchmark is not yet built. The
base editor screens ingested so far carry cell fitness only, with no paired molecular
readout, so the primary discovery metric cannot be scored on them yet. See PR #1 for
the current data assessment.
