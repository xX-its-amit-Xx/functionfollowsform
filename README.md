# FunctionFollowsForm

Two halves of one project, by two workstreams:

- **the sandbox** an agent runs inside, built on BroadBox (`sandboxes/`), and
- **the evaluation harness** that scores a run (`sandbox_eval/`).

The question both serve: given a protein's fitness landscape and a small experimental budget, an
AI scientist has to work out **why** deleterious mutations compromise the cell, not just which ones do.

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

The harness is independent of BroadBox and needs no third-party packages, no GPU and no network.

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

---

# The BroadBox sandbox

A BroadBox science sandbox asking: **given one protein, which amino-acid changes kill the cell, and why?**

Built for the BroadBox Science Hackathon, Broad Institute, 1-2 December 2026.

## Read these first, in this order

| File | What it holds |
|---|---|
| `STATE.md` | the operational now: what exists, what is running, what is blocked |
| `DECISIONS.md` | every design decision, dated, with what was rejected and why. **The single source of truth for the design.** Append-only; reserved id blocks per contributor |
| `BOX_DESIGN.md` | how the design maps onto BroadBox's own features |
| `CONTRIBUTING.md` | how to add a ground truth without a merge conflict |
| `HUMAN_ATTENTION.md` | where a person's time is worth most, and the standing checks |

**Live dashboard**: https://ffff-dev-dashboard.ashenoy000.workers.dev - every decision, research unit,
case study, baseline run and agent notebook, generated from this repository.

## The three tasks, per protein

1. **Binary**: for every amino-acid change, fatal or not (0 or 1). A change is fatal if its mean log
   fold change (LFC) is below the 5th percentile of the screen's own non-targeting control guides.
2. **Continuous**: the predicted LFC for every change.
3. **Mechanism**: how that change kills, in the named cell line, as a causal chain down to molecules.

Scored per protein, never pooled across proteins, and **task 1 is scored on missense changes
separately from stop-gain changes**. Pooling lets an agent score by recognising which genes are
essential, which no experiment informs (`DECISIONS.md` D-013, D-023, D-024).

## The sandboxes

| Folder | State |
|---|---|
|  `sandboxes/ffff-proto2/` (mirror, no hidden answers) | **current**. Per-protein, residue-level hold-out. `broadbox check`: 0 hard failures |
|  `sandboxes/ffff-proto/` (mirror) | first design, kept for comparison. Held out whole genes, which an agent beat by recall alone |

Run one: `cd starter/sandboxes/ffff-proto2 && uv run broadbox check`, then `uv run broadbox serve`.
`starter/` itself is a clone of <https://github.com/kev489/broadbox-starter> and is not ours to version;
only our own sandboxes are tracked. **Hidden answers (`private/`) are deliberately not in git** - they
reach the organizers as the private archive from `broadbox pack`.

## Data

Public only, in this repository: Hanna et al. 2021 base-editing screens, Zenodo dataset 4, CC BY 4.0.
39 of 47 genes; five cell lines (HAP1, MELJUSO, OVCAR8, HA1E, A375); 3,650 distinct changes.

Two limits a reader must know before using any number here:
- **84% of held-out labels rest on a single guide.** Requiring two or more guides raises the physics
  baseline's MCC from 0.120 to 0.298 on identical features. Label noise, not the features, is the ceiling.
- **Our cytosine base editors reach only 26 of the 380 possible amino-acid substitutions.** Charge
  flips exist solely as E->K; G->W is absent entirely. `analysis/codon_reach.py` derives this from the
  genetic code, and the count measured in the data agrees to within one pair.

## Where the numbers come from

Every figure on the dashboard is generated from a file in this repository by a script kept beside it:

| Script | Produces |
|---|---|
| `dashboard/build_status.py` | the dashboard's data, from every folder below |
| `analysis/codon_reach.py` | which substitutions each mutagenesis chemistry can reach |
| `groundtruth/validate.py` | refuses a ground-truth record that breaks the schema |
| `casestudies/log_case.py` | refuses a case study that breaks the schema |
| `research/*.json` | one research unit each: claims, terms, verbatim excerpts, sources with read tags |

## Conventions an agent or collaborator must follow

- **Every claim carries how its source was read**: `FULL`, `PART`, `SCAN`, `ABSTRACT`, `SUMMARY`,
  `SECONDHAND`, `NOT-OPENED`. Quote verbatim only from `FULL` or `PART`.
- **State the measure with every number, above all a zero.**
- **Before trusting a group difference, list what else differs between the groups.** Stop-gain changes
  have confounded three separate results in this project (`DECISIONS.md` D-024).
- **Four genes are not numbered against the UniProt canonical sequence**: BRCA1 `P38398-7`,
  HNRNPU `Q00839-2`, NF1 `P21359-2`, PELP1 `ENSP00000301396`. A position without its sequence id is
  ambiguous.
- **A computed label is marked computed, never observed.**
