# FunctionFollowsForm

Two halves of one project, by two workstreams (now joined by `variantbox/` and `knowledge/` — see [`INTEGRATION.md`](INTEGRATION.md) and [`BRAIN.md`](BRAIN.md), and run `python -P check_all.py` to verify all four workstreams at once):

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
| `STATE.md` | an append-only log, newest lines LAST. Read the end, not the start: an early line may have been superseded by a later one |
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

Five boxes ship here. **`ffff-proto5` is the one to run**; the earlier four are kept because the
comparison between them is itself a result, and `DECISIONS.md` traces what each one changed and why.

| Folder | Build script | `broadbox check` | What it is |
|---|---|---|---|
| `sandboxes/ffff-proto5/` | `research/u34_build5.py` | 0 hard failures, 0 errors | **current.** Three-valued labels (fatal / tolerated / **undetermined**), a priced 13-item evidence menu, a custom oracle over four private tables, real BRCA1 and HNRNPU assay data. Targets BRCA1, HNRNPU, MED12 |
| `sandboxes/ffff-proto4/` | **none of its own — see below** | 0 hard failures, 0 errors | the box submitted to the hackathon. Adds a structured mechanism stage wired to an external judge. Targets HNRNPU, MED12, NFE2L2 |
| `sandboxes/ffff-proto3/` | `research/u31_build3.py` | 0 hard failures, 0 errors | adds the `web` / `no_web` variants, internet **on** by default with the leak declared |
| `sandboxes/ffff-proto2/` | `research/u20_build2.py` | 0 hard failures | first per-protein design: residue-level hold-out, task 1 scored on missense separately from stop-gains. Targets HNRNPU, KPNB1, SF3B1 |
| `sandboxes/ffff-proto/` | `research/u16_build.py` | 0 hard failures | the first design, kept as the counter-example: it held out whole **genes**, so an agent beat it by recalling which genes are essential (`DECISIONS.md` D-013) |

**`ffff-proto4` has no build script of its own, and this is the one thing a newcomer cannot guess.**
It reuses `ffff-proto3`'s `private/` folder byte for byte, because the two differ only in their
public stage-3 definition. To build it you build proto3 and copy the folder across — the exact
commands are step 3b of `RUNNING.md`. A clean clone with `private/` missing gives three hard
failures naming the absent case files, which is the symptom, not a broken box.

See **`RUNNING.md`** for the five-minute path from a fresh clone to an agent running in the box.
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

---

# The knowledge layer and prediction harness

Amit 
Aleena
Hoang
Patrick
Yoochan

## Usage

> **Note:** `agent.py`, `ui.py` and `prepare_screen.py` below were upstream scratchpad drivers in the knowledge-layer author's local repo (`ai-coscientist`) and are not tracked in this merged repository; their precomputed QC summary is committed at `knowledge/evidence/hanna2021_measured_qc.json`, and the runnable modules in this repository are `src/mechanismbox/` (`tests/test_knowledge.py`, `tests/test_episode.py`, and `python -m mechanismbox.cli`).

    uv run --env-file .env agent.py <table-file> "<question>"   # upstream scratchpad CLI (not in repo)
    uv run --env-file .env ui.py                                  # upstream local UI (not in repo)

## Screen data

`prepare_screen.py` turns the raw read counts of the Hanna et al. 2021 CRISPR base-editor ClinVar
screen (Cell 184:1064-1080, doi 10.1016/j.cell.2021.01.012, PMID 33606977) into a labelled fate
table. It is the held-out answer key for variant-fate prediction, not a model.

    uv run python -I prepare_screen.py data/raw/hanna2021/mmc6_TableS6_clinvar.xlsx

Outputs, all under the gitignored `data/processed/`:

| File | Contents |
|---|---|
| `variant_fates.parquet` | 616,734 rows: 68,526 sgRNAs x 3 screen arms x 3 conditions, 55 columns |
| `variant_fates_sample.csv` | the first 200 attributable rows, for eyeballing |
| `manifest.json` | source URL, sha256, accessed date, sheets, row counts, threshold, control rule, QC block, output checksums |

How a row is labelled:

- `lfc` is the mean over three replicates of log2(CPM + 1) in the treated sample minus the same
  quantity in the pDNA pool. Per-replicate values stay in `lfc_rep_a/b/c`.
- `z` standardises `lfc` against the negative-control guides of the same
  (editor, cell line, condition) arm. Negative controls are the 982 guides whose `Type` in the
  library annotation is `Intergenic control` or `Non-targeting control`.
- `fate` is `died` at `z <= -2`, `grew_better` at `z >= +2`, `unchanged` in between. The threshold
  is `T_ZSCORE` at the top of the script; `lfc` and `z` are both in the table, so a different
  threshold needs no rerun of the counts.
- `protein_position`, `aa_ref` and `aa_alt` are the one residue the edit changes, recovered from
  the `Codons` pair with the standard genetic code. VEP reports the whole codon context, so its
  own `Amino acids` field reads `DA/NA` for a guide that changes only D to N; that raw string
  stays in `amino_acids_raw` and `protein_position_raw`. The derived values agree with VEP on all
  5,990 attributable guides VEP itself annotates as a one-residue substitution and all 3,592 it
  annotates as one-residue synonymous.
- `attributable` is true when the guide's single predicted edit is one named ClinVar allele: an
  editable C (positions 4-8 of the sgRNA, not preceded by G) carrying a ClinVar SNP, with zero
  other editable C in the window. 20,849 guides qualify, covering 16,916 distinct ClinVar
  variants. Non-attributable rows are kept with `attributable = false`.

Caveats carried in the data, not smoothed away:

- The `wtCas9` arm is a gene-knockout counterscreen, not a variant readout. Its `fate` labels
  describe loss of the gene, so a variant-level benchmark should use `editor == "BE3"`.
- `qc_pass` records the paper's own screen filters (at most 5 perfect-match off-target sites,
  pDNA log-normalised reads within 3 SD of the arm mean). Rows are flagged, never dropped.
- 3,213 variants carry more than one attributable guide; those guides agree on `fate` for
  92.6-93.4% of variants in the BE3 arms. A variant-level key needs an explicit rule for the rest.
- Replicates in the BE3 HT29 cisplatin arm correlate at r = 0.65-0.70 on LFC, below the paper's
  stated r > 0.84. See the QC block in `manifest.json`.

## Knowledge layer

`knowledge/priors/*.json` holds 25 distilled priors that get injected into an agent's context
before it enters a budgeted variant-effect sandbox, so it arrives knowing what to look for, what
to distrust and what not to spend a credit on. They are mined from Hanna et al. 2021, from the
MechanismBox spec, and from our own measurements in `knowledge/evidence/hanna2021_measured_qc.json`.

A prior earns a record only if it would change what the agent *does*. Every record carries an
imperative `action`, a `scope` so irrelevant priors can be filtered out, `evidence` whose
provenance is marked `measured_by_us`, `reported_by_authors` or `reasoned`, a `citation`, a
`confidence` and a one-line `transferable` verdict. The loader refuses a file whose evidence is
all `reasoned` while claiming `high` confidence, so the honesty rule is a schema check rather
than a style note.

| Group | Priors | Covers |
|---|---|---|
| `measurement_artifacts` | 6 | how the instrument lies: editing efficiency, bystanders, arm reliability, where zero sits, missing annotations |
| `biological_priors` | 7 | what biology predicts for free: consequence class, pathway, background genotype, expression, domain and interface structure |
| `experiment_selection` | 6 | how to spend a credit: the intermediate band, positive selection, which axis to vary, saturation, the counterscreen |
| `inference_discipline` | 6 | how to reason from a result: prior vs posterior labels, baselines, causality, the majority-class floor |

`src/mechanismbox/knowledge.py` loads and validates them with pydantic and exposes three
functions: `load_priors()`, `select(context, limit=7)` and `render(priors)`. `select` ranks on tag
overlap first, then decision match, then confidence and transferability, and caps at 7 priors
(hard ceiling 12) because a drowned agent is the failure mode the layer exists to prevent.
`render` is budgeted at 4,000 characters, about 1,000 tokens at four characters per token, and
enforces the budget itself by dropping the lowest-ranked priors with a note. Over all 1,260
contexts the two builders can produce, `select` plus `render` costs 2,746-3,326 characters
(median 3,062), an estimated 687-832 tokens. The character count is exact and the token figure
is not: ids like `BP-consequence-class-first` and figures like `r = 0.89-0.96` tokenize worse
than prose, so four characters per token is a floor, which is why the budget keeps 17% headroom
rather than being set at the measured maximum.

A policy consumes it in one line, with no edit to the policy module:

    from mechanismbox import knowledge
    priors = knowledge.brief(knowledge.context_for_purchase(
        assay_id=spec.assay_id,
        cell_support=engine.cell_support(spec.variant_id, spec.assay_id),
        credits_remaining=oracle.get_budget(run_id).remaining,
    ))

`context_for_observation(assay_id=..., fate=..., z=...)` swaps the purchase priors for the ones
about reading a revealed result. Tests:

    PYTHONPATH=src python -P tests/test_knowledge.py

## Budgeted discovery episode

`src/mechanismbox/{dataset,splits,oracle,policies,run,cli}.py` run one episode of budgeted
discovery on the BRCA1/BRCA2 missense slice and emit exactly the artifacts the teammate's
`sandbox_eval` harness consumes. Nothing here computes the primary metric: `cli.py` shells out to
`evaluation/molecular.py`, `evaluation/credit_curve.py` and `evaluation/validate_trace.py`.

    PYTHONPATH=src python -P -m mechanismbox.cli dataset
    PYTHONPATH=src python -P -m mechanismbox.cli split --seed 1
    PYTHONPATH=src python -P -m mechanismbox.cli run --policy priors --seed 1
    PYTHONPATH=src python -P -m mechanismbox.cli compare --seeds 1,2,3,4,5
    PYTHONPATH=src python -P tests/test_episode.py        # 43 checks (uses synthetic slice when TSV is absent)

The evaluator's location comes from `--eval-dir` or `$SANDBOX_EVAL`.

The mapping, fixed in `dataset.py`: `variant_id` is `<GENE>:p.<mutation>`, `assay_id` is one of the
six screen arms, `score` is `z_<arm>`, `disrupted` is `hit_<arm>`, `score_direction` is
`lower_is_disrupted`, and `variant_class` is the gene. The gene, rather than the fixture's
`depleted`/`tolerated`, because a class defined by thresholding the truth score stratifies the
metric by the answer. The slice is 332 variants and 1,992 cells, of which 1,986 are measured; the
six empty cells stay missing.

`splits.py` partitions by contiguous 25-residue block within each gene, never by variant: 154
non-empty blocks fill a 30/40/30 quota over pairs to within one point. The block size is the whole
design. A neighbourhood estimator reaches Spearman +0.24 against held-out z when neighbours at any
distance are visible and -0.02 when neighbours closer than 25 residues are hidden, so almost all
of the free positional signal is the immediate neighbour and the block assignment removes it. A
block carries all six of its arms, so a sealed variant is observable in no arm and a credit can
only sharpen the regional and substitution-class structure the engine infers.

`policies.py` holds one engine, which blends a shrunk ref-residue class mean with a 400-residue
distance-weighted neighbourhood 0.6/0.4. Sealed values cannot reach it: its only argument is a
`PublicView` that stores sealed pairs as identities, raises on `reveal()` of one, and re-checks the
sealed set on every fit, so a value smuggled past `reveal` fails the next fit instead of passing
quietly. `run.py` owns the loop, the budget, the preregistration and the checkpoints, so a policy
is a `choose` and a `read` and an LLM policy replaces `choose` alone.

Measured over 40 split seeds, 160 episodes, every trace valid and no sealed pair touched:

| policy | c0 | c2 | c5 | c10 | curve area | AUPRC@10 | vs random (paired) |
|---|---|---|---|---|---|---|---|
| `no_oracle` | +0.1618 | +0.1618 | +0.1618 | +0.1618 | +0.1618 | 0.4688 | -0.0051 |
| `random` | +0.1618 | +0.1631 | +0.1651 | +0.1668 | +0.1647 | 0.4713 | 0 |
| `diversity` | +0.1618 | +0.1613 | +0.1637 | +0.1648 | +0.1632 | 0.4698 | -0.0021 |
| `priors` | +0.1618 | +0.1654 | +0.1678 | +0.1724 | +0.1677 | 0.4744 | **+0.0055** |

`priors` beats the random baseline by +0.0055 macro per-assay Spearman, winning on 22 of 40 seeds.
The paired gap has sd 0.0195 across seeds, so the gain is 0.28 of its own seed-to-seed spread and
about 1.8 standard errors of its mean. It is a real but small effect, and it is swamped by the
split-to-split spread of the level itself (sd 0.0977, range -0.029 to +0.372), which is why the
policies are compared paired within seed and never on their absolute level.

Credits are in the saturated regime, measured rather than asserted. The median sealed variant
already has 52-62 observation-units of free anchor evidence behind it, and revealing the entire
792-pair query pool only raises that to about 90. The metric as a function of budget, mean over
five seeds with the `priors` rule:

| credits | 0 | 2 | 5 | 10 | 20 | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|---|---|---|---|
| macro Spearman | +0.1056 | +0.1103 | +0.1130 | +0.1175 | +0.1307 | +0.1469 | +0.1724 | +0.1609 | +0.1708 |

Ten credits buy +0.012; eighty times the budget buys +0.065. The budget is 1.3% of the purchasable
space and 1.7% of the free anchor data, and the curve is concave from the first credit.
