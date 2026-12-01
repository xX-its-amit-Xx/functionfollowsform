# How the four workstreams fit together

Four people and their agents built four separate pieces in this repository, in parallel, on the
same day. They are now all on `main`. Nothing here is a wrapper around anything else: each piece
stands alone and can be run alone, and this file says what each one is for and where they join.

| Piece | Who | What it is | Entry point |
|---|---|---|---|
| `sandboxes/`, `starter/sandboxes/` | this workstream | the BroadBox sandbox an agent runs **inside** | `RUNNING.md` |
| `harness/` | this workstream | runs any agent at a box and saves everything, plus the leak audit | `harness/run_agent.py` |
| `sandbox_eval/` | the evaluation workstream | an independent harness that **scores** a run, including mechanism reasoning and the notebook | `sandbox_eval/README.md` |
| `variantbox/` | the VariantBox workstream | standalone KRAS and BRCA sandbox tasks with their own BroadBox adapter and Docker image | `variantbox/README.md` |
| `knowledge/`, `src/mechanismbox/` | the knowledge workstream | priors and a prediction harness for the agent **side**: substitution chemistry, measurement artefacts, inference discipline | `docs/MechanismBox_MVP_Spec_v3.md` |

## Where they actually join

- **Box to scorer.** A box run writes a reasoning record (the notebook and every experiment with the
  rationale given before the result was seen) and a submission. `sandbox_eval/` scores stages 1 to 3
  from those. The box's `evaluate()` produces its own numbers, and `sandbox_eval/` is a second, richer
  scorer that can be pointed at the same run. **One wire now exists**, built by u33: the sandbox
  `starter/sandboxes/ffff-proto4` asks for the mechanism stage as a structured answer, and
  `harness/judge_run.py` takes a results folder from `harness/run_agent.py`, imports
  `sandbox_eval/evaluation/mechanism_judge.py` as it is, calls the model it deliberately leaves out, and
  writes `judge.json` beside the run. The reasoning score is never merged into a molecular number, and an
  LLM judge still cannot run inside `evaluate()`: it is deterministic code and a judged result stays
  `pending` in this version of BroadBox. What was adapted, and why, is `research/u33-task3-wired.md`
  section 8. The other stages are still not wired.
- **Scorer to the task-3 problem.** This workstream concluded that guide depletion carries no
  information about which death route a cell took, so our oracle cannot grade a mechanism
  (`DECISIONS.md` D-018). `sandbox_eval/evaluation/mechanism_judge.py` answers that from the other
  side: it grades whether a claim is **supported by the evidence the agent cited**, not whether the
  mechanism is true, and keeps that score separate from the molecular readout. That is the same
  "assembly, not possession" principle this workstream reached in D-025 and D-029, built rather than
  argued.
- **Knowledge layer to the agent, not to the box.** `knowledge/priors/*.json` and
  `src/mechanismbox/chemistry.py` are for the agent being tested. They must NOT be mounted into a
  scored box: an agent handed our priors is being tested on our reasoning, not its own.
  `knowledge/protein/substitution_chemistry.json` overlaps this workstream's `analysis/codon_reach.py`
  and `DECISIONS.md` D-015 (only 26 of 380 substitutions are reachable by a cytosine base editor;
  charge flips exist solely as E to K). Worth reconciling: two independent derivations of the same
  constraint.
- **VariantBox to this box.** Both target the same biology from the same public screens. VariantBox
  is per-gene (KRAS, BRCA) with a Docker image; ours is per-protein with three targets and a
  measured ceiling. They are alternative sandbox designs, not competitors, and comparing an agent's
  score across the two would be informative.

## What is NOT integrated, stated plainly

- No single command runs box, scorer and knowledge layer end to end.
- `sandbox_eval/` has its own held-out store and does not read our `private/`.
- The knowledge layer has not been tested against our boxes.
- Each piece has its own conventions. Read the entry point before assuming.

## One rule that applies to all four

Hidden answers live in a private store and never reach an agent: `private/` in a box,
`sandbox_eval`'s own separate store, both excluded by `.gitignore`. `harness/leak_audit.py` checks
every agent-visible surface of a built box and is run by `sync.sh` before anything is published or
committed. It prints what it cannot prove beside what it can, which for a locally started agent is
a great deal: see `DECISIONS.md` D-041.
