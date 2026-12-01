# u11: does BroadBox accept our box design? (SYNTHETIC TEST DATA, NOT REAL)

All data is random (6 invented genes FAKEGENEA-F x 40 residues x 2 amino-acid changes, seed 7). No real or Broad data. Nothing installed beyond `uv run`; `src/` and `tests/` untouched.

Two sandboxes in `starter/sandboxes/` (both run with `cd <folder>; uv run broadbox check`):
- `ffff-skeleton/` (copy of recorded-measurements): replay oracle, 3 stages, 3 listed held-out sets (easy/medium/hard, 20 cases each), 9 results, custom `evaluate`. Final: **exit 0, 38 passed, 0 hard failures, 3 flags** (C10 small answer space, D6 no reference strategy, C12 `ties_within`).
- `ffff-skeleton-oracle/`: custom oracle, kind `damp`, `expected_hits`/`testing` request fields, variants F0/F1/F2. Final: **exit 0, 38 passed, 0 hard failures, 4 flags** (D6, E3 gene names in agent text, E10 giveaway_words, F2 literal 10).

## Hard failures met on the way (all fixed in files; none needs src/ changes)
1. H1 "`Budget` says 60 but sandbox.json is 30" and "`Held-out cases` says picked by BroadBox, but cases is private:held_out_easy.json" (also `hidden system is`, `told it is`): SPECIFICATION.md is cross-checked against sandbox.json. Listed held-out files are accepted only if the spec line says so.
2. H5 "`difficulty` is the group column ... must name one group for each value of one key column. No key column has one group per value: gene FAKEGENEA has easy, hard, medium." Text as written.
3. H5 "The request schema uses `public:gene`, but `gene` is not a public setting of the variant." (same for position, alt_aa, hypotheses, residues). Inside a request schema `public:` only reads variant `settings`, not replay lists or public.json; write literal enums.
4. B1 "The example request {...expected_hits, testing...} is refused with invalid_request: request.expected_hits: not a field of a request; a request holds gene, position and alt_aa". Also E6 on held-out requests for the same reason.
5. B1 "`examples/submission.json` is missing, and check could not draft it: the field `mechanism.mechanisms` has the open type `table`".
6. E3 "a text value of the reference answer" appearing in public.json, lab/public/mechanisms.json, sandbox.json, examples/submission.json. Cause: mechanism labels in `private/reference.json` equal the public mechanism list. Cleared only by emptying the reference's mechanism rows.
7. H1 `private/HIDDEN.md` must contain the line "The hidden mechanism, in words: ..." when the agent is not told the real thing.
8. (oracle box) C3 "a random uninformed answer scores 0.600, better than the reference answer's 0.300": reference must be the true best. H2 "report has the form {per_pick...} and the example report has the form {hits:number}": examples must be per variant (`examples/<variant>/`).

## Our design, element by element
| Element | Verdict |
|---|---|
| Stages (3, budget 0 from stage 2, per-stage fields, `reads: stage.field`) | Supported as written. |
| Stage 1 selection k=10 from `public:held_out_<tier>` (list of case ids) | Supported. |
| Stage 2 values keyed by held-out set | Supported. |
| Stage 3 choice from public list | **Change.** `choice` is one item; a per-case answer needs a `table` with a `choice` column. Tables break the built-in random-baseline (C4/Gate 2 "needs `uninformed` in public.py; not available") and example drafting (write submission.json by hand). `public:mechanisms` from public.json works. |
| Stage 3 reference answer with mechanism labels | **Change/limit.** E3 hard failure if labels are in reference.json. Skeleton leaves them out, so the stage-3 reference scores 0 and gives no ceiling. Needs asking organizers. |
| Reviewed claims text (role reviewed) | Supported; not scored, "not tested". |
| Held-out sets per tier | Supported (3 listed `new_entity` sets, `cases: private:file`, ids kept). Not `pick:n` (group tiers per row are not allowed, see 2). |
| Group column = difficulty or mechanism_class | **Not supported** for per-residue values; must be constant per key-column value (e.g. per gene). Drop it; tier lives in held-out files. |
| Per-set results with `over` | Supported, but only with our own `evaluate` (kit measures need one table). Built-in strategies `global_mean`/`group_mean` are then dropped; write our own reference strategies. |
| Custom `evaluate` (Spearman, precision, accuracy, `scored(n, of)`, `missing`) | Supported. `range` should be declared. |
| Distinct regions >= 10 A | Supported inside `evaluate` (returns `invalid("picks closer than 10 angstrom")`) with coordinates in private/. Only validated at scoring, not as a pre-lock refusal; the lock/`check_submission` would accept overlapping picks. In the oracle box the same check works as a free `Refused` in `oracle`. A `validate_submission` hook was not tried. |
| `expected_hits` / `testing` fields | **Not supported with replay**: kit fixes the request to the key columns. Supported with a custom `oracle` (box with kind `damp`/`dry`), where request_schema is ours. Note `context.log` records requests, so evaluate could compute calibration. |
| Feedback-mode variants F0/F1/F2 | Supported as variants (`settings.feedback_mode`, read from `context.variant`), but need a custom oracle whose request is a set of picks; the report schema must be one schema for all variants (optional fields) and `examples/<variant>/` needed. Not possible with replay (it only returns one residue's LFC). |
| Damp oracle | `kind: damp` with `oracle.model` text is accepted; the model is our own code in `oracle` (here neighbour smoothing). `truth: model_generated` accepted. Nothing checks the fit-on-dev-only claim. Replay and damp cannot share one sandbox (one kind), so variants A (replay) and B (damp) are separate sandboxes, which differ in request format, not only settings. |
| Box variants A-D | Only variants differing in settings/budget/framing are allowed; replay vs damp vs dry vs hybrid are therefore separate sandbox folders. |

## Not tested
Trial agent (`serve`), reviewer, `pack`, Docker `--full`, no-experiments baseline, scripted strategies, `ties_within`. Real structures (coordinates are random). Notes in `check_notes` were not recorded (flags left open).

## Files
`starter/sandboxes/ffff-skeleton/{sandbox.json,sandbox.py,public.json,SPECIFICATION.md,private/}` and `starter/sandboxes/ffff-skeleton-oracle/`; reports in each `.broadbox/check-report.txt`.
