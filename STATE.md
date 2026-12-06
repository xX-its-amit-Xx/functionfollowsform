# STATE (2026-12-05, tick 219)

Read this first. It was 83 ticks stale until now and described a project that no longer existed
("nothing committed yet", a deadline of 2026-12-01). The old content is in git history.

## What this project is
A BroadBox evaluation sandbox, "function follows form": can an agent predict which amino-acid
changes kill a cell, from base-editing screen data plus the literature? Three staged submissions:
labels (scored by MCC), values (Spearman), mechanism (a judged 0-8 rubric).

## What exists and works
- **Two boxes**, in `starter/sandboxes/`: `ffff-proto6` (the test box: BRCA1, HNRNPU, MED12) and
  `ffff-val` (the validation box: EEF2, NF1, FBXO42). **We authored both** (D-210).
- **Ten skills** in `aiscientist/skills/`. Scored on the val box: `evo_conservation` MCC **+0.178**
  on 110 of 125 changes (the project's best); `physics_verdict` **+0.049** on the held-out 50 and
  **-0.009** on the wide 125. **Every ordering any skill produces sits inside its chance band** -
  0.395-0.605 at n=125, 0.335-0.668 at n=50.
  **Measure that +0.178 against +0.7578, NOT against 1.0 (D-291).** The box states its own achievable
  ceiling from a real replicate: A375 was edited twice by two different cytosine base editors, giving
  3,256 missense changes measured independently twice, and using one editor to predict the other
  scores **MCC +0.7578, Spearman +0.8359**, with a typical gap of 0.2032 log2 units. That is the best
  prediction that physically exists, because it is a second experiment rather than a prediction.
  **So +0.178 is 23.5% of the achievable signal, not 17.8% of perfection.**
  **And only 64.8% of fatal calls replicate** - about a third of this box's fatal labels would flip if
  the screen were rerun with a different editor. In the box's words, a model that disagrees with a
  label *"is sometimes right while the label is wrong, and no score computed against one set of labels
  can tell those two cases apart"* - which is why an honest `undetermined` beats a confident guess
  here. For any change in `editor_replicates`, the `be_editor` experiment buys both measurements so
  the disagreement can be seen directly rather than taken on trust.
- **A route bank** (`aiscientist/skills/route_bank.py` + `T3-Q3-*`): 18 cell-death routes, 63
  sourced steps, 0 unsourced, 0 warnings, 17/17 tests. **23 steps read FULL or PART** - which is
  every step whose paper can actually be obtained (D-271).
- **A dashboard**, live: https://ffff-dev-dashboard.ashenoy000.workers.dev/slider

## How to run, verify, deploy
```
python -P harness/score_skills_on_val.py          # held-out 50
python -P harness/score_skills_wide.py            # wide 125, with a simulated chance band
python -P harness/score_skills_common_rule.py     # the collaborator's top-k rule, for comparison
python -P aiscientist/track1-firstprinciples/T3-Q3-build_route_bank.py   # rebuild the bank
python -P -m pytest tests/ -q
bash sync.sh                                      # rebuild + deploy + verify + commit + push
```
- **Change the BUILDER, never a generated JSON** (D-221, D-260): a rebuild silently discards
  JSON-only edits. `test_generated_json_matches_its_builder` now catches that.
- `sync.sh` verifies the live page carries the build stamp it just wrote, and re-deploys once on
  the known stale-asset case. Read its own log, not the wrapper's exit code.
- Scratch and fetched papers go on **C:** (`C:/Temp/`), which has ~10 GB. **D: has ~40 MB and is
  not the constraint for anything** - that premise was wrong for weeks (D-251).

## Pushed vs local
Everything is pushed; `main` == `origin/main` after every tick. Nothing is held locally.
**`git status` always shows `M starter`, and that is EXPECTED - do not spend a tick on it (D-290).**
`starter/` is a clone of github.com/kev489/broadbox-starter and its own git repository, so the parent
records it as a bare gitlink and cannot track files inside it; every sandbox there reads `??`.
**The boxes ARE versioned**: `sync.sh` mirrors them into `/sandboxes/` **without their `private/`
folders** (132 files tracked, mirror verified current). `.gitignore` excludes `**/private/`
deliberately - **this remote is shared with collaborators (`aleena/`, `hoang/` branches), so
committing a box's `private/` would hand the held-out answers to the people being evaluated.** The
answers reach the organizers as the `broadbox pack` archive, never through this repository.
**So: work in `starter/sandboxes/`, commit from `/sandboxes/`.** A fix made in the mirror is silently
overwritten on the next sync - the same trap as editing a generated JSON instead of its builder.

## What is running without me
Nothing. No cluster job, feeder, loop, scheduled task or cloud session. No row in
`registry-claims.md`.

## Open decisions for Amit (all in BACKLOG.md under BLOCKED ON AMIT, with my default each)
1. **R13 (anoikis) panel-level exclusion** - transformation abrogates anoikis by the source's own
   E1a control, and all five of our lines are transformed, so the route cannot fire in any of
   them. Default: mark inapplicable, do not delete (D-273).
2. **Build the experimental-coordinates path** - worth **18 changes** for the angle-based terms, of
   which only **5 positions** gain experimental information where there is none. Default: build.
3. **Gene allow-list on the val box's purchase path** - `measured_conditions` is byte-identical in
   both boxes and includes the three held-out genes. Nothing reads them; the box discloses it.
4. **Rewrite the two GIF commits** (16.27 MB, 31% of the pack). Not gating any science.
5. **ANTHROPIC_API_KEY** - without it the judged mechanism score, the one headline number this
   project has never measured, cannot be run.
6. Findings 3 and 5; the team doc link; the sponsor list; **PHYLO_API_KEY** (no stated purpose
   anywhere - strike it unless someone can say what it unblocks); whether slider panel 09 stays.

## Queued, not blocked on Amit
**Track 4** (oracle and foundation-model survey) - queued on resources by its own condition. The
resource guard has read WARN for this entire session, with another account's process holding
7.5 GB.

## Two things a successor should not re-derive
- **The reading ceiling is real.** 37 of 63 route-bank steps can never be read past their abstract:
  their papers are not served programmatically. Do not set a read-depth target above 41% (D-271).
- **Every number I reported in ticks 196-217 that turned out wrong was a proxy accepted for the
  thing it stands for** - identifiers for documents, negation words for negative claims, a prose
  field for a price list. Six instances; see `harness-proposals.md`. Before reporting a count, name
  what the measure cannot represent.
