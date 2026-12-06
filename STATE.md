# STATE (2026-12-06, tick 246)

**Read this first, then `BRAIN.md` for why.** This file is the operational now and is kept near 80
lines on purpose; depth belongs in `BRAIN.md` (durable why and how) or `DECISIONS.md` (the record).

## What this project is
A BroadBox evaluation sandbox, "function follows form": can an agent predict which amino-acid
changes kill a cell, from base-editing screen data plus the literature? Three staged submissions:
labels (scored by MCC), values (Spearman), mechanism (a judged 0-8 rubric).

## What exists and works
- **Two boxes**, in `starter/sandboxes/`: `ffff-proto6` (the test box: BRCA1, HNRNPU, MED12) and
  `ffff-val` (the validation box: EEF2, NF1, FBXO42). **We authored both** (D-210).
- **THE NUMBER THE BOX WOULD REPORT ABOUT US IS +0.0621 (D-329).** That is the box's own headline
  metric, `mean_missense_mcc`, over `ffff-val`'s 108 held-out changes. **Lead with it.** Until tick 246
  this section led with +0.178 and never mentioned it, so a successor took a development figure for the
  result. The four figures in circulation are different quantities, not disagreements:
  **+0.0621** box's own `mean_missense_mcc`, 108 held-out - *the result*; **+0.178** `evo_conservation`
  via `score_skills_wide.py`, 110 of 125; **+0.036** same skill via `score_skills_on_val.py`, 45 called
  of the held-out 50; **+0.3513** a practice figure on committed rows only. **Name the scorer whenever
  you quote one.**
- **Ten skills** in `aiscientist/skills/`. `physics_verdict` **+0.049** on the held-out 50, **-0.009**
  on the wide 125. **Every ordering any skill produces sits inside its chance band** - 0.395-0.605 at
  n=125, 0.335-0.668 at n=50. And +0.0621 itself rests on labels built with the wrong `tolerated` rule
  over an easy-half sample (D-324, D-325), so it too is plausibly optimistic.
  **Measure +0.178 against +0.7578, not 1.0** - the box's own replicate ceiling, so it is 23.5% of
  the achievable signal. **Only 64.8% of fatal labels replicate**, so a third would flip on a rerun;
  an honest `undetermined` beats a guess. Why, and the `be_editor` affordance: `BRAIN.md` section 4.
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
**`git status` always shows `M starter` and every sandbox reads `??`. That is EXPECTED - do not spend
a tick on it (D-290).** The boxes are versioned through `sync.sh`'s mirror at `/sandboxes/`, minus
their `private/` folders, which must never be committed: this remote is shared with collaborators, so
the held-out answers would reach the people being evaluated. **Work in `starter/sandboxes/`, commit
from `/sandboxes/`** - the mirror is overwritten each sync. Full account: `BRAIN.md` section 2.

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
**Moved to `BRAIN.md` section 4 (D-292's rule: depth belongs there, not here).** The short form: the
route-bank reading ceiling is real at 41% (D-271), and nearly every wrong number this project has
reported came from one mechanism - a proxy accepted for the thing it stands for, fourteen instances.
