# STATE (2026-12-08, tick 443)

**Read this first, then `BRAIN.md` for why.** This file is the operational now and is kept near 80
lines on purpose; depth belongs in `BRAIN.md` (durable why and how) or `DECISIONS.md` (the record).

## What "done" means - READ THIS BEFORE CHOOSING WORK
**Amit stated the end deliverable on 2026-12-08; it is in `PROMPTS.md` (1:15 am ET entry) and unpacked
in `BRAIN.md` section 4. It was in no summary until tick 451.** Five parts, all at once: one functioning
box with `check_all.py` clean **and an LLM agent completing a run through `harness/run_agent.py`** -
called the single biggest remaining gap, needing *"only a run"*; leakage-proof ground truths whose audit
fails loudly on zero needles; those ground truths on the dashboard **with per-row provenance**; figures
checked after; and **a Cloudflare PAGES site, not this Worker**, under the two standing specs.
**Open and not mine to settle:** that reading says proto5 is the box that ships, while this session has
used `ffff-proto6` + `ffff-val` throughout. Raised, not chosen (D-451).

## What this project is
A BroadBox evaluation sandbox, "function follows form": can an agent predict which amino-acid
changes kill a cell, from base-editing screen data plus the literature? Three staged submissions:
labels (scored by MCC), values (Spearman), mechanism (a judged 0-8 rubric).

## What exists and works
- **Two boxes**, in `starter/sandboxes/`: `ffff-proto6` (the test box: BRCA1, HNRNPU, MED12) and
  `ffff-val` (the validation box: EEF2, NF1, FBXO42). **We authored both** (D-210).
- **THE NUMBER THE BOX WOULD REPORT ABOUT US IS +0.0621 (D-329).** That is the box's own headline
  metric, `mean_missense_mcc`, over `ffff-val`'s 108 held-out changes. **Lead with it** - until tick 246
  this section led with +0.178 and omitted it, so a successor took a development figure for the result.
  Four figures circulate as "our score"; they are different quantities. **+0.0621** the box's own, 108
  held-out (*the result*); **+0.178** `evo_conservation` via `score_skills_wide.py`, 110 of 125;
  **+0.036** same skill via `score_skills_on_val.py`, 45 of the held-out 50; **+0.3513** practice, on
  committed rows. **Name the scorer whenever you quote one.**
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

## This week's finding, and the one number not to quote
**Lethality DOES depend on the cell line** - Amit's 12-07 question. **Roughly a quarter to a half of
lethal calls are line-dependent, rising with how lethal the call is; EEF2 is ~2-4x more line-dependent
than PIK3CA.** **Never quote a single percentage**: it moves with the threshold (23% / 32% / 40% at
cuts of -0.65 / -0.8547 / -1.25) and only the direction is stable. Five controls, four withdrawn
claims; the durable account is `BRAIN.md` section 4, the archive is D-452 to D-463.
Reproduce: `python -P harness/measure_line_dependence.py`. Locked by `tests/test_line_dependence.py`.
**The main limit, unclosable with the box's files:** biology versus line-dependent editing efficiency.
The experiment is D-458. **Sent to Amit, unanswered** (1a25511ad4e5d667), with the one decision that
gates the mechanism phase: is joining public per-line expression data in scope?

## How to run, verify, deploy
```
python -P harness/score_skills_on_val.py          # held-out 50
python -P harness/score_skills_wide.py            # wide 125, with a simulated chance band
python -P harness/score_skills_common_rule.py     # the collaborator's top-k rule, for comparison
python -P aiscientist/track1-firstprinciples/T3-Q3-build_route_bank.py   # rebuild the bank
python -P -m pytest tests/ -q
bash sync.sh                                      # rebuild + deploy + verify + commit + push
```
- **BEFORE RUNNING THE BOX, read `BRAIN.md` "Before anyone runs the box: four rules".** Three are
  irreversible - above all, **locking stage 1 forfeits all 60 experiments permanently** (D-448).
- **Change the BUILDER, never a generated JSON** (D-221, D-260): a rebuild silently discards
  JSON-only edits. `test_generated_json_matches_its_builder` catches that.
- `sync.sh` verifies the live page carries the stamp it just wrote. **Read its own log, not the
  wrapper's exit code** - and note it checks `/slider` ONLY, never `index.html` (D-331).
- Scratch and fetched papers go on **C:** (`C:/Temp/`), ~10 GB. **D: IS THE CONSTRAINT, reversing what
  this file said until tick 444.** It read *"D: has ~40 MB and is not the constraint for anything"* -
  true when D-251 wrote it, and false since 2026-12-06: D: has been at or near 100% full for ~190
  ticks and is the sole reason nothing has deployed. **A statement can be correct when written and
  become the most misleading line in the file.**

## Pushed vs local
Everything is pushed; `main` == `origin/main` after every tick. Nothing is held locally.
**COMMITTED BUT NOT DEPLOYED: `slider.html` panel 13**, carrying D-335's sampling-bias measurement
(authored tick 442). The live dashboard does NOT show it. **D: has been at or near 100% full since
2026-12-06** and a build needs more than the ~300 MB free, so `sync.sh` has not run since tick 247.
Deploying it is the first action of the first tick where D: can take a build. Also waiting on that:
making `deploy verified live` cover `index.html`, which it has never checked (D-331).
**`git status` always shows `M starter` and every sandbox reads `??`. EXPECTED - do not spend a tick
on it (D-290).** The boxes are versioned through `sync.sh`'s mirror at `/sandboxes/`, minus their
`private/` folders, which must never be committed: this remote is shared with collaborators. **Work in
`starter/sandboxes/`, commit from `/sandboxes/`.** Full account: `BRAIN.md` section 2.

## What is running without me
Nothing. No cluster job, feeder, loop, scheduled task or cloud session. No row in
`registry-claims.md`.

## Open decisions for Amit
**THE LIST LIVES IN `aiscientist/BACKLOG.md` UNDER `BLOCKED ON AMIT`, each item with my default. It is
not repeated here, deliberately (D-445): the copy that used to sit in this section had gone stale on
the point D-286 corrected - it still said the judged score needs only `ANTHROPIC_API_KEY`, when that is
one of three blockers and the least of them - and it omitted the two newest items entirely. A duplicate
of an authoritative list is a list that drifts.** Thirteen items as of tick 445. The two that matter
most, both emailed and unanswered: **rebuild the val box with the correct `tolerated` rule** (id
1a2497d643afa068; measured argument in D-335, direction is down), and **the val box's instructions name
the TEST box's genes** (id 1a248cb97a0211e7), which is what blocks a run.

## Queued, not blocked on Amit
**Track 4** (oracle and foundation-model survey) - queued on resources by its own condition. The
resource guard has read WARN for this entire session, with another account's process holding
7.5 GB.

## Two things a successor should not re-derive
**In `BRAIN.md` section 4** (D-292: depth lives there). Short form: the route-bank reading ceiling is
real at 41% (D-271), and nearly every wrong number here came from one mechanism - a proxy accepted
for the thing it stands for, fourteen instances.
