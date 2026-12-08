# STATE (2026-12-08, tick 491)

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
- **THE NUMBER THE BOX WOULD REPORT ABOUT US IS +0.0621** (D-171 computed it, D-329 put it here).
  **NAME THE SCORER whenever you quote any figure** - **FIVE** circulate as "our score" and they are
  different quantities (this file said four until tick 515; `+0.091`, the physics baseline at 20% of
  the pooled ceiling, is the fifth and appeared in no summary and on no page).
  **AND THERE ARE TWO CEILINGS, so say which.** `+0.441` is the POOLED ceiling over the whole panel
  (D-030); `+0.7578` is from one A375 technical replicate (D-057). `HIERARCHY.md` is explicit that
  **the ceiling is per box** - quoting either as "the box's ceiling" without naming it is wrong. **And never quote it bare: 54 changes are scored, not the 108 held out, and a
  third of it is an MCC on SIX changes** (composition and the +0.2513 counterfactual: `BRAIN.md` s4).
- **Ten skills**; every ordering any of them produces **sits inside its chance band**, and +0.0621
  itself rests on labels built with the wrong `tolerated` rule (D-324/325). **Measure against the box's
  +0.7578 ceiling, not 1.0.** Why, and the 64.8% replication rate: `BRAIN.md` section 4.
- **A route bank** (`aiscientist/skills/route_bank.py` + `T3-Q3-*`): 18 cell-death routes, 63
  sourced steps, 0 unsourced, 0 warnings, 17/17 tests. **23 steps read FULL or PART** - which is
  every step whose paper can actually be obtained (D-271).
- **A dashboard**, live: https://ffff-dev-dashboard.ashenoy000.workers.dev/slider

## THE NUMBER THAT LIMITS EVERY CONCLUSION HERE - read before quoting any between-line result
**A near-zero LFC is ambiguous between "tolerated" and "never edited", and the failure rate looks like
A THIRD TO A HALF** (`PROTO5-SPEC.md` s1, read tick 509; it calls this the merged box's highest
priority). If the deaminase misses its target cytosine the cell keeps two wild-type copies and grows
normally, so the table records ~0 for a change that never happened. **Anchors: EEF2 Q415* at +0.15 and
SF3B1 196* at +0.23 should both be strongly lethal; CD81 88* at +0.20 should be silent.**
**So a change lethal in one line and ~0 in four may simply have been edited in one and missed in four.**
That is why the box has a third label, and why an honest `undetermined` is the correct answer rather
than a cautious one. Full account: `BRAIN.md` s4. Closing experiment: D-477.

## The between-line finding, and a number that was WITHDRAWN - read this before quoting either
**Lethality does depend on the cell line: 8 of 709 strict** (1.1%), from tick 442's
`analysis/P1-between-line-disagreement.py`. **The biology is the better part** - PEX6+PEX10 selective
to MELJUSO, SOX10 recovered as a lineage control, a dominant-negative inversion: `BRAIN.md` section 4,
full account `analysis/P1-P2-FINDINGS.md`.
**WITHDRAWN, do not revive from the archive (D-476b):** "roughly a quarter to a half", and EEF2 at
2-4x PIK3CA. `harness/measure_line_dependence.py` **omits the box's 2-guide `tolerated` rule**.
**WHY IT HAPPENED, which is the part that transfers:** tick 442 answered this correctly, my context was
compacted, and at tick 452 I re-derived it worse **without looking in my own repository**. **Before
measuring anything, grep `analysis/` and `DECISIONS.md` for the question.**
**The limit no box file can close:** biology versus line-dependent editing efficiency (experiment:
D-477). **Six decisions sit with Amit** (1a25685134c0f5ec), including the mechanism-phase gate.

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
- Scratch and fetched papers go on **C:** (`C:/Temp/`), ~10 GB. **D: IS THE CONSTRAINT**: at or near
  100% full since 2026-12-06 and the sole reason nothing has deployed. This file said the opposite
  until tick 444; why that matters is in `BRAIN.md` section 4.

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
**THE LIST LIVES IN `aiscientist/BACKLOG.md` UNDER `BLOCKED ON AMIT`**, each with my default - not
repeated here, because the duplicate that used to sit here drifted stale (D-445). **20 items** -
this file said "fourteen" until tick 471, which is the same drift D-445 was about. The
three that matter, all emailed and unanswered: **is joining public per-line expression data in scope**
(gates the whole mechanism phase, id 1a25511ad4e5d667); **rebuild the val box with the correct
`tolerated` rule** (1a2497d643afa068, direction is down); **the val box's instructions name the TEST
box's genes** (1a248cb97a0211e7), which is what blocks a run.

## What a successor should not re-derive
**All in `BRAIN.md` section 4**, and it is now actually written there (the pointer was dangling for
~170 ticks until tick 466): **nearly every wrong number in this project came from ONE mechanism - a
proxy accepted for the thing it stands for**, 15+ instances with the operational test that catches it;
the route-bank reading ceiling, real at 41% (D-271); why a correct sentence rots into a misleading one;
and **Track 4**, queued on resources by its own condition and never started.
