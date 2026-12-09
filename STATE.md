# STATE (2026-12-09, tick 546)

**The operational now. What the project IS and what it has LEARNED is in `BRAIN.md`** - read this file
first, then that one. Rewritten at tick 546 because this file had reached 112 lines by absorbing durable
material that `BRAIN.md` already held in fuller form, which the brainspace spec forbids ("No
duplication: STATE.md says what is running; BRAIN.md says what the project is and what has been
learned"). Every section below is a thing you can run, deploy, or must decide.

## What "done" means - READ THIS BEFORE CHOOSING WORK
Amit's own definition, verbatim, is in `PROMPTS.md`; the full reading is `BRAIN.md` section 4,
"What done means, in Amit's own words". Five parts. **Where each stands:**
1. **A functioning box with leakage-proof ground truths** - the box runs; `harness/run_agent.py` and
   `check_all.py` exist. **Blocked:** a real LLM run needs `ANTHROPIC_API_KEY`, which is Amit's, and a
   scripted submission would lock stage 1 irreversibly (D-477, Q3 with him).
2. **Ground truths logged to the dashboard with provenance and sources** - done for what is published.
3. **Figures checked** - the slider's 14 figures all scale (D-514); the terms page has one cited figure.
4. **The deep-clickable swarm site** - started. `/terms` is live with 14 cards, 19 of 84 layers
   answered, closure measured.
5. **A Cloudflare PAGES site** - **blocked on D-475**, because it means a new public URL and what may
   appear publicly is unresolved. Built on the existing dev Worker instead, which is established practice.

## What exists and works
- **Boxes:** `ffff-val` (validation: EEF2, NF1, FBXO42) is the only one tuned against, per standing
  instruction. `ffff-proto2/4/5/6` and six more sit under `starter/sandboxes/`, with committed mirrors
  under `sandboxes/`. **Which box ships is still open** (D-451: three documents name three boxes).
- **Dashboard,** three pages on the dev Worker: `/slider` (15 panels), `/` (landing), `/terms` (cards).
- **Harness:** `run_agent.py`, `check_all.py`, `measure_line_dependence.py`, `leak_audit.py`, and five
  standalone guards run every tick - `check_live_matches_repo`, `check_retracted_in_records`,
  `check_retraction_review`, `check_pointers`, `crawl_terms`.
- **Tests:** 87 passing, 2 skipped.
- **Records:** `DECISIONS.md` (the archive, ~420 entries), `BRAIN.md` (durable why),
  `aiscientist/BACKLOG.md` (the queue), `aiscientist/TICKS.md` (per-tick log), `PROMPTS.md` (his words),
  `aiscientist/RETRACTED-CLAIMS.tsv` (12 sentinels), `TO-OWNER.md` (what was emailed).

## Before quoting any number from this project
Two things will make you wrong if you skip them, and both are in `BRAIN.md` rather than here:
- **The ceiling on any score** - `BRAIN.md`, "What the best possible score is here, and why it is not
  1.0". There are two ceilings and they are not interchangeable; the scope matters.
- **The between-line finding and the number that was WITHDRAWN** - `BRAIN.md` section 4. Do not revive
  the withdrawn figure; `aiscientist/RETRACTED-CLAIMS.tsv` lists it and a guard checks for it.

## How to run, verify, deploy
```
powershell -NoProfile -File D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1
python -m pytest tests/ -q                      # 87 passed, 2 skipped
python -P harness/crawl_terms.py                # closure numbers for /terms
python -P dashboard/build_terms.py --with-crawl # regenerate /terms AND publish its own numbers
bash sync.sh                                    # build, all guards, deploy, push
python -P harness/check_live_matches_repo.py    # live must match repo on all 3 pages
```
- **Run every script with `python -P`.** The scratchpad holds a stray module named after the standard
  library's `re`, which shadows it; `-P` keeps the script's own directory off `sys.path` (D-505).
- **Never hand-edit `dashboard/public/terms.html`** - it is generated from `dashboard/data/vocabulary.json`
  and `dashboard/data/cards.json`. A test compares the bytes and will fail.
- **Never tune anything against a test box.** Validation box only. This is a standing instruction.

## Pushed vs local
Everything is pushed; `main` tracks `origin/main` clean. `starter/` is untracked in the parent repo by
design - the box's generated and private files must stay out of git (`BRAIN.md`, "The two-repo layout").
`dashboard/data/cards.json` IS tracked; it was untracked for one tick and a `git checkout` restore
silently did nothing (D-512).

## What is running without me
Nothing. No cluster job, no feeder, no background loop, no scheduled task. Nothing in
`C:\Temp\claude-mailbox\registry-claims.md` under this session's name. The three dashboard pages are
static and serve whether anyone is awake or not.

## Open decisions for Amit - all five sent, none answered yet
On thread `1a259348ee1f1663` (2026-12-09, msg id `1a259348ee1f1663`, bounce-checked clean):
1. **Apply the piecewise map to NF1's 18 features** in the box's `uniprot_features.json`, so its own
   numbering note becomes true. Default: yes. (D-508)
2. **Authorise rewriting the box's isoform paragraph** now the facts are verified. Default: yes. (D-508)
3. **Reword the 18 paragraphs still over 80 words?** Default: no, leave them. (D-506)
4. **Remove the `"by": "assistant"` lines from the D2 and E16 notes**, so a box can read "ready for
   review". All five boxes carry them. Default: yes. **This blocks a result at all.**
5. **Create the Google Doc** shared with the two organiser addresses as EDITORS - the scores get written
   there, so without it there is no result even if the code is in. **Only Amit can do this.**
Also still open and older: D-475 (may the shortcut's rule and 0.87 score be published - gates part 5),
D-477 (the one-way door on part 1), and which box ships.
