# STATE (2026-12-10, tick 597)

## PAUSED 2026-12-10 — pick up here

**Why:** the master session relayed Amit's instruction to pause all other projects and give the compute
to the thesis benchmark and the Drug Repurposing Explorer before his 3:30 pm Eastern meeting with
Dr. Gyori on Thu 10 Dec. Nothing of this project is running: no cluster job, no background loop, no
agent, no browser run, no claim in `registry-claims.md`. The last tick finished, pushed (`2d1ebb3`) and
deployed; the three pages match live.

**THE ONE THING TO DO FIRST ON WAKING: answer stage 3 of `ffff-val`, deliberately.**
Stages 1 and 2 are locked (D-568, D-569). Stage 3's specification is on disk for the first time, at
`results/20261210-032250-ffff-val-d569-stage2/lab/stage-3/answer-format.md`. Read it before writing
anything. What makes it different from the first two:
- It is scored **on the MIX of classes over the changes you labelled fatal**, and on leaving the rest at
  `unexplained`. Whether a class is true for any one change is **not** scored and cannot be.
- So a careless submission locks a wrong distribution. That is why it was not answered on the tick that
  unlocked it.
- On this box **no held-out change carries a functional-assay readout at all** (0 of 108, measured at
  D-569), so no mechanism class can be settled by purchase. ERBB2 is the box's named practice gene: 90
  changes with viability, abundance and activity from the same library, none of them held out.
- Run it the same way, which is the only way that works:
  `python -P harness/run_agent.py --box ffff-val --agent custom --agent-cmd "python -P harness/scripted_tour.py {URL} {CREDENTIAL} {LAB}"`
  The `{LAB}` placeholder is required - without it the tour reads no served lists and refuses to send,
  by design.

**Then, in order:** the three answers of his that contradict each other (sign the leak exception / leave
it unsigned; publish the shortcut's rule and 0.87 / withhold it; correct proto5 / leave the boxes
byte-identical) — **all three are being held on the reversible side** and need his word, not more work.
Then the Cloudflare **Pages** deploy, which is one command once he settles the content question;
`harness/check_pages_ready.py` already reports ready. Then spec section 8's audience views, the 100
uncarded files, and the post-mortem.

**Unsettled between sessions:** `functionfollowsform` has not answered the ownership proposal (sent
2026-12-10, recorded in `replies.md` with the `FFF:` prefix). Until it does, this session has been
writing to Amit.

**Last email to Amit:** thread `1a254ce72e080a8b`, message `1a25d80ce3fd9a97`, to
`ashenoydiscovery@gmail.com`, logged `awaiting-amit`. It still stands: everything since is in
`DECISIONS.md` D-558 to D-569 and in `aiscientist/TICKS.md`.
**Dashboard:** https://ffff-dev-dashboard.ashenoy000.workers.dev/

---

# STATE (2026-12-09, tick 578)

**The operational now. What the project IS and what it has LEARNED is in `BRAIN.md`** - read this file
first, then that one. Every section below is a thing you can run, deploy, or must decide; durable
material lives in `BRAIN.md`, because the brainspace spec forbids keeping it in both.

## What "done" means - READ THIS BEFORE CHOOSING WORK
Amit's own definition, verbatim, is in `PROMPTS.md`; the full reading is `BRAIN.md` section 4,
"What done means, in Amit's own words". Five parts. **Where each stands:**
1. **A functioning box with leakage-proof ground truths** - the box runs; `harness/run_agent.py` and
   `check_all.py` exist. **Blocked:** a real LLM run needs `ANTHROPIC_API_KEY`, which is Amit's, and a
   scripted submission would lock stage 1 irreversibly (D-477, Q3 with him).
2. **Ground truths logged to the dashboard with provenance and sources** - done for what is published.
3. **Figures checked** - the slider's 14 figures all scale (D-514); the terms page has one cited figure.
4. **The deep-clickable swarm site** - started. `/terms` is live with 14 cards and 30 floors, **84 of
   84 layers answered**, closure 0 unresolved / 0 dead ends / 0 unreachable. **The two content pages now
   link to each other** (D-529): 36 term links out of the slider, 6 back, every panel addressable as
   `/slider#pNN`. ALL FOURTEEN cards are complete to all six layers; the frontier is 0 rows. Finished means
   answered to the page's own standard with sources and read methods shown, NOT that the
   mechanisms are settled - several cards say in their own text what is inference.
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
- **Tests:** 99 passing, 2 skipped. **Guards:** five standalone, and the retracted-claim one now
  covers 97 files - 3 records, the 3 published pages, 45 skill contracts and 46 box files (D-546).
- **Records:** `DECISIONS.md` (the archive, ~420 entries), `BRAIN.md` (durable why),
  `aiscientist/BACKLOG.md` (the queue), `aiscientist/TICKS.md` (per-tick log), `PROMPTS.md` (his words),
  `aiscientist/RETRACTED-CLAIMS.tsv` (17 sentinels, 117 exemptions, watermark D-528; 20 archive
  entries still untriaged - `harness/triage_retractions.py` names them), `TO-OWNER.md` (what was emailed).

## Before quoting any number from this project
Two things will make you wrong if you skip them, and both are in `BRAIN.md` rather than here:
- **The ceiling on any score** - `BRAIN.md`, "What the best possible score is here, and why it is not
  1.0". There are two ceilings and they are not interchangeable; the scope matters.
- **The between-line finding and the number that was WITHDRAWN** - `BRAIN.md` section 4. Do not revive
  the withdrawn figure; `aiscientist/RETRACTED-CLAIMS.tsv` lists it and a guard checks for it.

## How to run, verify, deploy
```
powershell -NoProfile -File D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1
python -m pytest tests/ -q                      # 99 passed, 2 skipped
python -P harness/crawl_terms.py                # closure numbers for /terms
python -P dashboard/build_terms.py --with-crawl # regenerate /terms AND publish its own numbers
SYNC_COMMIT_MSG_FILE=<file> bash sync.sh        # build, all guards, deploy, push WITH your message
python -P harness/link_slider_terms.py           # term links into /terms (report only by default)
python -P harness/split_long_paragraphs.py <html> # reflow over-long paragraphs, no word changed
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

## Open decisions for Amit - TWO are blockers, and only he can clear them
Items 1 to 3 of the earlier set are CLOSED: the NF1 map and the isoform paragraph were authorised and
done (D-519), E16's attribution was cleared, and the 18 long paragraphs were fixed at D-528 by reflow
without rewording - so no decision was needed after all. What remains:
1. **Confirm the E3 leak exception on `ffff-val`** by deleting `"by": "assistant"` from that note.
   `note_state` is `needs_scientist`; the request is drafted with six reproductions behind it. **I will
   not sign a leak exception on his behalf** (D-524). This is the last blocker on the box.
2. **Create the Google Doc**, paste `SUBMISSION.md`, share it with the two organiser addresses as
   EDITORS, send the link. The scores are written there, so without it there is no result.
Also open and older: D-475 (may the shortcut's rule and 0.87 score be published - gates part 5),
D-477 (the one-way door on part 1), and which box ships.
Also still open and older: D-475 (may the shortcut's rule and 0.87 score be published - gates part 5),
D-477 (the one-way door on part 1), and which box ships.
