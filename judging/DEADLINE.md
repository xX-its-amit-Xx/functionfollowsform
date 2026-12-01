# What must be true, by when, for a submission to exist at all

Judging stream. Written 2026-12-01, **15:35 Eastern**. Deadline: **6:00 PM Eastern today**, from
`starter/SETUP.md` final line ("Submit by 6 PM on Tuesday, December 1") and repeated in `starter/AGENTS.md`
rule 19. **About 2 hours 25 minutes left.**

This machine's clock runs on UTC: Eastern = UTC − 5. 6 PM Eastern = 23:00 UTC.

## The hard truth about what a submission is

A submission is **three separate things**, and two of them are not code:

1. **The public archive** — the specification plus every file the agent could read. Written by
   `uv run broadbox pack` from inside the sandbox folder. *Or* a link to a GitHub repository with the commit to
   run (a private repository needs `kev489` and `sdufays` added as collaborators).
2. **The private archive** — `private/`: the measurement table, the held-out cases, the answers. Also written by
   `pack`. The agent never sees it; the organisers need it to score.
3. **The team's Google Doc**, shared with `kchafloq@broadinstitute.org` and `sdufays@broadinstitute.org` as
   **editors**. This is not a courtesy copy. It is **where the overnight scores are written**: agents run on our
   box overnight and the numbers appear in that Doc by morning. No Doc, no results — even if both archives are
   perfect.

Then the form: https://docs.google.com/forms/d/11EG7PvhreI0KJtYmBo60a9e8YBN0tnorykAFQIG7Zps/viewform

`pack` also prints a few lines naming each archive with its digest (a fingerprint that proves the file arrived
unchanged). Pasting them is **optional** — a submission without them is still accepted. Do not let a missing
digest line stop anyone from submitting.

## State at 15:35 ET

| Thing | State |
|---|---|
| A box that passes `check` with 0 hard failures | **YES** — `ffff-proto`, checked 20:09 UTC |
| Public archive | **packed 15:37, MUST BE REPACKED** — `examples/submission.json` inside it is the true top-10 answer (`SCORECARD.md` B6). Amit must not upload the current pair |
| Private archive | **packed 15:37**, verified to hold `private/` only, no public file |
| Google Doc, shared as editor with both addresses | **no** (`STATE.md`: "Not yet: … Google Doc") |
| Form submitted | **no** |
| `reviewer-answers.json` in the box (rule 13) | **reviewer run at 15:45, 5 fails** — JSON ready in `judging/review/`, the orchestrator places the file. See `REVIEW-FINDINGS.md` |
| `baselines/no-experiments.json` (rule 12) | **running since 15:47**; output to `judging/review/` |
| `ffff-proto2` (the corrected per-protein task) | mid-rebuild; `private/` and `strategies/` still empty |

## The ordering that matters, and why

**Submit `ffff-proto` first. It replaces nothing; a later submission replaces it.** SETUP.md says so in so many
words: "Submit as soon as your sandbox passes its checks, then keep improving it and submit again: each
submission replaces the one before, and we run the latest one that passes." Rule 19 says the same and adds the
warning that matters tonight: close to 6 PM, **do not start a change that cannot be checked and packed in
time**.

So the risk is not that `ffff-proto` is the weaker design. The risk is that `ffff-proto2` is still being built
at 17:50 and nothing has been packed.

### Latest safe times (my recommendation, Eastern)

| By | Do |
|---|---|
| **16:00** | Amit creates the Google Doc and shares it with both addresses as editors. It needs nothing from the code and it is the item only he can do. A near-empty Doc with the title and a paragraph is enough to submit against; the write-up can keep growing afterwards |
| **16:15** | `uv run broadbox pack` on `ffff-proto`. Two files on disk. Nothing is sent |
| **16:30** | **First submission in.** Form filled with the Doc link and both archives |
| 16:30 → 17:30 | Improve. In this order of value: (1) a scripted strategy in `strategies/` that spends experiments and beats 0.20 — it closes the one failing gate (gate 1, see `SCORECARD.md` C1); (2) `ffff-proto2` if its rebuild has finished and passed `check`; (3) `reviewer-answers.json`; (4) `baselines/no-experiments.json`; (5) three more example requests in `examples/` so `check`'s generated-request tests stop falling back to the single example |
| **17:30** | Last moment to START a change. After this, no edits to the box |
| **17:40** | Final `check`, then final `pack` |
| **17:50** | Last submission in, with one line on the form about what changed |

A failed `pack` leaves the previous archives untouched (rule 19), so packing again late is safe — but only if an
earlier pack succeeded.

## The three questions the core team will ask us

From `starter/review/EXPERIMENTAL-CONTROLS.md`, "Hackathon report" — every team should be able to answer these,
and they belong in the Google Doc:

1. **Does the sandbox run safely and as specified?** Our answer: yes — 0 hard failures, 40 of 78 tests passed,
   3 flags of which 1 is a scientific advisory, hidden answers in `private/` only.
2. **What would good performance establish scientifically?** Honest answer for `ffff-proto`: that an agent can
   rank which amino-acid changes deplete cells in genes it has never measured. **Say plainly that in this
   version that is mostly gene-essentiality knowledge, not residue-level discovery** — our own trial agent said
   so in its notebook and scored 0.30, the same as a stop-gain-first rule that spends no experiments. The
   per-protein version (`ffff-proto2`) is the design that tests discovery.
3. **What would it not establish, and what independent evidence would strengthen it?** Three things, all worth
   stating because a judge will otherwise find them: (a) the screens' conditions are unverified, so LFC is a
   proxy for viability and may mix drug response with growth; (b) depletion cannot tell apoptosis from arrest,
   senescence or slower division, so the sandbox **cannot score the death-route step at all** and we do not
   pretend to — an orthogonal readout such as Perturb-seq (whole-transcriptome readout per perturbed cell) is
   the named future work; (c) the cell line is part of the answer, not context, and our lines are HAP1,
   MELJUSO, OVCAR8 (BE3 editor) and A375 (BE4).

Volunteering (b) is a strength, not a confession. A sandbox that declines to invent a ground truth it cannot
measure is doing the thing the rubric's V14 and V16 ask for.

## What I am watching

- Whether anything gets packed at all. That is the single failure mode tonight.
- Whether `ffff-proto2` inherits the condition caveat verbatim. If it drops it, that is a regression in the one
  row (`SCORECARD.md` D2) where we currently look best.
