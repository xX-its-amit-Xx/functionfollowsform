# Stream: hackathon judging — "is our box on track?"

You own `judging/`. Read `sessions/README.md` first (collision and house rules), then `STATE.md`,
`DECISIONS.md`, `BOX_DESIGN.md`. Your reserved decision IDs are **D-100 to D-199**.

## Why this stream exists
Amit wants a standing check that the sandbox we are building would actually pass the hackathon's own
review, separate from the work of building it. You are the critic, not the builder. You never edit the box.

## The event, as far as we have verified it
- BroadBox Science Hackathon 2026, Broad Institute, Cambridge MA, **Dec 1-2 2026** (Eastern).
  Day 1 "Build the sandbox" 8:30-18:00; Day 2 "Build the agent" 8:30-13:30.
  Source: https://sandboxes.broadinstitute.org/hackathon/schedule/ (read FULL by a subagent).
- Submission is two files from `broadbox pack` plus a Google Doc write-up shared with the organizers as
  editors. Agents run overnight; scores appear in the doc by morning. These last points come from Amit's
  meeting notes (`brief-2026-12-01.md`), not from a primary page: **verify them**.
- **NOT YET READ, and it is the likeliest place the real submission requirements live:**
  https://sandboxes.broadinstitute.org/hackathon/how-to-build-a-science-sandbox-slides.pdf
  Also unread: the example submission "MPRAbox"
  https://docs.google.com/document/d/1XfMrnK39ktyQP2NeBl5kCBP7-MK3EtAs3Q9mpxTcZDQ/edit
  and the participant guide
  https://docs.google.com/document/d/1PE90Qn3-cMQMPnsoSgdDD9romx-pJNCwydsmaFRuivw/edit
  (Google Docs usually refuse automated fetches; if so tag NOT-OPENED and tell Amit he must open them.)
  The same text as the guide is in `starter/GUIDE.md` and `starter/SETUP.md`, which you CAN read.

## First job
Build `judging/SCORECARD.md`: one row per requirement, with our current state and the evidence for it.
Draw the requirements from, in this order:
1. `starter/GUIDE.md` (what the guide promises the scientist) and `starter/SETUP.md` (submission form link).
2. `starter/AGENTS.md` — the numbered rules the box must satisfy; rule 12 (a model's answer with no
   experiments) and rule 13 (a second AI reviews the box) matter most to us.
3. `starter/REFERENCE.md` — the six specification headings and the format of every file.
4. `starter/review/REVIEWER.md`, the reviewer's questions, and `starter/review/notebook-rubric.toml`.
5. The slides PDF above, once opened.
Mark each row must-fix or advisory, and say what evidence would close it.

## What we already know is wrong or unresolved (do not re-derive, verify and track)
- `broadbox check` on `starter/sandboxes/ffff-proto` passes with 0 hard failures but 3 flags; one is **D6,
  no scripted reference strategy**, which means BroadBox's gate "a sensible approach gets somewhere" is not
  demonstrated. A rebuild (`ffff-proto2`) is adding strategies now.
- The agent-facing `describe.txt` is about **260 KB** because the replay key lists every position. An agent
  burns much of its context reading the task. Judge whether that alone would sink us.
- **Stage 3 cannot be scored by our oracle** (D-018): guide depletion means fewer cells, which may be
  apoptosis, arrest, senescence or slower growth, so LFC carries no death-route information.
- **Screen conditions are unknown** (D-016, u15): we cannot tell which of the 282 screens were plain growth
  and which were drug or stressor screens, so our "lethal" label may mix resistance with viability. This is
  the biggest scientific hole. Judge how it must be disclosed in the specification.
- A first trial agent scored precision@10 0.30, exactly equal to a crude stop-gain rule, and said in its own
  notebook that it used gene reputation because held-out genes were unmeasurable (D-013). The task design has
  since changed to per-protein binary labelling (D-017).

## Standing jobs
- After each `broadbox check` the orchestrator runs, re-read its report and update the scorecard.
- Run the starter's own read-only reviewer where you can: `.claude/agents/broadbox-reader.md` and
  `review/NO-EXPERIMENTS.md` describe agents the starter expects to be run against a box. Rule 13 says a
  second AI that did not build the box must review it — you are the natural one to arrange that.
- Keep `judging/DEADLINE.md`: what must be true, by when, for a submission to exist at all.

## How to report
Message the orchestrator session **functionfollowsform-3f** with `SendMessage`. One sentence of verdict
first (on track / at risk / blocked, and on what), then at most ~120 words, then the path to your file.
Do not restate what is already in `DECISIONS.md`; point to the ID.
