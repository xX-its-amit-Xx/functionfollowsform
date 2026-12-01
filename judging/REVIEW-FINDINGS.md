# Rule 13: the independent reviewer's findings on `ffff-proto`, triaged

Judging stream, 2026-12-01 15:45 ET.

**How it was run.** `starter/AGENTS.md` rule 13 requires that "a second AI that did not build the sandbox
reviews it", with a fresh context, read-only, given *one* sentence and nothing else. I ran exactly that, from
the repository folder:

```
claude -p "You are the reviewer. Read <repo>/review/REVIEWER.md and review <repo>/sandboxes/ffff-proto." \
  --tools Read,Glob
```

Nothing of my own context was added, as the rule requires. Raw reply: `judging/review/reviewer-ffff-proto-raw.txt`.
It is one JSON object, so it is in the form rule 13 says to save as `reviewer-answers.json` **inside the box** —
which is the orchestrator's to place, since this stream never writes into the box.

**Tally:** 9 pass, **5 fail** (V1, V4, V5, V11, and V14/V6 as unclear), 2 unclear, 4 not applicable.

A `fail` never blocks a submission. But a reviewer's answers go **into the public archive** and the core team
reads them beside ours, so each one is a question we either answer or visibly ignore.

---

## Triage: I verified every claim that could be verified from the files

### 1. V11 — the instructions promise request fields that do not exist. **FIX THIS ONE.**

> `instructions.md`: "One experiment: One gene, residue and amino-acid change, **with the number of hits it
> expects and the hypothesis it tests**; back comes its log fold change."

**Verified true and it is a functional defect, not a wording slip.** `sandbox.json`'s `request_schema` holds
only `gene`, `position`, `alt_aa`, with `"additionalProperties": false`. So an agent that does what the task
text tells it to do — send its expected hit count and its hypothesis — gets its request **refused**. Our own
trial run records exactly this: `run.json` shows `"refused": {"invalid_request": 3}`.

This is the `expected_hits` / `testing` design of D-010 written into the agent-facing text but never built into
the schema. Two honest fixes: delete the clause from `instructions.md` (seconds), or add the two fields to the
schema (minutes, and it is what D-010 actually wants). Either closes V11. The clause is also the one place the
text promises something the run cannot do, which is precisely what V11 asks about.

### 2. V1 — the request format excludes 37 measured rows and names a gene that does not exist. **FIX.**

Two separate claims, both verified by me against `private/lfc.csv`:

- **`"maximum": 3000` on `position` is too low.** The table runs to **position 3403**, and **37 rows sit above
  3000**, all in BRCA2 (3034, 3047, 3066, 3067, 3069, 3070, 3073, 3079, …). BRCA2 is *not* a held-out gene, so
  these are development-set measurements the agent is supposed to be able to buy — and **cannot**, because its
  own request format forbids the number. They are silently unbuyable. Fix: `"maximum": 3500`.
- **`KRAS` is the example in the `gene` description and appears nowhere in the sandbox.** I grepped: 0
  occurrences in `sandbox.json` and 0 in the agent-view `describe.txt`. The 39 genes include HRAS and NRAS but
  not KRAS. Fix: use a gene that exists, e.g. HRAS.

This also explains a line in our own check report that had looked like a mystery: "of 200 drawn from the
request format, 200 were refused". A free-form 12-character gene string crossed with positions 1–3000 over a
sparse 2,319-row table almost never lands on a measured cell. Raising the ceiling will not fix that by itself —
more files in `examples/` will (scorecard row E4).

### 3. V5 — "Hints: none" while the instructions name the paper, the dataset and the licence. **DECIDE, don't ignore.**

> `instructions.md`: "PROTOTYPE on real public data (Hanna et al. 2021 base-editing screens of 47 human genes,
> Zenodo dataset 4, CC BY 4.0)."

**Verified true**, and the reviewer is pointing at something sharper than a bookkeeping mismatch. The
specification declares `Hints given to the agent: none (default)`, and then the agent-facing text names the
exact published source of the very values it is scored on. For an agent that has read that paper, this is a
pointer to the answer key. Our `elsewhere` entry already says `held_out: "published"`, so we are not hiding
this from BroadBox — but we *are* describing as "no hints" a sentence that is the strongest hint available.

This is a judgement call for Amit, not a defect to patch silently. The three options:
1. **Declare it as a hint** in the specification. Honest, costs nothing, removes the contradiction. My
   recommendation.
2. **Remove the citation from the agent-facing text** and keep it in the specification, where BroadBox's
   reviewers read it but the agent does not.
3. **Leave it and record a `check_notes` note under V5** saying the attribution is deliberate (CC BY 4.0 does
   ask for attribution, which is a real reason).

Note that option 3 does not make the reviewer's point go away; it answers it. That is all a note has to do.

Also verified: **"47 human genes" contradicts the sandbox's own 39.** The 47 is the Zenodo dataset's gene count
(D-011); 39 is what survived curation into this box. One number should change.

### 4. V4 — reports return `n_guides`, which the specification's "learns only by experiment" line does not mention. **CHEAP FIX.**

Verified: `oracle.replay.value_columns` is `["lfc", "n_guides"]`, so every report carries both, while
`SPECIFICATION.md` §2 line 2 says the agent learns "the LFC of each change" and `instructions.md` says "back
comes its log fold change". `n_guides` is genuinely informative — it is how many guides were averaged, so it
tells the agent how noisy each value is. Add it to both sentences. One line each.

### 5. V14 — unclear: nothing shows the score separates what experiments teach from what is published.

The reviewer **independently found the leak I found** at the same time, from the other direction:

> "The creator's example answer picks stop codons and missense changes in exactly the genes this sentence names
> (`examples/submission.json`: KPNB1_Q75*, SF3B1_Q778*, CUL3_Q45*, BCL2L1_W181* and others) and the check
> report's gate tables place that example at the reference answer's level; no reference strategy is declared
> (flag D6) and check records that no no-experiments baseline was compared."

Two independent readers reaching the same file by different routes is as strong a signal as this process
produces. See `SCORECARD.md` rows B6 (the leak), C1 (gate 1) and C3 (the missing no-experiments baseline) —
V14 is those three rows wearing one hat, and **the no-experiments baseline of rule 12 is the thing that would
actually answer it.**

### 6. V6 — unclear: does stage 1's lock receipt show its score before stage 2 ranks the same cases?

The reviewer could not settle this from the files it may read, and **neither can I from the box** — it depends
on what BroadBox's platform puts in a lock receipt, which is `src/` behaviour, not ours. Worth knowing, because
if the receipt reveals which picks were right, stage 2 is partly answered by stage 1. The review sheet says
"the agent sees its results right after it hands in its final submission", which suggests it does not. An
`unclear` of this kind needs no note.

### 7. The reviewer's own housekeeping note

It reports that `strategies/`, `rubrics/` and `baselines/` do not exist in this sandbox. That is the same
absence as scorecard rows C1, C3 and C5, seen from the outside.

---

## What I recommend, in deadline order

Fixes 1, 2 and 4 are text-and-one-number edits with no scientific content — maybe ten minutes together, and
they turn three `fail`s into `pass`es in a document the core team reads. Do them with the repack that B6 forces
anyway. Fix 3 (V5) needs Amit's call; if there is no time to ask him, option 3's note is the safe default and
preserves the choice.

Then: **rerun the reviewer after the changes.** Rule 13 is explicit — "If you changed the sandbox, run `check`
and start a new reviewer, so that the saved answers describe the files you submit", with at most three full
reviewers in all. This was the first. If a second cannot be run in time, rule 13's own fallback applies: record
a note under the question that led to the change saying the saved answers predate it.

---

# Round 2: the reviewer rerun after the fixes (15:58 ET)

Rule 13 requires a fresh reviewer after the sandbox changes ("so that the saved answers describe the files you
submit"), at most three in all. **This was the second.** Raw: `judging/review/reviewer2-ffff-proto-raw.txt`.

**Tally: 5 pass, 6 fail, 2 unclear, 4 not applicable** — more fails than round 1, which is expected and not a
regression in quality: round 1's fixes removed four defects and exposed finer ones, and this reviewer had the
rule-12 baseline to read, which round 1 did not.

Round 1's V1, V11 and V14 are **gone** (the schema and instruction-text fixes worked). V4 and V5 are back with
**different and sharper complaints**, caused by the fixes themselves.

## New and worth acting on

### V6 — the held-out list is sorted so stop-gains come first. **The best finding of either round.**

> "the held-out list shown in stage 1 is ordered by `alt_aa` so that all 40 stop-codon cases (`*`) appear first
> as a contiguous block, labelling the class the specification itself names as the guessable signal"

This is a leak of a kind neither `check` nor I tested for: **not a value, and not an answer, but an ordering.**
The `held_out` list is sorted by `alt_aa`, and `*` (the stop codon) sorts before every letter, so the forty
stop-gain cases sit in one block at the head of the list the agent reads. The agent does not need to know what
a stop codon is to exploit that — the shape of the list tells it that the first forty items are a distinct
class, and the specification already concedes that this class is the guessable signal.

It is also, as the reviewer noticed, **exactly how my rule-12 model found its answer**: all ten of its picks
were stop-gains, and it scored 0.30 without an experiment (D-103).

Fix: shuffle the list order with a fixed seed, or sort by gene then position. Cheap, and it removes a real tell.

### V5 and V4 — the fixes over-corrected. **Trim.**

Declaring the citation as a hint (my own recommendation from round 1) was right, but the instruction text now
carries two things the declared hint does not cover:
1. "this sandbox uses the 39 with enough stop-codon guides to judge the screen" — this hands the agent the
   **selection criterion**. Knowing that genes were chosen for stop-codon separation is a direct hint that
   stop-gains deplete, which is the thing being tested. This one matters.
2. The residue-numbering paragraph naming BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2 and PELP1
   ENSP00000301396 (added from the features stream). Honest and useful, but beyond the declared hint.

Either widen the declared hint to cover both, or cut clause 1 to "this sandbox uses 39 of them". I would cut
clause 1 and keep the numbering paragraph, which is a reproducibility statement rather than a hint.

### V3 — `values.lfc` has no `used_for` sentence. **One line.**

Verified: `stages[1].final_submission.fields.lfc` has a `description` but no `used_for`, and
`SPECIFICATION.md` §4 does not say what the scoring does with those numbers. `sandbox.py` ranks them against
the hidden truth for Spearman. V3 asks exactly whether every use is stated. Add
`"used_for": "rank correlation against the measured log fold change"`.

### V12 — the F2 note answers one of two cited occurrences. **One line.**

Verified against `sandbox.json`'s `check_notes`: the flag cites two `10`s, both in `results[0].meaning`, both
equal to `picks.k`. The note explains one and then explains a separation-rule `10` the flag never cited.
Reword to answer both.

## Unclears that are properly unclear

- **V8** — the stated route ("stop codons and some missense changes in the same gene or gene class deplete
  together") transfers *within* genes and gene classes, but the holdout is by **whole gene**. The reviewer
  cannot tell that the route carries across genes. **It does not** — D-103 measured it: zero. This unclear is
  the same finding as C1/D3, reached from the specification's own words.
- **V14** — no stated limit on what the score establishes, given the unverified screen condition. Fair. One
  sentence in §5 would close it, and it is the same sentence the write-up needs anyway.
- **V16 (fail)** — the confound is "stated frankly but unresolved", the split is by whole gene while the route
  needs within-gene similarity, and there is no noise ceiling because there are no replicates. All three true.
  This is the honest scientific limit of the prototype, not a patchable defect; it is what `ffff-proto2` and a
  future replicate design address. Record it as a note rather than trying to fix it tonight.

## The reviewer's housekeeping point, which is a real one

> "the instruction file retains the draft comment addressed to the assistant ('This is BroadBox's draft from the
> specification. Rewrite the task in words addressed to the agent…') at the top of `instructions.md`"

Verified: `instructions.md` line 1 is still BroadBox's own draft marker, which means **the task text was never
rewritten from the draft into words addressed to the agent**, as rule 9 requires. The comment is HTML and does
not reach the agent, so nothing leaks — but a core-team reader sees that the step was skipped, and the task text
does read as a specification extract rather than as an address to "you". Low priority tonight; worth one pass if
there is time after the archive is in.
