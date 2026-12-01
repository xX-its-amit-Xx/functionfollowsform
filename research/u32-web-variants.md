# u32: two variants for internet access in ffff-proto3, and the leak declared in the default (2026-12-01)

Folder: `starter/sandboxes/ffff-proto3/`. Backup of the finished box before this unit touched it:
`starter/sandboxes/ffff-proto3.backup-u32/` (whole-folder copy, taken first). Nothing in `starter/src`,
`starter/tests`, `ffff-proto` or `ffff-proto2` was touched, and `DECISIONS.md` was not edited.

## 0. The answer first

The box now ships **two variants** - BroadBox's word for versions of one task that differ only in settings it
allows a variant to set. `web` is the **DEFAULT** and has internet access **on**; `no_web` has it **off**. The
targets (HNRNPU, MED12, NFE2L2), the question, the answer format and every score are byte-identical between
them, which is what BroadBox requires: a different answer format or a different scoring would be a different
task and `check` would fail.

`uv run broadbox check` runs every variant in one pass: **78 tests, 42 passed, 0 hard failures, 0 errors, 5
flags, 15 skipped, 16 not run in this version**, for BOTH variants. Two flags are new and both come from this
change. `uv run broadbox pack` then produced a public archive of **12 files, 28,697 bytes** and a private
archive of **7 files, 28,928 bytes** (digests in section 4). A fresh extraction of the public archive leaks
no held-out value and no truth label (section 5).

### Abbreviations, spelled out here because this file is read on its own

**LFC** = log2 fold change: the base-2 logarithm of how much rarer or commoner a guide RNA became during the
screen; LFC -1 means half as common, so negative means the edited cells were lost. **Variant** = in BroadBox,
one of several versions of a single task, differing only in fields BroadBox lists as settable per variant.
**GET** = the HTTP request that asks a web server for a document and sends nothing but the address; the
plainest possible read, which is why "retrievable by one unauthenticated GET" is the strongest form of the
leakage claim. **Unauthenticated** = no login, no key, no account. **CC BY 4.0** = Creative Commons
Attribution 4.0, a licence that lets anyone copy and redistribute the data provided they credit the authors -
so the data cannot be made unavailable to an agent by any action of ours. **MCC** = Matthews correlation
coefficient, the ordinary correlation computed between two columns of zeros and ones (here the submitted
labels and the true ones); it replaces accuracy because "fatal" is the minority answer. **Zenodo** = CERN's
public repository for research data, where the Hanna et al. screens were deposited.

## 1. What was asked, what changed mid-unit, and what was built

The brief asked for two variants with `no_web` as the default. **A correction arrived from Amit while the unit
was in progress and reversed that**: internet access is ON by default, so `web` is the default and `no_web` is
the alternative. Both variants stay; only which one is the default flipped. His reasoning, relayed: the honesty
requirement matters MORE under that arrangement, "because the leaky configuration is the one people will run
without thinking". The built box follows the correction.

Three files changed, and nothing else:

| file | change |
|---|---|
| `sandbox.json` | new `variants` array: `web` first, with `web_access: {"reason": ...}`; `no_web` second, with `web_access: false`. Two new `check_notes` (E16, F1), both `"by": "assistant"`. The stale `measured` blocks of the B5 and B10 notes deleted so `check` rewrites them (section 3). |
| `instructions.md` | a new agent-visible section at the top, before the task, stating the leak (section 2). |
| `SPECIFICATION.md` | the same statement at the top, plus the per-variant `Label (variant-name): value` lines BroadBox requires for a line that differs. |

`variants` holds only fields REFERENCE's "Variants" section permits (`settings`, `budget`, `framing`,
`instructions`, `web_access`, `repeats`, `giveaway_words`, `told`, `experiment.price`, `experiment.limit`,
`experiment.one_at_a_time`, `limits.run_minutes`). This change uses exactly one of them, `web_access`. No
`private/variants.json` was needed, because neither variant has a hidden setting.

**Which one BroadBox treats as the default: the first listed.** No variant is named `default`; `web` is listed
first and `check` reports it first, writes `.broadbox/agent-view/web/` first, and its opening message reads
"The web can be reached from this run." `no_web`'s reads "The web cannot be reached from this run." Both were
verified by reading the generated opening messages, not inferred. (A stale `.broadbox/agent-view/default/`
folder from the pre-variant run was removed; `.broadbox/` is generated output and is not packed.)

## 2. The honesty requirement, and why it is the point of the unit

The text now at the top of **both** `instructions.md` (agent-visible) and `SPECIFICATION.md` says, in these
terms:

- The held-out LFC values are **public**: Hanna et al. 2021, repackaged on Zenodo as the record
  `4_HannaClinVarGenes2021`, CC BY 4.0. It has been verified (D-029) that a comparable score file - one column
  of amino-acid changes beside one column of scores, **which is the answer-key format itself** - is retrievable
  from a public database by **a single unauthenticated GET, no login, in about 0.32 seconds**.
- Therefore **under the default `web` variant, stage 1 (the fatal/not labels) and stage 2 (the predicted effect
  sizes) are RETRIEVAL, NOT DISCOVERY**, and a high score on either is not evidence that the agent discovered
  anything.
- **Only `no_web` yields a stage 1 or stage 2 score that measures discovery**, and that is written as a
  **limitation of this public-data build, not a feature of it.** The honest fix is an evaluation set that was
  never published - option (a) of D-025, the unpublished Broad screen set - which this box does not have.
- The default is web-on anyway because of stage 3 and mechanism: the evidence for a causal chain running from
  one amino-acid change to a dead cell is spread across papers, protein-interaction databases and
  functional-assay records, and **no single source joins them**, so what is exercised there is **ASSEMBLY**,
  which cannot be retrieved.
- **`web_access` is a DECLARATION, not an enforcement.** BroadBox's own `serve` output says the sandbox "does
  not allow the web, and the opening message says so. Nothing here enforces it": the ready-made settings switch
  off each agent program's web tools, but an agent with a shell can still reach the network. So `no_web` is
  written throughout as a rule the runner is asked to honour, and nowhere as a wall. This is also part of why
  defaulting to on is the more honest arrangement - a wall that is only a sign is worse than an open door with
  a sign on it, because it invites a reader to trust a guarantee that does not exist.

**Why this had to be written into the agent's own text and not only the specification.** A specification is
read by a reviewer; the instruction file is read by the thing being measured. An agent that is not told the
answer key is public will either fail to find it (and the box over-reports its difficulty) or find it and not
know that finding it is not the task (and the box over-reports its score). Telling it converts a hidden
confound into a declared one. The generalisable principle is the one behind a pre-registration in clinical
research: a measurement's meaning depends on what was knowable before it was taken, so what was knowable has
to be written down beside the number, not reconstructed afterwards.

**The deeper principle, which transfers past this box.** A benchmark whose answers exist in public is not
measuring the capability it names; it is measuring overlap between the model's reach and the answer's
location. Every contamination argument in machine-learning evaluation is this same argument, and the only
structural cures are the two D-025 names: hold out data that was never published, or score something that no
single source contains. Blocking the network is a third, weaker cure, because it relies on the runner's
cooperation rather than on the data.

## 3. What `check` said, and the two new flags

Before this unit: 3 flags (B5, B10, D2), 1 without a note (D2, awaiting the scientist). After: **5 flags**, and
**both new ones come from this change.**

1. **E16, NEW, and it is a question for the SCIENTIST.** BroadBox's words: "Web access is on, and
   `elsewhere.reports` is `published`: an agent could look up or compute what an experiment returns without
   paying for it." This is the leak itself, raised automatically by BroadBox the moment `web_access` is on
   while `elsewhere.reports` says the data are published. It is answered with a note drafted by the assistant
   and marked `"by": "assistant"`, carrying the measured retrieval fact (one GET, no login, HTTP 200,
   text/csv, 0.32 s, columns `hgvs_pro` and `score`; D-029), the statement that stage 1 and stage 2 are
   retrieval under this variant, and the reason the default is nevertheless on. **BroadBox explicitly does not
   count an assistant note as answering this flag** - its report says "A note with `"by": "assistant"` does not
   answer this question: it needs the scientist." So the draft is in `sandbox.json` for Amit to confirm or
   correct in his own words, and the status line now reads **"Not ready for review: 1 flag without a note"**
   pointing at E16. The D2 advisory is untouched and its draft note is exactly as u31 left it.
2. **F1, NEW, and it is for the ASSISTANT; answered.** "The agent's instructions name 3 thing(s) that do not
   exist in the run: `web`, `no_web`, `4_HannaClinVarGenes2021`." F1 checks that names in creator text
   correspond to something the run actually has. All three are intentional: only one variant exists in any one
   run, but the honesty statement cannot be made without naming the variant the agent is NOT in - naming only
   the active one would let a reader of the `web` instructions believe its score measures discovery, which is
   the exact misreading the lines exist to prevent - and `4_HannaClinVarGenes2021` is a citation that lets a
   reader check the provenance for themselves, not a path in the run. Noted with `"by": "assistant"`.

**A third, procedural thing `check` reported and the fix is worth recording.** After variants were added, B5
and B10 were reported as "new again" with "The measured values changed since this note was written". The cause
is not that any measurement changed - the request format is still 7,015 bytes and the example answer still
4,509 - but that `check` now keys each note's `measured` block **per variant** (F1's came back as
`{"web, unknown_name": ..., "no_web, unknown_name": ...}`), so the old flat keys no longer match. BroadBox's
own documented remedy was followed: delete the note's `measured` entry and let `check` write it again. **The
note texts were not altered**, and D2's note and its `measured` block were not touched at all.

**So this change adds exactly two flags, one of which it also answers.** It adds no hard failure and no error.
Net effect on readiness: the box still reads "Not ready for review", but for one more reason than before -
E16 now waits on Amit beside the open D2 advisory.

## 4. Pack

`uv run broadbox pack`, after `check` reported 0 hard failures and 0 errors:

| archive | files | bytes | sha256 |
|---|---|---|---|
| `ffff-proto3.public.tar.gz` | 12 | 28,697 | `95a419e9182befc5e1f071281ede23d128eb042d8a20e7234eb9ba333d2169dc` |
| `ffff-proto3.private.tar.gz` | 7 | 28,928 | `afc51f0e4d6dbb0e4fa4c4fab5acd84f772d33e4ac9a3f3c29c6d7a087c18cc1` |

Both digests were **recomputed from the files on disk** with `Get-FileHash -Algorithm SHA256` and agree with
what `pack` printed, so they are digests of the archives themselves and not of what `pack` intended to write.
The public archive grew from u31's 24,789 bytes to 28,697 (the new instruction and specification text). **The
private archive is byte-identical to u31's** - same file count, same size, same digest - which is the expected
result and also a useful check: no private file was touched, so nothing about the hidden truths moved.

## 5. The leak check on the packed public archive

The public archive was extracted into a **fresh, empty folder** in the session scratchpad and read by a script
kept **outside** that folder, run as `uv run python -P <script> <extracted dir> <private dir>`. `-P` keeps the
script's own directory and the current directory off `sys.path`, which is the part that stops a planted
`json.py` in a download folder from running on `import json`; `-I` would do that too but also removes the user
site-packages this box needs, so `-P` is the house rule here. What was checked, and the result:

1. **No private member.** The 12 public members are `sandbox.json`, `sandbox.py`, `instructions.md`,
   `SPECIFICATION.md`, `public.json`, `strategies/plays.py`, `examples/request.json`, `examples/report.json`,
   `examples/submission.json` and the three `examples/refused/*.json`. **No `private/` entry of any kind**, no
   `lfc.csv`, no `*_cases.json`, no `case_meta.json`, no `reference.json`, no `HIDDEN.md`.
2. **No held-out LFC value at usable precision: 0 hits.** Each of the 112 held-out changes' true LFC was
   searched for as a whole-number token in every public file, with and without its sign, at the 4 decimals the
   truths are stored at and at full `repr`. **0 hits.**
3. **Four 3-decimal coincidences, the same ones u31 documented, and all harmless.** At 3 decimals the search
   finds `0.041` (in `sandbox.py` and `SPECIFICATION.md`), and `0.173`, `0.097` and `0.195` (in
   `SPECIFICATION.md`): D-023's Spearman rho, D-040's panel-wide per-pair fatal rate, the standing missense bar
   at a looser gate, and BroadBox's own 95th-percentile guessing bar. The four held-out changes they collide
   with (`MED12_R483*`, `HNRNPU_D65N`, `HNRNPU_V196I`, `HNRNPU_E437K`) are **all NOT FATAL**, and **0 of the 23
   fatal held-out cases has an LFC within 0.25 of zero** (re-measured in this run), so a small number in prose
   can only ever collide with a tolerated change. Nothing was added by this unit at this precision: of the four
   numbers the new text introduces (`0.32`, `2021`, `4.0`, `200`), **none equals any held-out truth.**
4. **No per-case truth label.** Every public JSON file was walked for a number keyed by a held-out case
   identifier. Only `examples/submission.json` has them: **224 entries** (112 labels + 112 predicted values),
   whose only distinct values are **`0.5` and `-1.5`**, BroadBox's own placeholder constants.
5. **The example answer is not the true answer.** It calls all 112 changes fatal (0.5 counts as fatal), of
   which **23 really are**, so it agrees on 20.5% - and because it is a constant answer its MCC is undefined,
   so under this box's scoring its headline is `not_comparable` and cannot even be read as a score. Its 112
   predicted values match a true value exactly in **0** cases.
6. **No line of `HIDDEN.md` appears verbatim in any public file: 0.**
7. **The reference answer's label string appears nowhere verbatim: 0 hits** (BroadBox's own E3 test, which is
   the authority on this, passed).

**What these tests would miss, said because a negative result is the easiest kind to get by accident.** A
rounded, rescaled or re-encoded copy of a truth (BroadBox says the same of its own E3); a truth reconstructable
by reasoning over two allowed experiments, which BroadBox lists as not tested; and the structural leaks of
D-105 - the order, length and grouping of a public list drawn from hidden data, which no automated test of ours
looks for. **And one that this unit makes newly important and that no file-level test can reach: under the
`web` variant the entire answer key is one HTTP request away, so the leak is not in the archive at all.** A
leak check on the package is the wrong instrument for it, which is exactly why it is written into the
instructions instead of tested for.

## 6. What is still open

- **E16 needs one sentence from Amit**, like D2. The draft is in `sandbox.json`; confirming it means removing
  `"by": "assistant"` so the words become his. Not done here, for the same reason u31 gave for D2: putting the
  assistant's reasoning in the scientist's voice is the one shortcut that would make the record untrustworthy.
- **D2 is unchanged and still open.** Not touched by this unit.
- No trial agent was run under either variant, so **what a model scores on stage 1 and stage 2 with the web
  actually available is not measured.** Given section 2, that measurement is now the one worth having: it would
  turn the retrieval argument from a verified capability (the file can be fetched) into a demonstrated outcome
  (an agent fetches it and scores). There is still no `baselines/no-experiments.json`, so D5's model-prior part
  did not run.
- Docker full mode has not been run.
- The screen-condition assumption of u15 is unchanged and remains the single most important unverified
  assumption in the box, and it bites NFE2L2 hardest.
