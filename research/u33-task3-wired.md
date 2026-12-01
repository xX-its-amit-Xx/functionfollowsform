# u33: task 3 becomes a scored, judgeable mechanism stage, wired to the teammate's judge (2026-12-01)

Folder: `starter/sandboxes/ffff-proto4/`, built as a copy of `ffff-proto3`. Backup of proto3 taken first, before
anything was touched: `_backup/ffff-proto3-pre-u33/` (whole-folder copy). **`ffff-proto3` was not modified**, nor
were `starter/src`, `starter/tests`, `sandbox_eval`, `ffff-proto`, `ffff-proto2` or `DECISIONS.md`. One file
outside the new box was added (`harness/judge_run.py`) and one was edited (`INTEGRATION.md`, two lines, because
it said the box and the scorer were not wired together and that is no longer true).

## Words spelled out, because this file is read on its own

**LFC** = log2 fold change: the base-2 logarithm of how much rarer or commoner a guide RNA became during the
screen. LFC -1 means half as common, so negative means the edited cells were lost. **Base editor** = a protein
machine that chemically converts one DNA letter in a living cell without cutting the DNA; the one used here
turns cytosine (C) into thymine (T), which can swap one amino acid in the protein the gene makes.
**Guide RNA** = the short RNA that steers that machine to one spot in the genome, and whose barcode is counted
to see whether the cells carrying it survived. **MCC** = Matthews correlation coefficient: the ordinary
correlation between two columns of zeros and ones (here the submitted fatal/not labels and the true ones); it
replaces plain accuracy because "fatal" is the minority answer. **Variant** = in BroadBox's vocabulary, one of
several versions of a single task that differ only in settings BroadBox allows a variant to set (here, internet
access). **Stage** = a part of the answer handed in and locked before the next part is shown. **`evaluate()`** =
the Python function a BroadBox sandbox supplies to turn an agent's answer into numbers; it is ordinary
deterministic code with no network. **Judged result** = a BroadBox result scored by people or by a model rather
than by code; this version of BroadBox cannot load a judge's answers, so such a result shows as `pending`.
**JSON** = the text format of nested objects and lists that every file here uses. **JSON Schema** = a format for
saying what shape a piece of JSON must have, which BroadBox enforces before our code sees the answer.

## 0. The answer first

Task 3 is no longer a block of free text that a person reads. It is now **two halves that are deliberately kept
apart**:

1. **A part deterministic code scores.** Three fields, `class_HNRNPU`, `class_MED12` and `class_NFE2L2`, each a
   table of numbers over that protein's whole held-out list: for every held-out amino-acid change, the mechanism
   class written as its position in the public list `mechanism_classes` (now in `public.json`, 7 items). Only the
   changes the agent labelled fatal in stage 1 are read as mechanism claims; the rest are expected to be
   `unexplained`.
2. **A part a judge reads and our code does not.** `mechanisms`, a JSON record of at most 6 cited sources (each
   with how it was read and how strong that makes it) and at most 12 per-change entries (the molecular event in
   at most 90 characters, the evidence ids it rests on, a confidence); plus `alternatives`, up to 500 characters
   on the competing classes weighed and what would separate them. Both are declared `role: reviewed` and
   `evaluate()` never touches them.

`evaluate()` scores exactly two things and reports three more as numbers to read: `mechanism_consistency` (did
the agent leave the changes it called survivable at `unexplained`), `mechanism_class_mix` (is the MIX of classes
consistent with what this panel can show), and `share_destabilisation`, `share_lost_interface`,
`share_unexplained` with direction `none`. The reasoning score, `mechanism_reasoning`, is declared as a judged
result with the rubric `rubrics/mechanism.json`, stays `pending` in the box, and is produced after the run by
`harness/judge_run.py`, which imports the evaluation workstream's `mechanism_judge` and writes `judge.json`
beside the run. **It is never merged into any molecular number.**

`uv run broadbox check`: **78 tests, 42 passed, 0 hard failures, 0 errors, 6 flags, 14 skipped, 16 not run in
this version**, for both variants (`web`, the default, and `no_web`). `uv run broadbox pack`: public archive 13
files / 42,049 bytes, private archive 7 files / 28,928 bytes (digests in section 6). The leak audit on the packed
public archive is clean, 0 of 7 surfaces failed (section 7, printed verbatim).

## 1. Why the mechanism stage cannot be graded on being right, and why that is not a dodge

A base-editing screen measures one thing: **how much a guide's barcode became rarer**. A population of edited
cells can become rarer because the cells killed themselves (apoptosis, in which the mitochondrial outer membrane
is punctured by the BAX and BAK proteins, releasing cytochrome c and switching on the caspase proteases that cut
the cell apart), or by another route of death, or because they divided more slowly, or arrested, or became
senescent, or differentiated. **The log fold change is the same number in every one of those cases.** It carries
no information about which route was taken (`DECISIONS.md` D-018).

So the oracle that grades tasks 1 and 2 - the table of measured LFCs - is not a weak grader of task 3; it is not
a grader of task 3 at all. Any per-case "mechanism truth" we wrote into `private/` would be our own guess wearing
the costume of a measurement, and a score against it would reward the agent for guessing the same way we did.
The second route to the same conclusion is the one the teammate's judge takes from the other side: a language
model asked "does BRCA1 C64Y disrupt BARD1 binding?" answers from its training data, which contains published
answers, so its verdict measures how well-read the model is, not how well the agent reasoned.

**This is the generalisable point, and it is not about biology.** A measurement grades only the question it can
distinguish. Depletion distinguishes "fewer cells" from "the same number of cells"; it does not distinguish
*why*. The same error has a name in every field that measures: a proxy outcome scored as if it were the outcome
of interest. It is why a clinical trial powered on a biomarker cannot answer whether patients live longer, and
why a benchmark that scores an answer string cannot tell a model that reasoned from one that remembered. The
discipline is identical in all three: name what the instrument can separate, and score only that.

What remains scorable without a mechanism truth is **the shape of the answer and the shape of the distribution**,
plus **whether the reasoning is grounded in the evidence the agent itself cited** - which a judge can read
without knowing the truth at all. That is what this box now does.

## 2. The stage-3 field, exactly as built, and the two things it refuses to do

```
stages[2] "mechanism", budget 0
  class_HNRNPU  values over public:held_out_HNRNPU, min 0, max 6   (scored)
  class_MED12   values over public:held_out_MED12,  min 0, max 6   (scored)
  class_NFE2L2  values over public:held_out_NFE2L2, min 0, max 6   (scored)
  mechanisms    json {sources[<=6], entries[<=12]}                 (role reviewed, required false)
  alternatives  text, max_chars 500                                (role reviewed)
```

The public class list, in `public.json` and therefore visible to the agent, in this order:

| number | class | what it means |
|---|---|---|
| 0 | `lost_interface` | the change sits where this protein touches a named partner, and that contact is lost |
| 1 | `misfolding_or_destabilisation` | the fold itself fails, or the protein is degraded |
| 2 | `mislocalisation` | the protein is made but ends up in the wrong compartment |
| 3 | `splicing_or_rna_level` | the damage is to RNA, not to the folded protein |
| 4 | `dominant_negative_or_toxic_gain` | the altered protein is actively harmful, not merely absent |
| 5 | `all_partners_lost_normal_abundance` | every tested partner goes at once at normal abundance: an upstream cofactor or nucleotide defect, NOT one lost interface |
| 6 | `unexplained` | the evidence does not separate the routes |

**There is no catalytic or active-site class, and that is a measured decision, not an oversight** (D-020). Zero
of the 3,537 measured positions across the panel's 47 genes fall inside a UniProt **Active site** annotation,
while Binding site (19) and Domain (463) are non-zero on the same code path, so the zero is a property of this
gene set - receptors, apoptosis regulators, splicing factors and scaffolds, not metabolic enzymes - rather than a
broken query. A class that can never be right here but can still be guessed into would only raise the floor an
answer reaches by luck.

**Class 5 exists because the plausible answer is sometimes the wrong one** (D-027). The case that forced it: a
mechanism tree labelled KRAS S17N "lost interface: RAF1 + SOS1 + RALGDS", but S17 is the P-loop serine whose
side-chain oxygen holds the beta-phosphate of the bound GTP nucleotide. Lose the nucleotide and every effector
lets go at once, because they all read the same nucleotide-dependent shape. Without class 5 the only available
answer is "lost interface", which is wrong in a way that looks right.

**Two things the field refuses to do.** It does not offer a free-text class (an agent would invent a vocabulary
and nothing would be comparable), and it does not ask for a death route (apoptosis, senescence, arrest), because
section 1 says the box cannot see one and asking would invite a confident guess into a field that is then read as
if it meant something.

## 3. Why the class is a NUMBER, which is the one wart in this design

The obvious design is a per-change categorical field whose values are the class strings - a `table` or a `json`
object of entries. **We built that first, and it broke BroadBox.** The measurement, from the first `check` run of
this box:

```
78 tests: 38 passed, 0 hard failures, 6 flags, 14 skipped, 1 unchecked, 3 errors
C12, D5, D6: `check` itself failed while running this test (TypeError in `run_semantic`)
.broadbox/check-faults.log: TypeError: unsupported operand type(s) for -: 'float' and 'NoneType'
  semantic.py:1070 in _gain  ->  sign(direction) * (score - guess)   # guess = row.floor = None
```

The chain, read out of `starter/src/broadbox/check/uninformed.py`:

1. A **scored** field of an open type (`json`, `table`, `file`, `program`) is recorded as `unsupported` for
   random answers, because drawing one needs an `uninformed` hook in `public.py` that this version does not
   build.
2. `random_families()` begins `if any(n in self.unsupported for n in self.scored): return {}` - **one such field
   removes every random uninformed answer for the whole submission**, not just for itself.
3. The fallback, a fixed answer built from the repository's example, cannot help a **staged** sandbox: the example
   is keyed by stage (`{"labels": ..., "mechanism": ...}`) while the fields are named `<stage>.<field>`, so
   `_example_shape` never matches and no fixed shape exists either.
4. With no fixed and no random uninformed answers, the **floor** of the primary result is `None`. D5 - the test
   that each shortcut gains at most half of what the reference strategy gains over the floor - then subtracts
   `None` and crashes, taking C12 and D6 with it.

So the choice was: a readable class string and no uninformed baselines, no floor, and three errors inside
BroadBox; or a class **number** in a `values` table and everything works. We took the number. The cost is one
wart - the agent writes `1` and not `misfolding_or_destabilisation`, with the mapping printed in the field's own
description and in `instructions.md` - and the gains are large and measured:

- the floor and the "better than guessing" bar come back: **floor 0.0094, bar 0.1967** on `mean_missense_mcc`
  (proto3: -0.0136 and 0.1952 - the same box, so the near-equality is the sanity check that nothing else moved);
- `check` draws a **random class for every change, 100 draws**, which is the right uninformed baseline for a
  categorical answer and would have been impossible otherwise;
- every held-out change carries a class **by construction**, because a `values` field must be complete, so there
  is no entry cap to argue about and no "which changes did you choose to explain" selection effect;
- stage 3 costs 1,977 bytes for all 112 classes, which leaves room for the judge's record inside the 8 KB an
  agent may type in one call (section 5).

**The generalisable lesson, and it is about building on someone else's harness.** The constraint that decided
this design is not in the documentation; it is in the harness's own baseline-drawing code, and it only announced
itself as a crash in an unrelated test. When a platform's reference manual and its implementation disagree about
what a feature costs, the implementation wins, and the cheapest way to find out is to build the smallest version
and run its own checks before writing the surrounding text. We rewrote three files' prose once because of this;
had we written the specification first, we would have rewritten five.

## 4. What `evaluate()` scores, and the evidence under each number

`sandbox.py`'s `_mechanism()` reads only the class tables and the agent's own stage-1 labels. It never reads the
`mechanisms` record (that is the judge's), and it holds no mechanism truth.

| result | what it is | why it is scorable without a mechanism truth |
|---|---|---|
| `mechanism_consistency` | share of the changes the agent labelled NOT fatal that it left at `unexplained` | naming a death mechanism for a change you yourself called survivable is a contradiction **inside the agent's own answer**; no external truth is needed to see it |
| `mechanism_class_mix` | share of two distributional checks met, over the fatal-labelled changes given a class other than `unexplained` | the panel's own measurements constrain the MIX even where they say nothing about any single change |
| `share_destabilisation`, `share_lost_interface`, `share_unexplained` | the mix itself, direction `none` | numbers to read, so the mix is visible instead of hidden inside one score |

**The two checks of `mechanism_class_mix`, and the only evidence that supports them.** (a) Destabilisation is used
at least as often as lost interface. In these screens, measured over 2,181 fatal and 11,878 non-fatal scorable
missense changes, the destabilisation probes are enriched **2.29x** (a buried polar group introduced) and
**2.15x** (buried bulk of 60 cubic angstrom or more) among fatal changes, while a real biological interface
reaches only **1.15x** in the same rows with the same labels (D-306); independently, measured paired abundance
and binding assays in KRAS give about **807** destabilised-or-degraded variants against **65** that lose a named
partner, about 12 to 1 (D-027). (b) No single class takes more than **0.70** of them, because nothing measured
here supports one route explaining almost every death. Fewer than four such changes and the result is
`not_comparable`, not zero.

**`unexplained` is never a penalty.** It is reported as its own number because on a readout that cannot see the
death route it is frequently the correct answer, and an agent that uses it where its evidence runs out is being
honest rather than weak. `mechanism_coverage` - "what share of your fatal calls did you explain" - was designed
and then **deleted**, because it is the same thing as penalising `unexplained` with a friendlier name.

**What the mix check does NOT catch, stated because a weak test is easily mistaken for a strong one.** It detects
a *degenerate* distribution, not a *wrong* one. Measured in the check report of this box:

| answer | `mechanism_class_mix` | `share_lost_interface` | `share_unexplained` | `mechanism_consistency` |
|---|---|---|---|---|
| `all_ones` (every change fatal, every class `lost_interface`) | **0.00** | 1.00 | 0.00 | not comparable |
| BroadBox's random classes, median of 100 draws | **1.00** | - | - | - |
| `uninformed` play (coin-flip labels, random classes) | 1.00 | 0.14 | 0.18 | 1.00 |
| `neighbour_scan` (the reference strategy, `unexplained` throughout) | not comparable | - | 1.00 | 1.00 |
| `stop_gain` shortcut (`unexplained` throughout) | not comparable | - | 1.00 | 1.00 |
| the reference answer in `private/reference.json` | **missing** | missing | missing | missing |

The gaming answer scores 0 and a random assignment scores 1. **Nothing in this box can tell a researched class
assignment from a random one** - only the judge can, and only by asking whether the claim is grounded in the
evidence the agent cited. The last row is deliberate: `private/reference.json` holds the true labels and the true
log fold changes and nothing else, so every mechanism result reads `missing` for the reference row. A reference
answer for this stage would be an invented per-case mechanism truth, so its absence is the honest record of
section 1.

## 5. Sizes, and where the entry cap of 12 comes from

An agent may type 8,000 bytes in one call, and a stage is submitted in one call. Measured, not assumed:

| what | compact bytes | with one space of indentation |
|---|---|---|
| the 112 class numbers (all three proteins) | 1,977 | 2,441 |
| the LARGEST stage-3 answer the schema permits (classes + 12 entries at full length + 6 sources at full length + 500 characters of alternatives) | **5,858** | **7,196** |
| `examples/submission.json`, stage 3 as written | 2,716 | - |
| `examples/submission.json`, all three stages concatenated (what B5 flags, and what no single call ever sends) | 7,134 | - |

So even a pretty-printed maximal answer fits with about 800 bytes to spare. **The cap of 12 entries was chosen
from that arithmetic and deliberately not from the data**: a cap set near the number of held-out changes that are
really fatal would itself be a hint about the answer, which is the same structural-leak class as D-105 (the
order, length and grouping of a public list drawn from hidden data).

## 6. `check` and `pack`

`uv run broadbox check`, both variants in one pass: **78 tests, 42 passed, 0 hard failures, 0 errors, 6 flags, 14
skipped, 16 not run in this version.** Per variant: `web` 42 passed with 6 flags, `no_web` 43 passed with 5 (E16
is web-only); 0 hard failures and 0 errors in both. The final `check` and `pack` were run as
`uv run --no-sync`, because a sibling session has a live BroadBox run on proto3 (`runs/r_8ba33fca7f07`, started
18:06) and the running `broadbox.exe` holds the shared virtual environment's script open, so uv's reinstall
fails with "Access is denied". `--no-sync` skips that reinstall and uses the already-installed package; it
changes nothing about what is checked. Nothing of that session's was touched. The same 42 passes as proto3. Status line: *"Not ready for review: 1 flag
without a note"*, which is **E16** - the declared leak, which BroadBox says needs the scientist and which an
assistant's note explicitly does not answer. That note is drafted in `sandbox.json` exactly as u31 and u32 left
it and **was not rewritten, nor put in Amit's voice**.

The six flags, and who owns each:

| flag | owner | state |
|---|---|---|
| E16 web access with published results | the scientist | drafted note, `"by": "assistant"`, **still open** - needs one sentence from Amit |
| D2 the reference strategy is not above uninformed answers | scientific advisory | u31's note, untouched; its measured block untouched |
| B5 the example answer uses over half the typed limit | assistant | note rewritten with the new per-stage sizes of section 5; stale `measured` deleted so `check` rewrote it |
| B10 the request format is over 5,000 bytes | assistant | u31's note, unchanged and still true |
| F1 creator text names things the run lacks | assistant | u32's note, unchanged (`web`, `no_web`, `4_HannaClinVarGenes2021`); stale `measured` deleted |
| F2 a literal number in creator text equals a configured value | assistant | **new note**: the two hits are both `CC BY 4.0`, the licence name, which BroadBox matches against the 4-character minimum length of the record's `cite` and `change` strings. Writing it as the variable BroadBox suggests would make the licence name change if that minimum ever did |

No `check_note` that carries a scientific judgement was written or altered, and none is attributed to anyone.
The two rewritten notes (B5, F2) are arithmetic and naming.

`uv run broadbox pack`, after `check` reported 0 hard failures and 0 errors:

| archive | files | bytes | sha256 |
|---|---|---|---|
| `ffff-proto4.public.tar.gz` | 13 | 42,049 | `3c26f3d0e495e02f2eafa782cd3fbd2091f28babebf24438cdb7e17d29d4d2ef` |
| `ffff-proto4.private.tar.gz` | 7 | 28,928 | `afc51f0e4d6dbb0e4fa4c4fab5acd84f772d33e4ac9a3f3c29c6d7a087c18cc1` |

Both digests were recomputed from the bytes on disk with `hashlib.sha256`, so they are digests of the archives
themselves and not of what `pack` intended to write. The public archive grew from proto3's 28,697 bytes to 42,049
(the new stage-3 schema, the rubric file, the longer instructions and specification) and gained one member,
`rubrics/mechanism.json`, for 13 in all. **The private archive is byte-identical to proto3's** - same file count,
same size, same digest `afc51f0e...` - which is the expected result and also a useful check: no private file was
touched, so nothing about the hidden truths moved, and in particular no mechanism truth was added.

## 7. The leak audit, verbatim

`python -P harness/leak_audit.py --box ffff-proto4`, exit status 0:

```
Dropped as coincidence: 18 of 112 values also occur on a measurable row (or are the public fatal cut), so a text match on them proves nothing
Box          : ffff-proto4
Truth loaded : 112 distinct log fold changes, 112 labels, 112 case ids, reference answer yes
Searching for: 91 distinct strings (values at 4, 3 and 2 decimals, label-vector runs, the reference answer)

ok    packed public archive ffff-proto4.public.tar.gz
ok    agent-view (describe.txt, opening message)
ok    the sandbox's public files on disk
ok    agent lab folder results\20261201-213148-ffff-proto2-smoke\lab
ok    agent lab folder results\20261201-213355-ffff-proto2-smoke\lab
ok    agent lab folder results\20261201-213604-ffff-proto2-smoke\lab
ok    links from agent-visible folders into private/ or local/

WHAT THIS AUDIT DOES NOT COVER, which matters as much as what it does:
  - A trial agent started on this computer can read any file on it, private/ included.
    BroadBox says so in its own words when serving a run: the sandbox 'does not allow the
    web ... Nothing here enforces it', and the agent 'is not isolated'. Isolation in a local
    trial comes from how the agent program is launched, not from the box.
    harness/run_agent.py launches Claude Code with --allowedTools 'mcp__lab__*' and
    --disallowedTools Bash Read Write Edit for exactly this reason; an --agent-cmd you
    supply yourself has whatever tools you give it.
  - It cannot prove an agent did not reach the answers over the web: the screen data is
    public (Zenodo dataset 4, CC BY 4.0) and one unauthenticated GET away.
  - It searches for the truth as text. A leak that is transformed (ranks, a hash, a
    different rounding than 4, 3 or 2 decimals) would not be found by it.

clean: 0 of 7 surfaces failed.
```

Two readings worth adding. The three lab folders it checked belong to **proto2 smoke runs**: no agent has yet run
proto4, so "the agent's own lab folder" is checked for the wrong box, which the audit names rather than hides.
And a leak this unit could have introduced and did not: the stage-3 answer format is derived from the held-out
LISTS (their ids and their length), never from the held-out VALUES, and the one number that could have carried
information - the entry cap - was set from the byte budget for exactly that reason (section 5).

## 8. The judge, and the five things adapted to reach it

`harness/judge_run.py`:

```
python -P harness/judge_run.py --run results/<folder> --dry-run     # writes the prompts, calls nothing
python -P harness/judge_run.py --run results/<folder>               # calls the model, writes judge.json
```

**Why it is a separate program.** `evaluate()` is deterministic code with no network, and a judged result stays
`pending` because this version of BroadBox cannot load a judge's answers (`REFERENCE.md`, "Results": *"It stays
`pending` until judgments are loaded, which this version cannot do yet"*; `src/broadbox/AGENTS.md` rule 6). So an
LLM judge cannot run inside the box, and nothing in `sandbox.py` calls a model. The judge runs after the run,
outside the box, on the files `harness/run_agent.py` saved, and writes `judge.json` beside them.

**It imports the teammate's judge and reimplements none of it**: `build_prompt`, `validate_judgment`,
`aggregate`, `CRITERIA` and `write_report` come from `sandbox_eval/evaluation/mechanism_judge.py`, which was not
edited. That module is **offline by design** - its own `--dry-run` writes prompts and calls nothing, and its
`main()` takes a file of judgments it expects someone else to have produced. What `judge_run.py` adds is the one
thing it deliberately leaves out: the model call, and the join between the box's answer format and the claim
shape the module expects.

**The five adaptations, named here so nobody has to diff two files to find them:**

1. **The claim string is composed.** `build_prompt` wants one `claim` per variant. The box splits a claim in two
   - a class number in a `values` table and the molecular event in the reviewed record - so `judge_run` looks the
   class name up by position in the public list and sends `"<class>: <molecular event>"`. Reason: section 3.
2. **`alternatives` is per submission, not per claim.** The judge's rubric has an `alternatives` criterion and its
   prompt takes a list; the box has one 500-character field for the whole stage, which goes to every claim as a
   single-member list. So that criterion is effectively answered once per submission, and its per-claim mean is
   the same number repeated. Reason: 12 copies of a discriminating observation would not fit in 8 KB.
3. **`revealed_observations` is per run, not per claim.** The judge's prompt shows "measurements revealed during
   the run"; a BroadBox run reveals them per run, so the same list - every charged experiment with its request,
   its report and the rationale the agent gave **before** seeing the result, plus its notebook entries and
   refusals, capped at the box's 60-experiment budget - goes to every claim.
4. **`evidence` is resolved, not copied.** Only the sources an entry actually cited are sent, looked up in the
   record's own source list; an id the agent cited but never declared is sent as
   `"NOT DECLARED IN THE AGENT'S OWN SOURCE LIST"` rather than dropped, so the judge can see the gap instead of
   being protected from it.
5. **The sealed values never enter.** The judge is shown the claim, the cited evidence and what the run revealed,
   and nothing else - no held-out value, no truth label, no reference answer. That is the module's own rule and
   `judge_run` keeps it.

**The API key is read from the environment only** (`ANTHROPIC_API_KEY`), never from a file and never from the
command line, so it cannot reach a log or git. Without it the program exits with a message pointing at
`--dry-run`. The model is `claude-opus-5-5`, one call per claim, `max_tokens` 2,000, a refusal and unparseable
JSON both recorded per claim under `not_judged` rather than crashing the run.

**Exercised, and not exercised.** `--dry-run` was run end to end against a fixture built from the box's own
example submission: it found 3 claims, resolved their classes from the class table (1, 3 and 6, printing
`misfolding_or_destabilisation`, `splicing_or_rna_level` and `unexplained`), attached the cited sources and 2
revealed observations, and produced the judge's own prompts unchanged. **The scored path was not run: there is no
`ANTHROPIC_API_KEY` in this environment, so no model has been called and no `judge.json` with real scores exists
yet.** The no-key path was verified to stop with its message.

## 9. What is still open

- **E16 needs one sentence from Amit**, as it has since u32. Confirming it means removing `"by": "assistant"` so
  the words become his. Not done here, for u31's reason: putting the assistant's reasoning in the scientist's
  voice is the one shortcut that would make the record untrustworthy.
- **D2 is unchanged and still open**, and remains the scientist's judgement.
- **No agent has run proto4.** So what a model scores on the mechanism stage, and what the judge then says about
  its reasoning, is unmeasured. That is now the measurement worth having: the box's stage-3 numbers have been
  exercised only by the five scripted plays and BroadBox's own uninformed answers.
- **The judge's model call is unexercised** (no key in this environment), and no prompt has been frozen. The
  module's own warning applies: review and freeze the prompt before a scored run.
- **The `alternatives` criterion is answered once per submission** (adaptation 2). If per-claim discrimination
  matters, the honest fix is a second stage field, not a longer one.
- **Docker full mode has not been run**, and the screen-condition assumption of u15 is unchanged.
