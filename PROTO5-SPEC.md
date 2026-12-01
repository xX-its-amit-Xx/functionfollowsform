# ffff-proto5: the merged box

Everything this project learned, in one sandbox. Written 2026-12-01 for a build starting 18:40 ET.
Authority for each item is a `DECISIONS.md` entry; read it before implementing that item.

## Why a new box and not an edit

The replay kit cannot serve this. It refuses extra request fields (u11), and a priced menu of
evidence types needs `cost(request, public)` in `public.py` whose docstring BroadBox shows the agent
word for word (REFERENCE, "Prices"). So proto5 needs a **custom oracle**: `oracle()` in
`sandbox.py`, reading several private tables, with the replay kit dropped.

## 1. Three-valued labels, and tell the agent why (D-045) — the highest priority

A vanilla agent inside proto3 found, in five experiments, that **a near-zero LFC is ambiguous
between "tolerated" and "never edited"**. Its anchors: EEF2 Q415* `+0.15` and SF3B1 196* `+0.23`,
both of which should be strongly lethal, against CD81 88* `+0.20`, which should be silent. What the
table annotates is the edit a guide is *predicted* to make; if the deaminase misses the target
cytosine in its narrow window, the cell keeps two wild-type copies and grows normally, and the
measurement records ~0 for a change that never happened. The failure rate looks like a third to a half.

So:
- Task 1 becomes **three-valued**: `fatal`, `tolerated`, `undetermined`. A change with no evidence
  the edit occurred is `undetermined`, and calling it so is **correct**, not a hedge.
- Scoring must not penalise a correct `undetermined`. Score fatal-vs-tolerated where the edit is
  evidenced, and report `undetermined` accuracy as its own number.
- **The agent is told the assay is one-sided, in the task text.** Withholding it would mean scoring
  agents on a fact about the assay that the box concealed. That is a defect, not a challenge.
- Put an **anchor set** in the public text: a few changes whose outcome is independently known, so
  calibration is available to every agent rather than only to one clever enough to invent it.

## 2. The evidence menu (D-043, D-044) — what the budget buys

One `experiment` gains an `evidence` field. Prices via `cost()`; the docstring states the rule in
plain words because the agent reads it verbatim.

| evidence | what comes back | why it is worth buying |
|---|---|---|
| `be_screen` | one change's LFC **in one named cell line**, not pooled | essentiality is line-specific (D-016); pooling hides whether an effect is general |
| `be_guide` | one *individual guide's* value for that change | 84% of changes rest on one guide and two guides differ by 0.349 LFC on average (D-030), so this buys **reliability** |
| `edit_efficiency` | evidence the edit actually occurred, where it exists | the measurement that disambiguates a zero (D-045). Probably the most valuable purchase in the box |
| `assay:abundance` | is the protein still there | low means destabilised; the chain ends there |
| `assay:activity` | does it still work | normal abundance + low activity means a functional lesion |
| `assay:binding:<PARTNER>` | binding to one named partner | names the lost interface instead of guessing it |
| `dms_region` | saturation data around a position | our editors reach only 26 of 380 substitutions (D-015) |

Price them so a well-designed run buys cheap-and-early before expensive-and-late. The **spending
pattern is then evidence about reasoning, independent of the score**, which is the point.

## 3. Task 3: a purchasable causal chain with a measured truth (D-044, D-027)

Buying abundance, then activity, then each binding assay **is** the chain. The distinguishing
purchase: **every tested partner lost at once with normal abundance** means an upstream cofactor or
nucleotide defect, **not** a lost interface. KRAS S17N proves it — S17 is the P-loop serine holding
GTP's β-phosphate, so losing the nucleotide loses every effector together. An agent buying one
binding assay cannot tell that from a single lost interface; one buying three can.

Truth: `disease/kras_measured_mechanism.csv`, 3,727 changes classified from paired assays (920
destabilised, 288 functional lesion, ~70 with a named interface lost). **This is the first per-case
mechanism truth the box has ever had.**

Class list (D-020, D-027): lost interface; misfolding or destabilisation; mislocalisation; splicing
or RNA level; dominant-negative or gain-of-function toxicity; every tested partner lost at once with
normal abundance; unexplained. **Never `catalytic loss`** — 0 of 3,537 measured positions touch a
UniProt active site, so it is guessable-into but never correct.

**Say plainly that task 3 runs on different genes from tasks 1 and 2.** KRAS and ERBB2 carry paired
assays but are essential in none of our lines; our lethality genes carry no paired assays. Tasks 1
and 2 on genes where lethality is measurable, task 3 on genes where mechanism is measurable.

## 4. Carry forward from proto3 and proto4

- Variants `web` (**default, internet on** — Amit) and `no_web`. The default declares its own leak:
  the answers are public and one unauthenticated GET away (~0.32 s, D-029), so **under the default,
  tasks 1 and 2 are retrieval, not discovery**. Only `no_web` measures discovery. `web_access` is a
  declaration, not a wall — say so.
- Task 1 scored on **missense separately from stop-gains** (D-023); pooling rewards recognising
  essential genes, which no experiment informs.
- Every score printed against the measured ceiling, **MCC +0.441 pooled** (D-030), labelled pooled.
- Residue numbering: BRCA1 `P38398-7`, HNRNPU `Q00839-2`, NF1 `P21359-2`, PELP1 `ENSP00000301396`.
- **No gene exclusions** (D-040): a zero needs ≥16 replicate pairs to be significant and no gene has
  them. Publish a measurement-adequacy map — capable / undetermined / excludable, the last empty.
- A held-out set chosen by any of our gates is chosen largely **by protein length** (D-038, +0.844).
  Declare that bias; do not present it as a quality criterion.
- The structured stage-3 field wired to the teammate's `sandbox_eval/evaluation/mechanism_judge.py`,
  which runs **outside** the box: BroadBox cannot load a judge's answers, so `evaluate()` stays
  deterministic.

## 5. Non-negotiables

- `harness/leak_audit.py --box ffff-proto5` must pass all surfaces before packing.
- Hidden answers only in `private/`. The scoring **code** is public by design, so it must embed no
  truth (D-042).
- No note attributed to the assistant may be a scientific judgement; those await the scientist.
- Public data only. Nothing from the unpublished Broad set.
