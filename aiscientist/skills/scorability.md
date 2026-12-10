# `scorability` — the instrument model (Track 3, Q1's deliverable)

One page. Built 2026-12-02 from `aiscientist/track1-firstprinciples/T3-Q1-SPEC.md`. Also reachable as
`skills/scorable_mask.py`, the name Track 3's king gave it; one implementation, two names.

**Every term spelled out on first use**, because this page is read alone.

---

## What it does

Given an amino-acid change — a gene, a residue number, the reference amino acid, the substituted one,
and optionally one of five cell lines — it returns a **verdict** about whether the screen could
attribute a measurement to that change *at all*:

| verdict | what it means |
|---|---|
| `measured` | at least one guide in the library is annotated to make **this change and nothing else** — no second amino-acid change, no edit in an untranslated region (a stretch of messenger RNA that is copied but never translated into protein), no edit at a splice site (the junction where the cell cuts an intron out of the message). So one measurement's shrinkage, *if the edit happened*, belongs to this change alone. |
| `unattributable` | every guide annotated for this change also makes something else. No measurement isolates it. |
| `unknown_row` | the library has no guide for this change at all. Not `measured`, and not `unattributable`: a statement about the library's **design**. |

With it come the **bystander** changes the same guide makes (the passenger edits that ride along),
the non-amino-acid edits it makes, and that gene-and-line's **silent-guide null** — the spread of
results from guides that change the DNA letters but leave the protein identical, which is the matched
background every enrichment here is measured against.

### Down to the molecules, because "base editing" is a label

A **cytosine base editor** is a fusion protein: a Cas9 enzyme whose DNA-cutting jaws have been broken
so it only *grips*, tethered to a deaminase enzyme (rat APOBEC1) that chemically strips the amine
group off a cytosine base, turning it into uracil. The cell's replication machinery then reads that
uracil as a thymine. So one base of DNA is rewritten, C to T, with no cut and no repair template.
Two consequences run through everything below:

1. **The grip is wide and the chemistry is indiscriminate.** The deaminase reaches a window of
   roughly five bases, so any cytosine in that window can be converted. That is where **bystanders**
   come from, and why "which change did this measurement measure?" is a real question rather than
   bookkeeping.
2. **A guide that changes two amino acids has two chances to break the protein.** That is the
   mechanism behind the single most important number on this page: among `unattributable` rows the
   fatal rate is **19.29%**, against **11.54%** among `measured` rows (all missense rows of the 44
   non-test genes, undetermined included — the denominator matters, see below). Ratio **1.672**.

**The generalisable principle**, and it is not about biology: *an instrument's blind spots are rarely
random with respect to what you are measuring.* Here the rows the instrument cannot resolve are the
rows most likely to be positive, because the same property (two edits per guide) causes both the
ambiguity and the effect. The same shape appears in epidemiology as differential misclassification,
in astronomy as Malmquist bias, and in any dataset where "missing" was decided by something
correlated with the answer. Whenever you drop the rows your instrument handled badly, ask what
*else* those rows have in common.

---

## What it is grounded in

| input | what it is | read method |
|---|---|---|
| `aiscientist/track3-network/data/scorability.csv` | 21,000 rows (gene × position × reference × substituted × cell line), 31 columns, curated by Q1 from the Hanna 2021 library's **predicted-edit** annotation (Zenodo deposit `4_HannaClinVarGenes2021`) | FULL, by script |
| `aiscientist/track1-firstprinciples/data/T3-Q1-silent-null.json` | the silent-guide background per gene per cell line, 230 pairs, plus the six fatal cuts | FULL, by script |
| `features/residue_features.csv` | charge, side-chain volume, hydrophobicity, relative solvent accessibility — used **only** for the physics stand-in below | FULL, by script |

No paper was opened in this unit. No network call is made at run time; the skill works offline inside
the box. `starter/sandboxes/ffff-proto5/private/` was never opened.

---

## How to call it

```bash
# the regression test: Q1's 25 published numbers plus 9 behavioural probes
python -P aiscientist/skills/scorability.py --self-test

# one change
python -P aiscientist/skills/scorability.py --gene ARNT --position 33 --ref G --alt K \
                                            --cell-line HAP1

# the two required outputs
python -P aiscientist/skills/scorability.py --budget-shift --score

# everything, including the adapter
python -P aiscientist/skills/tests/test_scorability.py
```

```python
from scorability import scorability, scorable_mask
scorability("ARNT", 33, "G", "K", "HAP1")   # full dict
scorable_mask("ARNT", 33, "G", "K", "HAP1") # False — nothing isolated this change
```

Real output, abridged (full dict has 27 keys):

```json
{"verdict": "unattributable", "confidence": "high", "n_guides": 1, "n_guides_isolating": 0,
 "n_edits_max": 2, "bystander_aa_changes": ["G34K"], "bystander_nonaa_edits": [],
 "silent_null_mean": -0.140889, "silent_null_sd": 0.450416,
 "silent_null_frac_below_cut": 0.066667, "silent_null_n": 30, "fatal_cut": -0.8359,
 "silent_null_enrichment_ratio": null,
 "evidence_note": "motif:no_single_CBE_route | no guide isolates this change; every one of 1 guide(s) also makes ['G34K']"}
```

**The harness adapter** is `aiscientist/skills/adapters/scorability_adapter.py`. It exposes
`TOOL_SCHEMA` (the JSON-schema tool definition the Anthropic tool-use application programming
interface and a Model Context Protocol server both take), `call(**kwargs)`, and a standard-input JSON
bridge so any process can reach it:

```bash
echo '{"gene":"ARNT","position":4,"ref_aa":"T","alt_aa":"I","cell_line":"A375"}' \
  | python -P aiscientist/skills/adapters/scorability_adapter.py
```

It adds two fields the skill itself does not carry: `answer_this_row` (the mask as a boolean) and
`could_not_evaluate` (a non-empty list on **every** call, successful ones included).

---

## Its score

**CORRECTED 2026-12-10 (D-559): ffff-val EXISTS and has since tick 9 (targets EEF2, NF1, FBXO42). This section previously opened “ffff-val, the validation box, does not exist yet” and
called building it the item that *blocks all skill tuning* — true when written, stale for over 450
ticks.** What is still true: this skill has not been scored against the box, so every number below
is on the **44 non-test genes of our own panel**, which share instrument, library and cell lines with the test box. That is a validation
*surrogate*, not an independent validation box, and the validation-versus-test gap that
`HIERARCHY.md` asks for cannot be reported yet. Nothing here was tuned: the mask has no parameters,
and the physics stand-in's weights are fixed a priori and equal.

### The number that decides whether it ships

| quantity | value |
|---|---|
| **MCC of the mask used ALONE**, per gene, missense only | **+0.1091** (41 of 44 genes defined) |
| the D-051 comparator, "fatal if and only if one guide" | **+0.7839** (42 genes) |
| rank correlation, exclusion mask vs. `n_guides` (n = 16,293) | **−0.0943** |
| rank correlation, exclusion mask vs. `n_edits_max` | **+0.6145** |

**Verdict: SHIP.** MCC is the Matthews correlation coefficient, a single number from the four cells
of a two-by-two table of predicted against actual, where 0 is chance and 1 is perfect; it is used
here instead of accuracy because fatal rows are the minority and accuracy would reward calling
everything tolerated. The withdrawal condition was *the mask alone predicts the label, so it is guide
count in disguise* — D-051 measured "fatal if and only if one guide" at MCC +0.8662 with zero false
positives on the three-valued label. That is not what happened. The mask scores **seven times lower**
than the guide-count rule on the same rows, its correlation with guide count is near zero **and of
the wrong sign**, and its correlation with the number of predicted edits per guide is +0.6145. The
+0.1091 is the bystander effect itself — two edits, two chances to kill — not leakage. All four
numbers are reported together precisely so nobody reads one alone and rebuilds the mask.

### What the mask is worth on an actual predictor

| | MCC |
|---|---|
| physics stand-in, no mask, 5,258 rows | **+0.0586** |
| physics stand-in, mask on, **budget recomputed on the reduced set** — the honest way | **+0.0683** (gain **+0.0097**) |
| physics stand-in, mask on, **old budget kept** — the F1 mistake | **+0.0929** (gain **+0.0344**) |
| random-ranking null, 200 seeds, all three variants | −0.0004 / +0.0020 / −0.0002 |

Abstention rate: **26.66%** of scorable missense rows (1,893 of 7,101).

Read those four lines together, because they are the finding. **The F1 mistake is worth 3.5 times
more than the mask honestly is** (+0.0344 against +0.0097). And it does *not* inflate a random
ranker (−0.0002), so it cannot be caught by a null check — it needs a predictor with some signal to
pay out, which makes it harder to spot, not easier. The guard is therefore structural, not
statistical: `aiscientist/track3-network/data/budget_shift.json` is a **required** output and carries
a per-gene `with_mask.fixed_fatal_budget` recomputed on the reduced set, so a downstream worker has
the right number in front of it and no reason to reach for the wrong one.

**Against the ceiling.** The brief's figure is **+0.441 pooled** (D-030, D-023); commit `675fd99`
supersedes it with **+0.7578 pooled**, measured from a true replicate rather than estimated. Both are
*pooled over the whole panel*, while every MCC above is a **mean over per-gene MCCs**. Those are
different statistics and no ratio between them is like-for-like, so the ceilings are quoted here as
context and not as a denominator.

**The physics stand-in is not Track 1's baseline.** It is a reimplementation of the four
first-principles terms — charge, side-chain volume, hydrophobicity, burial — with equal a-priori
weights, built so the mask's effect on a real predictor could be *measured* instead of asserted. It
scores +0.0586 where D-030's published baseline scores +0.091; that gap is a difference between two
implementations and is not evidence about the mask.

---

## What it cannot say

Ordered by how badly a reader could be misled.

1. **IT CANNOT SAY WHETHER ANY EDIT OCCURRED.** Every verdict is about **attributability**, never
   occurrence. `n_edits` counts *predicted* edits from the design pipeline. No editing-efficiency or
   allele-frequency readout exists in this screen (D-051), so D-045's one-sidedness is completely
   untouched: a near-zero log fold change (the logarithm of how a guide's barcode share changed, so
   negative means the cells carrying it disappeared) remains ambiguous between *tolerated* and
   *never edited*, at an editing-failure rate of roughly a third. A `measured` row reading near zero
   is exactly as ambiguous as it was before.
2. **IT MOVES THE SCORE WITHOUT DISCOVERING ANYTHING.** It is a measurement correction. The only
   reason it can raise an MCC is that the fatal budget stops being spent on rows the instrument never
   isolated. Reporting that gain as biology would be a tenth retraction.
3. **`unattributable` IS NOT "PROBABLY TOLERATED".** It is the opposite: those rows are 1.672 times
   fatal-enriched. Any exclusion of them must re-report the base rate.
4. **TWO FATAL RATES, TWO DENOMINATORS, NOT INTERCHANGEABLE.** 0.1154 against 0.1929 (ratio 1.672)
   counts fatal rows against **all** missense rows of each verdict, the undetermined majority
   included. On the labelled subset only, the same enrichment reads 0.2621 against 0.4548 (ratio
   1.735). Neither pair may be quoted without its denominator.
5. **THE THREE-VALUED VERDICT DOES NOT EXIST HERE.** `unmeasured` has **zero** members. It is kept as
   an empty category so a reader can tell "we tested this and found none" from "we never looked", but
   nobody should cite a three-valued scorability verdict from this work.
6. **THE MOTIF HALF IS DEAD AND ITS COLUMNS ARE FORBIDDEN AS FEATURES.** The screen's annotation
   contains **zero** 5′-GC rows against a 26.31% opportunity (log₁₀ P = −484.7), so the
   discriminating contrast is **absent, not weak**, and the prespecified positive control is
   UNRUNNABLE with a zero denominator. The remaining contrast is one Komor 2016 explicitly calls
   null. `check_features()` raises if `propensity_computed` or `motif_class` is requested. And this
   does **not** license the claim that the 5′-G motif has no effect on editing — only that the
   question is unanswerable here.
7. **IT CANNOT GIVE A PER-GUIDE VERDICT.** With no guide sequences in hand there is no way to say
   which of two guides acted, where the target cytosine sat in the editing window, or how well a
   guide was expressed. The verdict is a property of the **library's design**, not of a delivery.
8. **THE SILENT-GUIDE NULL IS TOO THIN TO DIVIDE BY FOR NEARLY ONE GENE × LINE IN FIVE.** 43 of 230
   pairs have a fraction-below-cut of exactly zero, with denominators in the tens. The skill returns
   `silent_null_enrichment_ratio: null` always and flags the zero pairs; it never substitutes a
   panel-wide mean. And where a silent guide *does* deplete, a bystander edit, a splice effect and
   guide toxicity all explain it and the null separates none of them.
9. **IT SAYS NOTHING ABOUT SEVERITY, MECHANISM, OR THE ROUTE TO DEATH,** and a pooled screen counts
   barcodes, so it cannot distinguish death from arrest, senescence, differentiation or slower
   division (D-018).
10. **IT IS SILENT ON 3,331 GUIDE ROWS THE SCREEN DID MEASURE** — intron 2,196, splice site 888,
    untranslated region 247 — because this table's unit is an amino-acid change and those have none.
    Splice-site guides are among the most informative rows in the screen. That silence is a gap in
    the deliverable, **not in the data**.
11. **494 OF 3,714 DISTINCT CHANGES REST ON AN UNVERIFIED ASSUMPTION** — they need two cytosines
    converted on the same strand (glycine to lysine needs GGA→AAA) and are carried as `measured` if a
    guide isolates them. Komor 2016 says the editor is processive within its window, so this is
    expected chemistry, but joint editing was not verified for these rows. Read method on the editor
    papers in this unit: **NOT-OPENED**.
12. **THE TEST-BOX GENES ARE IN THE TABLE AND QUARANTINED.** BRCA1, HNRNPU and MED12 rows exist
    because the Zenodo source is public. They are excluded from every number on this page, the
    adapter flags them in `evidence_note`, and nothing was tuned on them. Anyone who tunes on those
    rows voids the skill.

### What the checks that passed do not cover

34 of 34 regression and behavioural checks pass, and 29 of 29 adapter and output checks. What that
does **not** cover: it reproduces Q1's curation, so it cannot detect an error **in** that curation —
if the isolation rule was mis-implemented upstream, every number here is consistently wrong; it tests
no claim about whether an edit occurred, because none can be tested with this data; it is not a test
on `ffff-val`; the scored set drops every `undetermined` row, so the MCCs describe the unambiguous
tails of the distribution only; and nothing here controls for which genes or cell lines the removed
26.66% came from, so gene composition shifts with the mask.

---

## Files

| path | what |
|---|---|
| `aiscientist/skills/scorability.py` | the skill, the evaluation machinery and the command-line entry point |
| `aiscientist/skills/scorable_mask.py` | alias under the track's name for the deliverable |
| `aiscientist/skills/adapters/scorability_adapter.py` | the harness adapter: schema, callable, JSON bridge |
| `aiscientist/skills/tests/test_scorability.py` | the test that was actually run; exits non-zero on failure |
| `aiscientist/track3-network/data/budget_shift.json` | **required output** — per gene, with and without the mask: rows, fatal rows, base rate, recomputed budget |
| `aiscientist/track3-network/data/scorable_mask_score.json` | every number above, machine-readable, with its limits attached |
