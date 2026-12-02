# FunctionFollowsForm — a science sandbox for *why* a mutation kills a cell

*Version 6. Supersedes `ffff-proto5`.*

BroadBox Science Hackathon, Broad Institute, 1–2 December 2026.
Sandbox submitted: **`ffff-proto6`**. Repository: <https://github.com/xX-its-amit-Xx/functionfollowsform>

---

## 1. What the agent is trying to discover

Given **one protein**, for **every amino-acid change** in it:

1. **Is it fatal?** A label per change.
2. **How fatal?** The predicted log fold change (LFC).
3. **Why?** The causal chain from the changed side chain to the dead cell, in a named cell line.

A log fold change is the log₂ ratio of how common a guide RNA was at the end of the experiment
against the start. Each guide installs one amino-acid change, so if the cells carrying it died or
stopped dividing, the guide becomes rarer and the LFC goes negative. LFC −1 means half as common.

## 2. The system it investigates

Base-editing screens of 47 human genes from Hanna et al. 2021, repackaged on Zenodo as
`4_HannaClinVarGenes2021` under CC BY 4.0. A base editor is a protein machine that changes one DNA
letter in a living cell without cutting the DNA: a guide RNA takes it to one spot and the cytosine
editor used here turns a C into a T. Because the genetic code reads three letters at a time, one
such change swaps one amino acid, or turns its codon into a stop.

Five cell lines (HAP1, MELJUSO, OVCAR8, HA1E, A375), 39 usable genes, 3,650 distinct changes.
Three target proteins are held out at the **residue** level, so the agent can measure other changes
in the same protein and must generalise across it.

## 3. What experiments it can run

60 experiments. One experiment names a gene, a residue number and a substituted amino acid, and
returns that change's mean LFC with the number of guides behind it. Changes held out for scoring are
refused free. Two variants differ only in internet access: **`web` is the default**, `no_web` is the
alternative.

## 4. What it submits

Three stages, each locked before the next opens.

| stage | answer |
|---|---|
| `labels` | fatal or not, for every held-out change, per protein |
| `values` | the predicted LFC for every held-out change |
| `mechanism` | a mechanism class per change, plus the sources cited and the molecular events claimed |

## 5. How success is evaluated

**Task 1 is scored on missense changes separately from stop-gain changes**, with mean missense
Matthews correlation coefficient (MCC) as the headline. Pooling them rewards recognising which
proteins are essential — which no experiment in the box can inform. **Task 2** is rank correlation.
**Task 3** is scored only for self-consistency and class mix; the reasoning score comes from a judge
outside the box, because BroadBox's scoring code is deterministic and cannot call a model.

**Every score is reported against the measured ceiling.** We measured it by using one guide's
fatal-or-not call to predict a *different* guide's call on the same change — a perfect measurement of
the same biology, so nothing can beat it. Two independent implementations put it at **MCC +0.441**
and **+0.462**.

| | missense MCC | share of ceiling |
|---|---|---|
| perfect predictor | +0.45 | 100% |
| a physics baseline (charge, volume, burial) | +0.091 | 20% |
| our reference strategy, 60 experiments | +0.107 | 24% |
| a vanilla Claude agent, 60 experiments | +0.027 | 6% |
| a coin flip | +0.117 | — (= the 95th percentile of random draws) |
| the zero-experiment stop-gain rule | **undefined** — constant on missense, so it cannot score |

## 6. Validation

`broadbox check`: **0 hard failures, 0 errors**, both variants. A re-runnable audit
(`harness/leak_audit.py`) checks seven agent-visible surfaces for the hidden answers — the packed
public archive, the files BroadBox writes for the agent, every public file on disk, agent lab folders
from real runs, and links into `private/`. **Clean on all seven.** It also prints what it cannot
prove, which matters as much.


## What version 6 adds: a replicate you can buy, and a line you can calibrate

**`be_editor`, 2 credits — the only true replicate in the box.** One of the five cell lines, A375, was
screened twice over, by two different cytosine base editors. For any change in the published
`editor_replicates` list - 3,023 of them, across 39 genes - an agent can buy both experiments and see
the disagreement itself rather than taking our word for it. On ARNT T110I the two editors return
**-0.4651 and -0.7293**: the same change, the same cells, a quarter of a log unit apart.

This is a different kind of purchase from everything else on the menu. `be_guide` buys more of the
same measurement; `be_editor` buys an *independent* one. A375 is not one of the three lines the fatal
label is defined on, so it buys reliability and never the answer.

**`base_rate`, 1 credit — where to put the line.** It names no residue and returns what share of one
protein's *measurable* changes are fatal, with the counts and the public cut. We measured that this
matters more than it sounds: moving from a naive base-rate cut to a cut learned on other genes doubles
mean MCC, and 71% of that gain transfers. The reason it matters is visible in the numbers the purchase
returns - BRCA1 has **142 measurable changes, 43 of them fatal, a share of 0.3028**, against a
panel-wide rate near 12%. An agent applying one rule-of-thumb cut is wrong for this protein by a
factor of two and a half. Ranking changes correctly and still calling the wrong number of them fatal
is the commonest way to score near zero on a task you had largely solved.

**The measured ceiling, in the agent-visible text.** Not an estimate: +0.7578 MCC and +0.8359
Spearman, from the replicate above, with the 64.8% figure and what it means stated plainly.

### How both audits run before a pack

`leak_audit.py` asks whether the answer is **sitting** anywhere an agent can read. It cannot ask
whether the box would **hand it over**, because a box that computes an answer on request writes
nothing down. So `holdout_probe.py` serves the box and asks it, for every held-out change, under every
base-editing purchase. On ffff-proto5: **854 of 976 requests refused as held out, none served.** The
remaining 122 were `be_editor`, which proto5 did not have. proto6 is being probed with it in the list.


## The ceiling is measured, not estimated: MCC +0.7578

Every score in this box should be read against what a *second real experiment* achieves, because that
is the best predictor that physically exists.

One cell line in this screen, A375, was edited with **two different base editors** - be3 and be4 -
giving 3,256 changes measured twice, independently, in the same cells. That is a true technical
replicate, and it lets the ceiling be measured rather than modelled. Using one editor's label to
predict the other's:

| quantity | value | what it bounds |
|---|---|---|
| MCC | **+0.7578** | task 1, calling a change fatal |
| Spearman | **+0.8359** | task 2, ranking the log fold change |
| mean editor-to-editor gap | 0.2032 LFC | how far a single measurement can be from the truth |
| fatal calls that replicate | **64.8%** | 472 changes are fatal under one editor, only 306 under both |

That last row is the one that matters for reading any score in this box. **About a third of "fatal"
labels are editor-specific.** A model that disagrees with a label is sometimes right and the label
wrong, and no metric computed against a single-editor label set can tell those apart.

So the honest statement of where the field is, and it is a humbling one. Our best transferable
predictor reaches **MCC +0.100** on held-out genes, 13% of the measured ceiling. But that figure, like
every binary score in this project, is measured on a set whose two classes are held apart by
construction: `fatal` needs a pooled log fold change below -0.8547 and `tolerated` needs it at or above
-0.31, so the classes are separated by 0.5457 log units with nothing in between. Scored instead against
the **continuous** value over all 2,885 measurable missense changes - no threshold, no gap, and this
box's own stage-2 task - the best predictor we built correlates with depletion at **Spearman +0.076**
[+0.044, +0.110]. A published 2010 tool, PolyPhen, reaches **+0.141**. And simply measuring the same
change in a cell line outside the label reaches **+0.884**.

Those three numbers are the case for this box. Predicting lethality from a residue's chemistry is about
a tenth as informative as measuring the same change somewhere else, so an agent cannot shortcut this
task by knowing biochemistry - it has to spend, and what it chooses to buy is the evidence about its
reasoning. If chemistry worked well, this would be a lookup exercise. The headroom is real


## What version 5 added (kept for the record; see the version 6 section above)

**Three-valued labels.** A change is `fatal`, `tolerated`, or **`undetermined`**. The third is not a
hedge: a near-zero log fold change is genuinely ambiguous between "tolerated" and "never edited", at
an editing-failure rate of roughly a third, and a two-valued label over contaminated negatives cannot
be rescued by a better metric. The agent is **told** the assay is one-sided, and five anchor changes
are published with their values so any agent can calibrate — because buying anchors is precisely the
behaviour that found this.

**A priced menu of evidence.** The budget now buys different *kinds* of evidence rather than more of
one: a change's value in a *named cell line* rather than pooled, an *individual guide's* value (which
buys reliability, since 84% of changes rest on one guide and two guides differ by 0.349 LFC on
average), and real functional assays — BRCA1 activity and BARD1 binding, HNRNPU abundance. So *how* an
agent spends is itself evidence about its reasoning.

**A two-tier mechanism vocabulary.** Naming a mechanism now means choosing from expert-written
language rather than writing prose, in two tiers scored separately:

- **consequence** — what the change does to the gene's output: loss of function, haploinsufficiency,
  gain of function, dominant negative, hypomorphic, neomorphic, tolerated-redundant.
- **mechanism** — how it happened: the seven classes, `unexplained` included and often correct.

The tier-one list is derived from a curated public table of mechanism-linked disease variants (the
Monarch Initiative's DisMech, CC-BY 4.0): 3,074 rows, 4,724 mechanism statements, 1,028 distinct.
**It is a vocabulary, not an answer key** — only 4 of this panel's 47 genes appear in it, 13 rows, and
none carries a readout in our screen.

Building it exposed a gap in our own design worth reporting. Mapping those 1,028 statements onto our
seven mechanism classes left **half unmapped**, because our classes are all *specific mechanisms*
while curators overwhelmingly name a *consequence*: "loss of function" alone appears 817 times. We
had no tier for that at all.

And one figure from the same table calibrates what a good answer looks like: of 1,028 expert-written
statements, only **69 — about one in fifteen — name both a consequence and a mechanism.** Specialists
writing with the paper in front of them usually commit to one tier and not the other. So "consequence
named, route unexplained" is the commonest expert answer, not a cop-out, and the agent-visible text
says so.

**An honest cost of the three-valued fix.** Over the fatal-or-tolerated rows, *"fatal if and only if
one guide"* scores **MCC +0.8662** (462 true positives, 541 true negatives, **0 false positives**).
Among single-guide changes there are no `tolerated` rows by construction, so the label now depends on
measurement depth. Held-out guide counts are therefore withheld, and the box says so *with the
number* — while `be_guide` still sells the guide count and every individual guide's value for any
**measurable** change, which is the capability an agent actually needs. Fixing the contaminated
negatives moved the problem rather than removing it; the clean fix needs an editing-efficiency
readout, and **no such readout exists in this dataset.**

---

# What we actually found

## Experimenting in this box does not help on task 1, and we can prove it

A model given **zero experiments** scored 0.30 on our first design. An agent with 20 experiments
scored 0.30. A crude stop-codon rule scored 0.30.

The first design held out whole genes, so the winning move was recalling which genes are famously
essential — and the agent said so in its own notebook. We rebuilt it per-protein with residue-level
hold-out, which **closed that shortcut**: the stop-gain rule is now constant on missense changes, so
its coefficient is undefined and it cannot score at all. Re-measured, the reference strategy reached
+0.107 against a coin flip's +0.117. We changed the target proteins to the best-measured genes in the
panel and it made no difference. **The problem is the task and the data, not the targets.**

## The cause: this assay is one-sided, and an agent found it before we did

A vanilla Claude agent, given only the opening message and no access to our files, spent its first
26 of 60 experiments on **calibration rather than prediction** — changes whose answer should already
be known:

| anchor | expected | measured |
|---|---|---|
| EEF2 Q415* (translation elongation factor 2, indispensable) | strongly lethal | **+0.15** |
| SF3B1 196* (spliceosome branch-point subunit) | strongly lethal | **+0.23** |
| CD81 88* (dispensable surface protein) | silent | **+0.20** |

Its conclusion, in its own words: **“THIS DATA IS ONE-SIDED EVIDENCE. A strongly negative LFC is
informative — the edit happened and it hurt. A near-zero LFC is ambiguous between ‘tolerated’ and
‘never edited’, and from my anchors the editing failure rate looks like roughly a third to a half.”**

The mechanism is right. What the table annotates is the edit a guide is *predicted* to make. The
deaminase has to catch the target cytosine inside the single-stranded bubble that opens when the
guide pairs with the opposite strand, within a narrow window a few bases from the PAM. If it misses,
the cell keeps two wild-type copies and grows normally — and the measurement records LFC ≈ 0 for a
change **that was never made**.

**Contaminated negatives make a binary task unlearnable while leaving a continuous task usable**,
because the strong negatives still carry signal. That single fact explains, with no further
assumption, why only 17 of 40 genes looked essential, why just 33% of stop-gain changes cleared the
cut, and why task 2 shows experiments helping while task 1 does not.

**No human and no analysis session on this project found this.** It took an agent inside the box
with a budget and the sense to spend it on calibration first. The next version therefore uses
**three-valued labels** — fatal, tolerated, **undetermined** — tells the agent the assay is one-sided
in the task text, and offers an anchor set publicly. Withholding a fact about the assay would be a
defect, not a challenge.

## Every per-gene criterion we built was downstream of protein length

We built five apparently independent criteria for which genes can carry a scored task: disease
relevance, screen power, structural tractability, measured-mechanism availability, and label
reliability. Across one day, **nine** selection, composition or structural artefacts produced a
confident wrong answer, and we retracted all of them. The common cause:

> Protein length → how many residues can be targeted → how many replicated measurements exist →
> whether reliability can be established *and* how many fatal replicate pairs there are. Separately,
> length → disorder and multi-domain architecture → AlphaFold confidence. And length → accumulated
> clinical testing → ClinVar richness.

The fatal-pair count we had adopted as the "hard" gate correlates **+0.844** with protein length. So
the thirteen "task-1-capable" genes were substantially *the thirteen longest adequately-sampled
genes* — not the criterion anyone intended. **No gene exclusion survived**: a zero needs ≥16
replicate pairs to be significant at 0.05, and no gene has them.

**Every single retraction was a per-gene claim. Not one pooled result was touched.** That is the
honest frame for this dataset: it supports pooled conclusions and does not yet support per-gene ones,
and the limit is measurement count, which more guides per change would fix.

## What the data does support, solidly

- **Destabilisation dominates the testable mechanism space.** Among fatal missense changes: a buried
  polar group enriches **2.29×** (z = +8.20) and buried bulk ≥60 Å³ **2.15×** (z = +10.14), against a
  biological interface at only **1.15×**, on 14,059 rows. This survived nine formulations, one using
  no published scale at all.
- **Residue numbering verified 3,545 of 3,545** triples, including four genes that are *not* UniProt
  canonical: BRCA1 follows isoform P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396.
  An agent fetching the canonical sequence would read the wrong residue.
- **Pooled label reliability 0.636**, giving the +0.441 ceiling and ~5× headroom.

## What this box cannot do, stated plainly

- **Internet is on by default, and the answers are public.** A comparable score file is retrievable
  by one unauthenticated GET in about 0.32 seconds. So under the default variant **tasks 1 and 2 are
  retrieval, not discovery**. Only `no_web` measures discovery, and `web_access` is a declaration,
  not a wall — nothing enforces it. The fix is an evaluation set that was never published.
- **Our cytosine editors reach only 26 of the 380 possible substitutions.** Charge flips exist solely
  as E→K; proline is *never introduced* (0 of 19,578 missense rows), because a proline codon is CCN
  and a C→T editor cannot create a cytosine. "Proline breaks the helix" is untestable here, as is
  catalytic loss — 0 of 3,537 measured positions touch a UniProt active site.
- **Screen conditions are unverified.** We could not establish which of the 282 screens were plain
  growth and which were drug or stressor screens, so an LFC may reflect resistance rather than
  viability.
- **The oracle cannot grade a death route.** Depletion means fewer cells, which may be apoptosis,
  arrest, senescence or slower division. There is therefore **no per-case mechanism truth in the
  box**, and task 3 is graded on whether reasoning is grounded in the evidence cited.
- **The box is one-shot, not iterative.** `check_submission` validates form, never quality, and
  scoring happens once after the final lock.

## What we would build next

1. **Three-valued labels** and the one-sided-evidence disclosure (highest priority).
2. **A priced menu of evidence** so the budget becomes a scientific choice: base-editing values named
   by cell line rather than pooled; an individual guide's value, which buys *reliability*; editing
   efficiency, which is the measurement that disambiguates a zero; and stepwise functional assays.
   The vanilla agent's single stated unmet need was *"the guide count behind each held-out change"* —
   exactly this.
3. **Task 3 as a purchasable chain**: abundance, then activity, then binding to each named partner.
   Buying all three binding assays distinguishes one lost interface from an upstream nucleotide
   defect. KRAS S17N proves it — S17 is the P-loop serine holding GTP's β-phosphate, so losing the
   nucleotide loses every effector at once. We hold 3,727 KRAS changes already classified this way,
   and **BRCA1 is the one gene where lethality and a measured mechanism chain coexist**.

---

## Repository map

| | |
|---|---|
| `sandboxes/ffff-proto4` | the submitted sandbox (mirrored without hidden answers) |
| `RUNNING.md` | fresh clone to a running agent. **Step 3b builds `ffff-proto4`, the box submitted here** — it has no build script of its own and reuses proto3's `private/` folder |
| `harness/run_agent.py` | runs any agent at a box, saves notebook, traces, every tool call |
| `harness/leak_audit.py` | the seven-surface audit; `sync.sh` runs it before anything is published |
| `DECISIONS.md` | 49 dated decisions, each with what was rejected and why |
| `sandbox_eval/` | the evaluation harness, including the mechanism judge |
| `variantbox/` | standalone KRAS and BRCA tasks |
| `knowledge/`, `src/mechanismbox/` | priors and prediction harness for the agent side |
| dashboard | <https://ffff-dev-dashboard.ashenoy000.workers.dev> |
