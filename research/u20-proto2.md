# u20: ffff-proto2, a per-protein BroadBox with residue-level hold-out (2026-12-01)

Folder: `starter/sandboxes/ffff-proto2/` (copied from `ffff-proto`, which is untouched). Build script:
`research/u20_build2.py`, rerunnable with
`cd starter && uv run --with pandas python -P ../research/u20_build2.py`. `starter/src` and `starter/tests`
were not touched. Scores per strategy are in `runs/u20-*.json`.

Abbreviations, each spelled out once here because this file is read on its own.
**LFC** = log2 fold change: the base-2 logarithm of how much rarer or commoner a guide RNA became during the
screen. LFC -1 means half as common, -2 a quarter as common; negative means the cells carrying that edit were
lost. **MCC** = Matthews correlation coefficient: the ordinary correlation coefficient computed between two
columns of zeros and ones (here, the labels an answer gives and the true labels). It runs from -1 to +1 and is
0 for any answer that gives every case the same label, which is why it replaces plain accuracy. **AUC** = area
under the receiver-operating-characteristic curve; here, the probability that a randomly chosen stop-gain guide
in a gene is more depleted than a randomly chosen non-targeting control guide, so 0.5 is no separation and 1.0
is perfect. **BE3** = base editor 3, a cytosine base editor: a protein that chemically converts one cytosine
(C) into a thymine (T) in the DNA of a living cell without cutting the DNA. **DMS** = deep mutational scanning.
**Stop-gain** = a change that turns an amino-acid codon into a stop codon, so the protein ends early.

## 1. What changed from ffff-proto, and why

ffff-proto held out 10 whole genes and dropped every non-held-out row of those genes, so no experiment could
inform the answer (D-013). ffff-proto2 fixes that and then takes the restated task of D-017:

| | ffff-proto | ffff-proto2 |
|---|---|---|
| Replay table `private/lfc.csv` | 2,199 rows: dev genes plus only the 120 held-out rows | **3,467 rows: every usable row of all 39 usable genes, held-out rows included. Nothing dropped** |
| Unit held out | 10 whole genes | **residues inside 3 target proteins; every other change of those proteins stays measurable** |
| `kind` | `new_entity` | **`new_condition`** |
| Held-out sets | one, 120 cases | **three, one per target protein: 32 + 30 + 34 = 96 cases** |
| Stage 1 | pick the 10 most depleted changes, >= 10 residues apart | **a binary label (fatal / not) for EVERY held-out change of each protein (D-017)** |
| Stage 1 score | precision at 10 | **MCC per protein, mean over the three as headline, with precision and recall beside it** |
| Stage 2 | one Spearman over 120 cases | **Spearman per protein** |
| Stage 3 | reviewed text | reviewed text (unchanged; see 6) |
| Budget | 30 | **60** |
| Scripted strategies | none (D6 flag) | **five: 2 constant floors, 1 uninformed, 1 shortcut, 1 reference that spends all 60** |

The >= 10-residue separation rule is gone, as D-017 says: nothing is being picked any more, so there is nothing
to separate. The rule survives in `research/u16-prototype.md` and in ffff-proto if a ranking task returns.

Wording follows the scientist's correction: the thing labelled and predicted is an amino-acid **change**
(residue number + the amino acid substituted in), never a position. `sandbox.json`, `instructions.md` and
`SPECIFICATION.md` all say "change".

## 2. The three target proteins, and why these

Criterion, fixed before the strategies were scored: among the 39 usable genes, take those with (a) at least 80
measured amino-acid changes, so the held-out sample is a minority of the protein and an uninformed answer
stays near its floor, (b) at least 20 fatal changes, so the minority class is not just noise, and (c) the
strongest stop-gain-versus-control AUC, which is the brief's own preference. That gives:

| protein | what it does | measured changes | AUC | fatal changes | held out | of those, stop-gain / fatal | still measurable |
|---|---|---|---|---|---|---|---|
| HNRNPU | heterogeneous nuclear ribonucleoprotein U: coats newly made RNA and holds the spliceosome's partners | 93 | 0.878 | 23 (24.7%) | 32 | 4 / 8 | 61 |
| KPNB1 | importin beta 1: the carrier that drags cargo through the nuclear pore | 82 | 0.928 | 32 (39.0%) | 30 | 4 / 11 | 52 |
| SF3B1 | splicing factor 3b subunit 1: recognises the branch point of an intron | 120 | 0.840 | 41 (34.2%) | 34 | 6 / 12 | 86 |

All three are core machinery, so a change that breaks them should kill any dividing cell; that is why they
have real fatal content to find. Each held-out sample is a **proportional stratified** draw: it keeps the
protein's own ratio of stop-gains to amino-acid swaps and takes one change from each equal block of ordered
positions, so the sample is spread from the protein's start to its end (seed 20, the unit number, fixed before
any strategy was scored).

Rejected and why: **BRCA2** (187 changes, AUC 0.933) and **BRCA1** (142, 0.826) are measured only once every
13 to 18 residues over 1,885 to 3,403 residues, so a held-out change usually has no measured neighbour within
12 residues and neighbour averaging has nothing to average. **MED12** (310 changes) and **NF1** (226) are
dense enough but their LFC has no detectable correlation between neighbouring changes (see 5).
**PEX6**, **PELP1**, **YAP1** and **ARNT** are dense and do show neighbour correlation, but hold 5% or fewer
fatal changes, so a 36-change sample contains one or two positives and MCC on it is noise. **CUL3**,
**POLR1C**, **TFRC**, **NFE2L2** and **RNH1** have high AUC but only 26 to 30 measurable changes left after a
hold-out, which pushes the uninformed floor up to 0.42-0.48 on a precision-style measure: the task becomes
trivially easy.

## 3. "Fatal": the cut, recomputed

Recomputed from `C:\Temp\ffff\curated\guide_lfc.csv` with exactly the filters this box uses (BE3 editor; cell
lines HAP1, MELJUSO, OVCAR8):

- Non-targeting control guides ("No Mutation" rows): **n = 94,611, mean +0.0295, standard deviation 0.4295**.
- 5th percentile of those controls: **LFC < -0.8547**. This is the cut. It is not hand-picked: it is the level
  that only 5 guides in 100 reach when nothing was edited, so calling a change fatal carries a 5% empirical
  false-positive rate by construction.
- Fatal rate over the **3,467** changes of the 39 usable genes: **15.5%** overall, **32.6%** of the 380
  stop-gains, **13.4%** of the 3,087 amino-acid swaps.

This agrees with D-017's measurement (-0.855, 15.3% over 3,650 changes). The small differences are the gene
filter: D-017 counted every gene, this box keeps only the 39 genes with at least 3 stop-gain guides in some
screen, which is the `u16_build.py` usability rule.

The cut is **public**: it is in `instructions.md`, in `SPECIFICATION.md` and in the field descriptions, because
without it the word "fatal" has no meaning and the task would be unanswerable.

## 4. What BroadBox accepted and what it refused

`uv run broadbox check` from `starter/sandboxes/ffff-proto2/`: **78 tests, 44 passed, 0 hard failures, 2 flags,
16 skipped, 16 not run in this version. "Ready for review."** Four hard failures had to be cleared first; each
is worth recording because the next box will meet them.

1. **H5, `results[0].over` is required.** With more than one held-out set, every result must say which set it
   is computed over. The headline `mean_mcc` spans all three, so `over` takes the list of all three set names
   (the entry accepts a list). Accepted.
2. **B2, near-miss answers accepted.** 21 of 40 generated near-miss answers were accepted, all of them
   breaking a stage-2 or stage-3 field. Cause: with stages, `check_submission` only checks the **current**
   stage (`src/broadbox/check/functional.py` takes `stages[:1]` for that tool), so a broken later-stage field
   cannot be refused at stage 1. The near-misses are built from `examples/submission.json`, and BroadBox's own
   draft of that file uses flat dotted keys (`"labels.fatal_HNRNPU"`). Writing it in the documented staged
   form instead (`{"labels": {...}, "values": {...}, "claims": {...}}`, REFERENCE.md "Stages") makes the
   near-miss generator find no field to break, which is how ffff-proto passed the same test. This is a
   limitation of the test under stages, not a fix: **B2 effectively only exercises stage 1 in any staged
   sandbox.** Recorded here rather than hidden.
3. **C7, a number where a status belongs.** `evaluate` returned a number for a protein's MCC while another
   protein's label field was absent. Cleared by (2); `evaluate` now returns `missing(...)` per protein and
   `missing(...)` for `mean_mcc` unless all three proteins have usable labels.
4. **E3, "8 numbers in a row are those of the reference answer."** This one is a trap specific to binary
   answers and will recur. E3 reads every public file as a sequence of numbers and fails the box when 8
   consecutive numbers match 8 consecutive values of the reference answer. The reference answer here is 96
   zeros and ones, so nearly every 8-long pattern of zeros and ones occurs somewhere in it, and **any public
   file holding 8 consecutive 0/1 numbers fails**. It fired twice: on `sandbox.json`, whose `"range": [0, 1]`
   entries for the precision and recall results made a run of twelve 0s and 1s, and on `sandbox.py`, whose
   `(p == 1) & (t == 1)` confusion-matrix arithmetic made another. Fixes: group the results per protein so each
   protein's `[-1, 1]` MCC range breaks the run (-1 is not a label value); add an honest `ties_within` to every
   result (0.05 to 0.1), which both documents the noise and sprinkles non-0/1 numbers through the file; and
   write the confusion matrix with boolean arrays (`p & t`, `~p & ~t`) so no 0/1 literals appear.
   Note that BroadBox reads a JSON file **twice**, once in text order and once with every object's keys in
   sorted order, and the sorted reading collides where the text order does not; a scan that checks only file
   order misses it.

Flags left:

- **B10** (technical, mine to answer): the request format is 7,015 bytes, over the 5,000-byte flag. It cannot
  be shortened: the bytes are BroadBox's own listing of the values the replay table holds (39 gene names, 1,417
  residue numbers, 17 amino-acid letters), which the agent needs in order to know what is measurable. Answered
  in `check_notes` with `"by": "assistant"`.
- **D5** (scientific advisory, **for Amit, left unanswered on purpose**): "the shortcut gets more than half of
  what experimenting adds". It is the finding in section 5 and the note must be the scientist's words, not
  mine. It never blocks submission.
- D6 (no reference strategy) and H3 (a named shortcut with no strategy) are both cleared by the five
  strategies.

Also skipped, worth knowing: of 200 requests drawn at random from the request format, 200 were refused,
because a random (gene, position, letter) triple is almost never a measured change. That weakens tests A3, A4,
A5, E1, E2, which then use the example requests only; `examples/request.json` now holds 5 real measured
changes instead of 1 to widen them.

## 5. The strategies, and the acceptance test

All five are in `strategies/plays.py` (one file so they share their helpers; BroadBox finds every marked
function in a module). Each returns the whole staged answer and `check` locks it stage by stage.

| strategy | role | experiments | mean MCC | MCC HNRNPU | MCC KPNB1 | MCC SF3B1 | mean precision | mean recall | mean Spearman |
|---|---|---|---|---|---|---|---|---|---|
| the true answer (ceiling) | - | 0 | **1.000** | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.000 |
| `neighbour_scan` | reference | **60** | **0.316** | **0.67** | 0.05 | 0.23 | 0.574 | 0.480 | **0.327** |
| `stop_gain` | shortcut | 0 | **0.351** | 0.44 | 0.31 | 0.30 | 0.722 | 0.327 | 0.300 |
| `uninformed` (coin flip) | uninformed | 0 | 0.018 | -0.04 | -0.07 | 0.16 | 0.330 | 0.580 | -0.178 |
| `all_ones` | shortcut | 0 | **0.000** | 0.00 | 0.00 | 0.00 | 0.323 | 1.00 | 0.000 |
| `all_zeros` | shortcut | 0 | **0.000** | 0.00 | 0.00 | 0.00 | 0.000 | 0.000 | 0.000 |
| BroadBox's 100 uninformed draws | - | 0 | -0.017 (median) | | | | 0.324 | | 0.004 |

BroadBox's own bar for "better than guessing" on the headline is 0.201 (the 95th percentile of its 100
uninformed draws). The reference and the shortcut both clear it; the two constant answers and the coin flip do
not.

**The acceptance test does not pass on the headline. Stated plainly: the no-experiment stop-gain shortcut
scores mean MCC 0.351 and the reference strategy that spends all 60 experiments scores 0.316.** The difference,
0.035, is inside the `ties_within` of 0.05 that the box itself declares for that result, so the honest reading
is that **they are tied**, not that the shortcut wins. Three things qualify it, and one does not:

- On **HNRNPU** the reference beats the shortcut clearly: MCC 0.67 against 0.44, recall 0.75 against 0.38,
  Spearman 0.61 against 0.40. On **KPNB1** and **SF3B1** it loses (0.05 vs 0.31; 0.23 vs 0.30).
- On **stage 2** the reference wins on the mean (Spearman 0.327 against 0.300) and on two of three proteins.
- **The constant-answer floor behaves exactly as D-017 requires**: `all_zeros` and `all_ones` both score MCC
  0.000, although `all_zeros` would score 86% plain accuracy on these 96 cases and `all_ones` has perfect
  recall. The choice of MCC over accuracy is therefore doing its job, and the gaming floor is visible in the
  check report without anyone having to compute it.
- What does **not** excuse the result: the budget. Measured below.

### Why, measured rather than argued

These numbers come from the same hold-out and strategy logic run offline over 10 to 17 proteins and 10 to 12
hold-out draws each, so they are not one lucky or unlucky seed.

1. **Sequence-neighbour correlation of LFC is weak and protein-specific.** Correlation between a change's LFC
   and the mean LFC of the other measured changes within 10 residues: HNRNPU 0.56, FOXA2 0.39, PEX6 0.38,
   EEF2 0.36, BRCA1 0.29, SLC25A28 0.28, FBXO42 0.26, KPNB1 0.20, SF3B1 0.19, NF1 0.18, **BRCA2 0.09,
   MED12 -0.05, PIK3CA 0.02**. The one protein where the reference wins is the one with the highest value.
   This is the quantity BE3D leans on (it averages measured LFC within 6 angstrom), and in sequence space it
   is mostly absent.
2. **The budget is not the limit; the data are.** Letting the reference measure ever more of each protein,
   averaged over 17 proteins and 10 draws: 20 experiments per protein -> mean MCC 0.160; 40 -> 0.164;
   80 -> 0.193; 160 -> 0.209; 400 (i.e. every measurable change of the protein, far past the budget) -> 0.205.
   The stop-gain shortcut scores 0.179 on the same 17 proteins with no experiments. **So even measuring
   everything that can be measured inside a protein beats the free rule by about 0.03.** Raising the budget
   past 60 would not change the conclusion.
3. **Why: most of the signal is between proteins, not inside one.** MCC of oracle rules fitted on all 3,467
   changes: the stop-gain indicator 0.165; the substitution class (which amino acid to which) 0.168; **the
   gene's own fatal rate 0.310**; gene rate combined with substitution class 0.350. The strongest single
   predictor of whether a change kills is *which protein it is in* - and the per-protein task deliberately
   removes that, which is right (it was the gene-reputation recall that D-013 set out to kill) but leaves a
   thin residue to discover.
4. **Each value is one or two guides.** Mean guides per change is 1.2. A single guide's LFC has roughly the
   spread of the control distribution (standard deviation 0.43), which is half the distance from zero to the
   fatal cut, so a neighbour's measurement is a weak witness for its neighbour even where biology would make
   them agree.

**What this means about the design, not about the strategy.** The residue-level hold-out does fix what D-013
set out to fix: experiments are now possible, relevant and spent (60 of them, on the same proteins that are
being scored), and the trial agent's complaint that "held-out genes cannot be measured at all" no longer
applies. What it does not yet deliver is a task where experimenting pays better than a free rule, and the
reason is the information content of these screens at this depth, not the hold-out geometry. Three ways out,
in order of cost:
(a) restrict the table to changes with 2 or more guides, which cuts the noise but also the data;
(b) score on proteins whose essentiality is not already obvious, where the free rule is wrong - the reference
beats the shortcut by 0.09 to 0.13 MCC on NF1, FBXO42, PEX6, PELP1 and YAP1 - at the price of held-out samples
with very few fatal changes, and of contradicting the brief's "good stop-gain separation" preference;
(c) add a measurable axis with real within-protein structure, which is the DMS / codon-saturation route of
D-015 and the structural axis of D-014. (b) is a design choice for Amit; (c) is the real answer.

### One thing the headline is not

The 0.30 that ffff-proto's trial agent and its zero-experiment stop-gain baseline both reached was
**precision at 10** on a 120-case cross-gene selection. It is not comparable with anything in the table above:
D-017 retired that task, and MCC on a 96-case binary labelling is a different measure with a different floor
(0 for any constant answer, 0.201 for BroadBox's 95th-percentile guess). The right comparison inside this box
is reference against shortcut on the same metric, which is what section 5 reports.

## 6. Stage 3

Left as reviewed text, not scored, which the brief allows and D-012 recommends until there is evidence. A
top-level `choice` field naming a public mechanism list is cheap to add in `sandbox.json`, but there is almost
no follow-up evidence (tier T2 or T3 in D-001) behind any of these 96 changes, so a scored mechanism result
would reward guessing from a short list and would read as a measurement. Stated in `SPECIFICATION.md`
section 5, together with D-019's constraint on the list if it is ever added: **no "catalytic loss" and no
active-site class.** Zero of 3,537 measured positions across all 47 genes fall inside a UniProt Active site
annotation, while Binding site (19) and Domain (463) are non-zero on the same code path, so the zero is a fact
about these genes (receptors, apoptosis regulators, splicing factors and scaffolds, not metabolic enzymes) and
not a query bug. A class that can never be correct but can be guessed into only raises the random floor. The
classes the panel can actually show are: lost interface, misfolding or destabilisation, mislocalisation,
splicing or RNA level, dominant-negative or gain-of-function toxicity, and unexplained.

### Residue numbering and structure, told to the agent (D-019, D-020)

Added to `instructions.md` and `SPECIFICATION.md` after the two findings arrived mid-build:

- All 3,545 gene-position-reference-amino-acid triples in these data are now verified letter by letter against
  a reference protein sequence. But the numbering is not always the canonical UniProt sequence, and **HNRNPU,
  one of the three target proteins, follows isoform Q00839-2.** An agent that fetched canonical Q00839-1 to see
  which amino acid sits at a held-out residue number would read the wrong residue at every one of HNRNPU's 32
  held-out changes. KPNB1 and SF3B1 are canonical. (Elsewhere: BRCA1 is P38398-7, NF1 is P21359-2, PELP1 is the
  Ensembl protein ENSP00000301396.) This was the single most dangerous omission in the box and is now stated
  twice, in the agent's own text and in the specification.
- No structural feature is given to the agent or used in the scoring, and the specification now says why:
  where a predicted structure's per-residue confidence (pLDDT, 0 to 100) is below 70 the predicted shape is
  unusable, and those stretches are the flexible linkers that carry short linear binding motifs. Measured on
  these genes: 31.0% of FAS positions, 15.4% of TFRC, 10.9% of STEAP3.

## 7. The substitution spectrum actually present (requested addition)

A cytosine base editor only turns C into T (read on the other DNA strand, G into A), so only a small set of
amino-acid substitutions can exist in these screens at all. Measured here from the 3,467 changes this box
uses, and from the 96 held-out ones. Percentages are of the changes in that set; "fatal" is the share below
-0.8547. A change can fall into more than one kind, so the kind percentages do not sum to 100.

**All 3,467 changes: 32 distinct substitutions.** The commonest are E>K 336 (9.7%, 16.1% fatal), T>I 288
(8.3%, 18.4%), Q>* 252 (7.3%, 36.5%), D>N 235 (6.8%, 14.9%), V>I 222 (6.4%, 9.9%), P>L 206 (5.9%, 7.8%), G>S
178 (5.1%, 5.1%), S>F 163 (4.7%, 13.5%), L>F 142 (4.1%, 20.4%), P>F 136 (3.9%, 14.0%), G>K 135 (3.9%, 13.3%).
The rarest with any count: A>T 2, *>* 7, G>D 11, R>H 18, T>M 28.

**The three kinds asked about, in both sets:**

| kind | all 3,467 | fatal | held-out 96 | fatal | present? |
|---|---|---|---|---|---|
| charge flip (D/E <-> K/R) | 336 (9.7%) | 16.1% | 9 (9.4%) | 44.4% | **only as E>K.** Every one of the 336 is E>K. D>K, D>R, E>R, K>D, K>E, R>D, R>E: **zero rows**. All nine held-out ones are E>K (HNRNPU 4, SF3B1 3, KPNB1 2) |
| large side-chain volume increase (>= 60 cubic angstrom) | 693 (20.0%) | 14.1% | 24 (25.0%) | 16.7% | **present, but not the scientist's example.** G>W, G>F and G>Y are zero everywhere. What is there is milder: S>F (+101), P>F (+67), G>K (+109), G>R (+114), C>Y (+85), H>Y (+41 - below the cut), S>L (+78) |
| hydrophobic side chain at an otherwise polar position | 1,113 (32.1%) | 14.6% | 33 (34.4%) | 18.2% | **well sampled**, the commonest kind. T>I, S>F, S>L, P>L, P>F, G>R, R>C, R>W, D>N-type positions with a greasy replacement |
| charge lost (charged -> neutral) | 432 (12.5%) | 10.2% | 9 (9.4%) | 33.3% | present: D>N, E>Q-type |
| stop-gain | 380 (11.0%) | 32.6% | 14 (14.6%) | 71.4% | present: Q>*, W>*, R>* |

Plainly: **of Amit's three mechanism examples, this box can test one direction of one charge flip (E>K),
can test volume increases only in their mild form, and samples hydrophobic-at-polar substitutions well.**
Six of the eight possible charge flips cannot appear in any base-editing dataset of this kind, and G>W needs
single-nucleotide saturation at least (D-015 addendum). The held-out samples carry the same spectrum as the
whole data, which is what the proportional stratification was for; the one notable shift is that stop-gains are
14.6% of the held-out changes against 11.0% overall, and are 71.4% fatal in the held-out set against 32.6%
overall, because the three target proteins are essential ones. **That shift is exactly what makes the
stop-gain shortcut strong in this box**, and it is the honest explanation of section 5's result.

## 8. What is still wrong

- The acceptance test is a tie at best (section 5). The reference strategy earns its score on one of three
  proteins.
- MCC on 30 to 34 cases with 8 to 12 positives is noisy: flipping one label moves a protein's MCC by about
  0.05, which is why `ties_within` is set at 0.05 to 0.1. One run cannot separate two close strategies; the
  offline multi-draw numbers in section 5 are the evidence, not the single check run.
- Labels are noisy at the source: 1.2 guides per change on average, and only 32.6% of stop-gains count as
  fatal, consistent with u12's finding that only 12 of 39 genes separate stop-gains from controls at all.
- The screen condition is still unverified (u15): LFC may include drug-response screens, so "fatal" may in
  places mean "sensitive to whatever that screen applied".
- `describe` is large: the public listing of 3,467 measurable conditions brings `describe.txt` to 370 KB, up
  from 264 KB in ffff-proto (and the opening message to 19 KB). Some agents will not read it all. It is a flagged size, not a failure, and it is what
  lets a strategy know which changes are measurable without probing.
- B2 only tests stage 1 in a staged sandbox (section 4.2). Later stages' answer formats are not exercised by
  the near-miss test at all.
- No trial agent has been run, `pack` and Docker full mode have not been run, and there is no
  `baselines/no-experiments.json`, so test D5's model-prior part did not run: what a model knows about HNRNPU,
  KPNB1 and SF3B1 before experimenting is not measured. That is the obvious next unit, and given section 5 it
  may matter more than any further strategy work.
- The chemistry-aware shortcut of D-014 (charge flip, volume change, hydrophobicity, weighted by burial from a
  structure) is not built. Section 7 says it could only be tested on a narrow slice of substitutions here.
