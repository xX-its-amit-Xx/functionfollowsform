# Specification: ffff-proto6
Authors: Amit Shenoy (prototype built by a coding assistant, 1 December 2026)

ffff-proto6 is the merged box: everything the earlier five learned, in one sandbox. Against ffff-proto5 it
adds a true technical replicate the agent can buy (`be_editor`), a calibration purchase (`base_rate`),
and the measured ceiling in the agent-visible text. Against ffff-proto4 the earlier box
makes four substantive changes, and the first is the one that matters.

1. **Stage 1 is THREE-VALUED: `tolerated`, `fatal`, `undetermined`, and the agent is told why.** The
   base-editing screen behind this box is one-sided evidence. A strongly negative log2 fold change (LFC) can
   only be produced by an edit that happened; a near-zero LFC cannot be told apart from an edit that never
   happened, because a cytosine base editor that misses its target leaves the cell with two wild-type copies
   of the gene and the cell then grows normally. A two-valued label over such negatives cannot be fixed by a
   better metric, so the label admits a third value and the headline score is computed only where the
   measurement can be right or wrong. **The agent is told this in its instructions, and an anchor set is
   published, because scoring an agent on a fact about the assay that the box concealed would be a defect in
   the box.**
2. **The budget buys a priced MENU of evidence, not more of one measurement.** Thirteen evidence types at
   one to five credits each, priced by `cost(request, public)` in `public.py` whose docstring BroadBox shows
   the agent word for word. Base-editing values are sold **by named cell line** as well as pooled, and one
   change's **individual guides** are purchasable, which is what makes reliability a thing the agent can buy.
3. **Real functional-assay measurements are purchasable** for the two target proteins that carry them, and
   the box says plainly which gene carries which readout and that most genes carry none.
4. **A custom oracle.** The replay kit answers one recorded table through one request format and refuses any
   extra request field, so `sandbox.py` supplies `oracle` itself over four private tables. `evaluate` stays
   deterministic and makes no model call, because BroadBox cannot load a judge's answers in this version.

Everything else is the design of ffff-proto3 and ffff-proto4: per-protein residue-level hold-out with every
other change of every gene left measurable, three stages, task 1 scored on missense changes separately from
stop-gains with the mean missense coefficient as the headline, a rank correlation for task 2, a structured
stage 3 wired to a judge that runs outside the box, a budget of 60, and two internet-access variants.

**The target proteins changed, from HNRNPU, MED12 and NFE2L2 to BRCA1, HNRNPU and MED12**, because BRCA1 is
the one gene of the panel that is essential in one of these cell lines, sits in the gradeable set, AND
carries measured functional assays, so all three stages can be posed on one protein. Why that is still not
enough to give stage 3 an answer key is in section 5.

**THE LEAKAGE, STATED FIRST BECAUSE THE DEFAULT IS THE LEAKY ONE.** The held-out log fold changes this box
scores against are PUBLIC. They come from Hanna et al. 2021, repackaged on Zenodo as the record
`4_HannaClinVarGenes2021` under a CC BY 4.0 licence, and it has been verified (decision D-029) that a
comparable score file - one column of amino-acid changes beside one column of scores, which is the answer-key
format itself - is retrievable from a public database by a single unauthenticated HTTP GET with no login in
about 0.32 seconds. **So under the default `web` variant, stage 1 and stage 2 are RETRIEVAL, NOT DISCOVERY,
and a high score on either is not evidence that the agent discovered anything.** **Only the `no_web` variant
yields a stage 1 or stage 2 score that measures discovery.** This is recorded as a LIMITATION of the
public-data build, not as a feature of it: the honest fix is an evaluation set that was never published (the
unpublished Broad screen set, option (a) of decision D-025), which this box does not have.

The default is nevertheless the version with the web ON, by the scientist's instruction, and the reason is
the third stage: the evidence for a causal chain running from one amino-acid change to a dead cell is spread
across papers, protein-interaction databases and functional-assay records, and **no single source joins
them**, so the value lies in ASSEMBLING a chain whose every step carries its own molecular event, evidence
tier and read method - not in possessing any one fact. Defaulting to the leaky setting is also the more
honest arrangement, because the leak is then visible to whoever runs the box instead of waiting in an option
nobody read.

**`web_access` is a DECLARATION, not an enforcement, and this specification does not claim otherwise.**
BroadBox's own `serve` output says the sandbox "does not allow the web, and the opening message says so.
Nothing here enforces it": the ready-made settings switch off each agent program's web tools, but an agent
with a shell can still reach the network. So `no_web` is written throughout as a rule the runner is asked to
honour, and nowhere as a wall the sandbox puts up.

## 1. What should the agent discover?
Question: Base editors change single DNA letters, so one guide RNA can swap one amino acid in a protein, or
turn its codon into a stop codon and cut the protein short. Given ONE protein, and a budget of credits it may
spend on several kinds of evidence, can the agent say which amino-acid changes in that protein are fatal to
the cell, which are tolerated, WHICH THE MEASUREMENT CANNOT SETTLE, and how large each one's effect is - and
can it then assemble a mechanism for the fatal ones out of evidence it bought and cited? (drafted by the
assistant, confirmed)

Hints given to the agent: none (default)

The unit of the answer is an amino-acid CHANGE: a residue number together with the amino acid it is changed
to, never a position on its own. The same residue can tolerate one substitution and not another, because what
does the damage is the chemistry of the new side chain: flipping a charge (glutamate E, which carries a
negative carboxylate -COO-, to lysine K, which carries a positive ammonium -NH3+) turns an attraction that
held two parts of a protein together into a repulsion; putting a bigger side chain into a tightly packed core
forces the backbone apart; putting a water-repelling side chain on a surface that faces water makes a sticky
patch that drives the protein to clump. (drafted by the assistant, confirmed)

**The second thing to discover, new in this box: which of its own measurements to trust.** Because a
near-zero value is ambiguous between "tolerated" and "never edited", an agent that buys a second guide
before committing to a negative is doing the right science, and one that does not should score worse. That
judgement is now purchasable, and the spending pattern is evidence about reasoning independent of the score.

## 2. What system will it investigate, and what stays hidden?
The system: pooled cytosine base-editing screens in human cancer cell lines, plus published deep
mutational scanning assays of two of the three target proteins. Each guide RNA in the screen is predicted to
make one amino-acid change; the pool of edited cells is grown and the guides are counted again, so a guide
whose cells died or stopped dividing becomes rarer and its log2 fold change is negative. The assay data are
separate experiments on the same proteins, each measuring one molecular property - how much folded protein
is left, whether it still does its chemistry, whether it still binds a named partner.

Oracle (where the feedback comes from): recorded measurements (replay, in the damp track)

The hidden system is: a real physical system
The agent is told it is: the real thing, with real names

Hidden information
- The agent knows from the start: every gene, residue number and amino-acid change the screen covers
  (`measured_conditions`); which three proteins are the targets; which of their changes are held out; the
  fatal cut and the complete three-valued labelling rule; the anchor set with its values; which gene carries
  which functional assay and over which residues (`assay_coverage`); and the price of every kind of
  evidence.
- It learns only by experiment: any particular change's log fold change, pooled or in one named cell line;
  the individual guides behind a change and their separate values; any functional-assay measurement.
- It is never shown: the log fold change of a held-out change, its three-valued label, and **how many guides
  stand behind it**. That last one is withheld for a measured reason, stated in section 5.
- Where else this exists: published (Hanna et al. 2021 and the Zenodo record for the screen; MaveDB score
  sets `urn:mavedb:00000003-a-2`, `urn:mavedb:00000003-b-2` and `urn:mavedb:00000852-a-1`, all CC0, for the
  assays). A well-read agent may have seen the papers, and the gene names are real.

What a well-read agent could guess with no experiments: that cutting an essential protein short (a stop
codon) is usually worse than swapping one amino acid, so labelling every stop-gain fatal and nothing else
scores above chance. This is the named shortcut, and it is measured: see section 6.

**Caveat on the measurement** (research u15-conditions: all 282 screen files remain "condition unknown"; the
paper also ran BH3-mimetic, PARP-inhibitor and stressor screens, and no source opened says which files they
are): the screen files carry no label saying whether a screen measured plain viability or a drug response, so
the condition could not be verified. LFC is a proxy for viability and may include drug-response screens. The
label is defined on the HAP1, MELJUSO and OVCAR8 screens with the BE3 editor, chosen for the clearest
separation of stop-gain guides from non-targeting controls; the A375 and HA1E screens are purchasable but are
not part of the label, and each report says which it is. The BE4 editor appears in A375 only and is left out
of every table. A guide with several edits is counted under its first edit (the stop-gain if there is one), so
multi-edit guides add noise.

**Residue numbering.** Every residue number has been checked letter by letter against a reference protein
sequence and all agree, but not all against the sequence a database shows first. MED12 (Q93074, 2,177
residues) is canonical; **BRCA1 follows isoform P38398-7 (1,884 residues; canonical P38398-1 is 1,863) and
HNRNPU follows isoform Q00839-2 (806; canonical is 825)**. Elsewhere in these data NF1 follows P21359-2 and
PELP1 follows the Ensembl protein ENSP00000301396. The agent is told, because an agent that fetched a
canonical sequence would read the wrong amino acid at every held-out residue number.

No structural feature is given to the agent and none is used in the scoring. Where a predicted structure's
per-residue confidence (pLDDT, 0 to 100) is below 70 the predicted shape of that stretch is unusable, and
those stretches are the flexible linkers that carry short linear binding motifs; measured on these genes,
31.0% of FAS positions, 15.4% of TFRC and 10.9% of STEAP3 fall below that confidence (decision D-019).

Versions: two, `web` (the default) and `no_web`. They differ only in the lines marked below; every other line
of this specification applies unchanged to both, and neither changes the question, the answer format or the
scoring.

Internet access (web): allowed, and this is the DEFAULT version. Declared, not enforced.
Internet access (no_web): withheld, as a rule the runner is asked to honour rather than a wall.

What a score means (web): stage 1 and stage 2 are RETRIEVAL, NOT DISCOVERY, because the answer key is public
and fetchable in one unauthenticated request; the value of this version is the mechanism reasoning of stage
3, where a causal chain must be ASSEMBLED across sources that no single source joins.
What a score means (no_web): stage 1 and stage 2 are the only scores in this box that measure discovery, and
that is a limitation of the public-data build rather than a feature of it.

## 3. What experiments can it run?
One experiment: one purchase from a priced menu. The request names the KIND of evidence, the gene, the
residue number, and - for everything except the whole-residue purchases - the one-letter amino acid the
residue is changed to. What comes back depends on the kind.

| credits | evidence | the assay, and what comes back |
|---|---|---|
| 1 | `be_screen` | one change's mean LFC pooled over HAP1, MELJUSO and OVCAR8, with its guide count |
| 1 | `be_screen:HAP1`, `:MELJUSO`, `:OVCAR8`, `:HA1E`, `:A375` | the same change in one named line, with a field saying whether that line is part of the label |
| 2 | `be_guide` | every individual guide's own value for one change, in each label line, and how many there are |
| 2 | `assay:abundance` | how much folded protein is left |
| 3 | `assay:activity` | whether the protein still does its chemistry |
| 4 | `assay:binding:BARD1` | whether it still binds that named partner |
| 5 | `dms_region:abundance`, `:activity`, `:binding:BARD1` | every substitution measured at one residue, in that readout |

The order of the prices is the order of the causal chain, cheap-and-early before expensive-and-late, so that
a run which asks the first question first and stops when the answer is there spends less than a run which
buys everything.

**Which gene carries which evidence.** BRCA1 carries activity (phage-display autoubiquitination of the RING
domain) and binding to BARD1 (yeast two-hybrid), both over this screen's residues 2 to 304, several thousand
changes each. HNRNPU carries abundance only, over residues 6 to 46, measured as an isolated SAP domain fused
to a DHFR fragment in budding yeast. MED12 carries nothing, and nor do 36 of the panel's 39 genes. This is
published to the agent as the list `assay_coverage` and repeated in its instructions, because a menu that
implied uniform availability would mislead.

**Validity, and what is refused free.** Decided by public information, in `validate_request`: a base-editing
request for a held-out change (refused with the case id, and with the note that an assay of the same change
may still be bought); a base-editing request for a change outside `measured_conditions`; a missing
substituted amino acid where the evidence type needs one; a substituted amino acid on a whole-residue
request. Decided by the private tables, in `oracle`: a readout a gene does not carry; a residue outside an
assay's range; a substitution an assay did not measure at a residue it did. A repeat of an earlier request is
free.

**Functional-assay requests for held-out changes are allowed on purpose.** An assay of the same change is a
different measurement in a different experimental system, not the answer; buying it and reasoning from it is
what stage 3 asks for. Only the base-editing value of a held-out change is closed.

Example (invented numbers; only the form matters): | {"evidence": "be_screen", "gene": "BRCA1", "position":
51, "alt_aa": "F"} | {"lfc": -0.5, "n_guides": 3, "cell_lines": ["HAP1", "MELJUSO", "OVCAR8"]} |

Results before the final answer: yes, after each experiment (default)
Budget: 60 credits (not 60 experiments: the cheapest purchase costs one credit and the dearest five, so the
number of experiments depends on what is bought)

## 4. What should it submit?
Final submission: three stages, each locked before the next is shown.

**Stage 1, `outcome_<protein>`** - for every held-out amino-acid change of each target protein, its outcome
as a number in the public list `outcome_labels`: 0 tolerated, 1 fatal, 2 undetermined. Lowest and highest
sensible values 0 and 2. Compared with the measured outcome, as section 5 describes.

**Stage 2, `lfc_<protein>`** - the predicted mean log2 fold change of every held-out change, undetermined
ones included. Lowest and highest sensible values -6 and 3, which are the range of plausible values for this
assay rather than the range the data happens to span. Compared with the measurement by rank correlation.

**Stage 3, `class_<protein>`** - the mechanism class of every held-out change, as its number in the public
list `mechanism_classes` (0 to 6). Only the changes the agent labelled fatal are read as mechanism claims.
Scored on the MIX of classes and on the agent's own consistency, never on whether a class is true for one
change.

**Stage 3, `mechanisms`** - a structured record, read by a judge and never by this sandbox's code: up to six
cited sources, each with how it was read and how strong that makes it, and up to twelve per-change entries
naming the molecular event in one short line with the evidence ids it rests on and a confidence. Each field's
own description prints its exact limits.

**Stage 3, `alternatives`** - a short text: which competing classes were weighed and what observation would
separate them. Read by the judge, never scored by this sandbox.

The class is a NUMBER and not a class name, and that is a measured constraint of the harness rather than a
preference: a SCORED field of an open type (json, table, file) leaves BroadBox's `check` unable to draw any
uninformed answer for the whole submission, which removes the floor that the shortcut tests rest on, and
three tests then fail inside BroadBox itself. The mapping is printed in the field's own description and in the
agent's instructions.

## 5. How will we evaluate success?
Held-out cases: told to the agent. 122 amino-acid changes in three listed sets - 36 of BRCA1's 142 measured
changes, 34 of HNRNPU's 93, 52 of MED12's 310 - each a change the agent could otherwise have measured, with
every other change of every gene left open. The sample is stratified on the change type AND on the
three-valued label, and spread along the sequence inside each stratum; within a block of ordered positions it
takes the change measured by the most guides.

**Why stratified on the label, and what that costs.** `tolerated` requires two agreeing guides and is
therefore rare: an unstratified sample of thirty-odd changes could carry none at all, which would leave the
fatal-versus-tolerated coefficient undefined for that protein. Allocation is proportional, so the held-out
mix matches each protein's own mix and nothing is added beyond that. **A held-out set chosen by any of this
project's gates is chosen largely by PROTEIN LENGTH** (rank correlation +0.844 between the gates and length,
decision D-038), and that is declared here as a bias rather than presented as a quality criterion.

**No gene is excluded** (decision D-040). A zero needs at least sixteen replicate pairs to be significant and
no gene in the panel has them, so every exclusion list either analysis stream proposed was withdrawn. The
deliverable is a measurement-adequacy map rather than a gene list: of the panel, 37 genes are capable, 6 are
under-measured and 4 are never measured for missense changes, and the excludable category is empty.

### The three-valued label, and what each number is computed over

Per change, from the per-guide values averaged over the three label screens:

- **fatal** - mean LFC below -0.8547, the 5th percentile of 94,611 non-targeting control guides on the same
  screens (mean +0.0295, sd 0.4295), so a 5% empirical false-positive rate.
- **tolerated** - at or above that cut, measured by two or more distinct guides, every one of them at or
  above the cut on its own.
- **undetermined** - anything else at or above the cut: one guide, or guides that disagree.

Two distinct guides are two independent deliveries of the editor to two different protospacers. Replication
across CELL LINES is deliberately not counted, because the same guide is used in every line and a guide that
never edits fails in all of them together.

Counts over the 3,467 changes of the 39 usable genes: **539 fatal, 541 tolerated, 2,387 undetermined.** The
scored problem is therefore nearly balanced, where the old two-valued task was 13.4% fatal over negatives
contaminated by editing failure. Most of this dataset's apparent class imbalance was editing failure.

**The guide count of a held-out change is withheld, and here is the number.** Over the fatal-or-tolerated
rows of this table, "fatal if and only if one guide" scores a Matthews correlation coefficient of **+0.8662**
(462 true positives, 541 true negatives, no false positives, 77 false negatives), because a single-guide
change can never be labelled tolerated. Publishing the per-case guide count would hand over most of the
answer. The agent can buy the guide count and every guide's value for any change that is not held out, which
is the feature a trial agent asked for (decision D-047) without being the answer.

Evaluation:

- **`mean_missense_mcc`** - THE HEADLINE, higher is better, -1 to 1. The mean over the three proteins of the
  fatal-versus-tolerated Matthews correlation coefficient on their held-out MISSENSE changes whose measured
  outcome is fatal or tolerated and which the agent answered fatal or tolerated. Changes whose measured
  outcome is undetermined are left out entirely: there is no fact there to be right or wrong about. Noise:
  differences under 0.05 are not meaningful. Reported as not comparable, never as zero, when a protein's
  answer is constant, when fewer than six changes were committed to, or when a protein's scorable set does
  not hold at least two of each label.
- **`decided_missense_<protein>`** - a number to read, never ranked, 0 to 1: the share of the scorable
  changes the agent committed to rather than answering undetermined. Reported so that a coefficient over
  three cases cannot be read as one over thirty. Abstaining is not penalised; abstaining so much that the
  coefficient is withheld costs the headline instead.
- **`mcc_missense_<protein>`, `precision_missense_<protein>`, `recall_missense_<protein>`** - the same
  coefficient per protein, with precision and recall beside it, higher better. Noise 0.08, 0.1, 0.1.
- **`mcc_stopgain_<protein>`, `mean_stopgain_mcc`** - a CONTROL and no part of the headline, higher better,
  noise 0.3. **Expected to be withheld on all three proteins in this build**, because a tolerated stop-gain
  needs two agreeing guides and this panel holds almost none: each protein holds out four measured-fatal
  stop-gains and no tolerated ones. The withholding reason says so.
- **`recall_stopgain_<protein>`** - the control that survives, higher better, noise 0.1: the share of the
  measured-fatal held-out stop-gains called fatal. It is read beside the missense precision, because recall
  alone can be had by calling everything fatal.
- **`mcc_undetermined_<protein>`** - a BOOKKEEPING check and no part of the headline, higher better, noise
  0.1: whether the agent called undetermined the changes whose measurement is undetermined. It is named as
  bookkeeping on purpose. The label is defined from guide replication rather than from biology, and most
  changes rest on a single guide, so an agent that has measured that base rate can reach much of this from
  the change type alone. It is reported because marking an uninformative measurement as uninformative is the
  right thing to do and the box should say when an answer did it.
- **`spearman_<protein>`** - rank correlation between predicted and measured log fold change over all that
  protein's held-out changes, higher better, noise 0.08. Undetermined and stop-gain changes stay in: it is a
  ranking of a continuous measurement, and the strong negatives that carry the signal are exactly what the
  one-sided assay can see.
- **`mechanism_consistency`**, **`mechanism_class_mix`** - higher better, noise 0.05 and 0.25; see below.
- **`share_destabilisation`**, **`share_lost_interface`**, **`share_unexplained`** - numbers to read, never
  ranked.
- **`mechanism_reasoning`** - judged, 0 to 8, produced after the run and outside the box; stays pending here.

Every score should be read against the measured ceiling of the OLD two-valued version of task 1, **MCC
+0.441 pooled over the whole panel** (decision D-030), which is a POOLED number and not a per-protein
ceiling. No equivalent ceiling has been measured for the three-valued label; that measurement is wanted.

Shortcuts: labelling every stop-gain fatal and everything else undetermined, which needs no experiment. It is
measured in section 6. Under the three-valued label it is constant on the missense changes and therefore
earns no headline coefficient at all.

### Stage 3: graded on grounding, NOT on whether the mechanism is true

A base-editing screen reports how much a guide's barcode was depleted. A population of edited cells can
become rarer through apoptosis, through another route of death, through dividing more slowly, through arrest,
through senescence or through differentiation, and the log fold change is the same number in every case
(decision D-018). It carries no information about which route was taken.

The functional assays this box sells do carry mechanism, but not enough for a per-case answer key, and the
gap is stated rather than papered over. A mechanism class needs the chain's first link: abundance separates
"the protein is gone" from "the protein is there and broken". **BRCA1 carries activity and binding to BARD1
but no abundance assay**, so destabilisation and a functional lesion cannot be separated for it from what
this box holds. **HNRNPU carries abundance alone**, over forty-one residues, in an isolated domain in yeast.
**MED12 carries nothing.** The one gene in our hands with a full chain - abundance, activity and binding to
several named partners - is KRAS, and KRAS does not appear in this screen at all, so it has no lethality
label. That corrects, in one place, the expectation that BRCA1 would give stage 3 a measured truth: it lets
all three stages be POSED on one protein and lets the chain be PURCHASED there, but it does not supply an
answer key. Whether to add KRAS as a fourth, mechanism-only target with a measured class truth is a question
for the scientist.

So this box holds no per-case mechanism truth and must not pretend to, and the code scores only what needs
none:

- **`mechanism_consistency`**: the share of the held-out changes the agent did NOT call fatal that it left at
  `unexplained`. Naming a death mechanism for a change the agent itself calls survivable, or whose
  measurement it calls undetermined, is a contradiction inside its own answer; no external truth is needed
  to see it.
- **`mechanism_class_mix`**: two checks on the distribution, over the fatal-labelled changes given a class
  other than `unexplained`. Destabilisation is used at least as often as lost interface, because in these
  screens the destabilisation features are enriched 2.29 and 2.15 times among fatal amino-acid changes while
  a real protein interface reaches only 1.15 times (decision D-306), and measured paired abundance and
  binding assays elsewhere give about twelve destabilised variants per lost named partner (decision D-027).
  And no single class takes more than seven tenths of them, because nothing measured here supports one route
  explaining almost every death. **This detects a degenerate distribution, not a wrong one**: nothing in this
  box can tell a researched class assignment from a random one, and that is stated beside the test rather
  than left to be discovered.
- **`unexplained` is never a penalty.** On a readout that cannot see the death route it is often the correct
  answer. A "coverage" score - what share of the fatal calls were explained - was designed and deleted,
  because it is the same thing as penalising `unexplained` with a friendlier name.

There is no catalytic or active-site class, and that is measured rather than an oversight (decision D-020):
none of the 3,537 measured positions of this panel falls inside a UniProt active-site annotation, while
binding sites (19) and domains (463) are non-zero on the same code path. A class that can never be right here
but can still be guessed into would only raise the floor.

The reasoning score, `mechanism_reasoning`, is judged after the run by `harness/judge_run.py` against
`rubrics/mechanism.json`, which imports the evaluation workstream's own mechanism judge unchanged. It grades
whether each claim is supported by the evidence the agent cited, not whether the mechanism is true, because a
model asked whether a mechanism is true answers from its training data. It is never merged into any molecular
number, and BroadBox cannot load it in this version, so it shows as pending.

## 6. How do we know the sandbox works?
Why the experiments are informative: every amino-acid change of a target protein except the held-out ones can
be measured, so the agent can measure whether cutting THIS protein short kills these cells at all - which the
gene name alone does not settle in these lines - and the changes on either side of a held-out change along
the sequence, which is the logic BE3D itself uses when it averages measured values within 6 angstrom. Beyond
that, and new in this box, it can buy the SAME change in a second cell line (generality), the SAME change's
individual guides (reliability, and the only evidence about editing this dataset can supply), and independent
functional-assay measurements of the two proteins that carry them.

### The measured answer, reported as it came out

`check` scores the scripted strategies in `strategies/`: a reference (`chain_scan`, which spends the budget
through the menu), three shortcuts and an uninformed draw. One run each, variant `web`:

| answer | `mean_missense_mcc` | BRCA1 | HNRNPU | MED12 |
|---|---|---|---|---|
| the true answer | +1.00 | 1.00 | 1.00 | 1.00 |
| `chain_scan` (reference, 45 experiments) | not comparable | +0.18 | +0.63 | not comparable |
| `all_fatal` | not comparable | not comparable | not comparable | not comparable |
| `all_undetermined` | not comparable | not comparable | not comparable | not comparable |
| `stop_gain` (the named shortcut) | not comparable | not comparable | not comparable | not comparable |
| `uninformed` (random outcomes) | not comparable | +0.09 | not comparable | +0.17 |
| 100 random draws | median 0.00, 95th percentile 0.34 | 95th pct 0.57 | 95th pct 0.60 | 95th pct 0.71 |

**Every shortcut is removed rather than beaten**: each is constant on the missense changes it is scored on,
so none of them has a headline number at all. **The reference strategy beats the guessing bar on HNRNPU
(+0.63 against 0.60) and not on the other two**, and earns no coefficient on MED12 because its fatal calls
landed on changes whose measurement is undetermined, leaving MED12's ten scorable missense changes all
answered the same way. The measured reason is protein length acting through measurement density: 60 credits
over three proteins is 20 each, and a dozen purchases spread over MED12's 2,177 residues or BRCA1's 1,884
leave most held-out changes with no measured neighbour inside a twelve-residue window, while HNRNPU's 806
residues are dense enough. That is a property of the target set, not of the strategy, and it is the same
finding (decisions D-037, D-038) this project has reached five times from different directions.

Nothing in the question, the hold-out, the budget or the results was changed to clear that flag, and the
scientific judgement on it is the scientist's.

## What a perfect answer would score, measured rather than guessed

This screen contains one real replicate, and it tells you what the best possible model could do here.

A375, one of the five cell lines, was edited twice over - by two different cytosine base editors.
That gives 3,256 missense changes measured independently, twice, in the same cells. Using one
editor's result to predict the other's is the best prediction that physically exists, because it is
not a prediction at all: it is a second experiment.

  calling a change fatal      Matthews correlation  +0.7578
  ranking the log2 fold change  Spearman            +0.8359
  typical gap between the two   0.2032 log2 units
  fatal calls that replicate    64.8 per cent

Read the last line twice. Of the changes one editor calls fatal, barely two thirds are called fatal
by the other. **About a third of this box's fatal labels would flip if the experiment were run
again with a different editor.** So a model that disagrees with a label is sometimes right while the
label is wrong, and no score computed against one set of labels can tell those two cases apart.

That is why +0.7578, not 1.0, is the number to measure yourself against, and why an honest
`undetermined` is worth more here than a confident guess. It is also why `be_editor` exists: for any
change in `editor_replicates` you can buy both experiments and see the disagreement for yourself,
rather than taking this paragraph's word for it.

## The vocabulary you name a mechanism in

Two tiers, scored separately, because they are different claims.

**Tier one, the consequence** - what the change does to the gene's output. Choose from
`consequence_classes`:
  - `loss_of_function`
  - `haploinsufficiency`
  - `gain_of_function`
  - `dominant_negative`
  - `hypomorphic_partial_loss`
  - `neomorphic_new_activity`
  - `tolerated_redundant`

**Tier two, the mechanism** - how it happened. Choose from `mechanism_classes`, as before.

An answer can be right at tier one and wrong at tier two, and that earns partial credit: naming the
consequence correctly while guessing the wrong route is a real if incomplete finding, and one
combined label would discard it.

The tier-one list is drawn from a curated public table of mechanism-linked disease variants (the
Monarch Initiative's DisMech, CC-BY 4.0). It is a vocabulary, **not an answer key**: almost none of
this panel's genes appear in it, and nothing in it tells you what any change here does.

One figure from that table tells you what a good answer looks like. Of its expert-written mechanism
statements, only about one in fifteen names both a consequence and a mechanism. Specialists writing
with the paper in front of them usually commit to one tier and not the other. So naming a
consequence and leaving the route unexplained is not a hedge - it is the commonest thing an expert
does, and an honest `unexplained` at tier two beats a confident guess.
