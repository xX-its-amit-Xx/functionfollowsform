You are studying real human cells. A base editor is a protein machine that changes one DNA letter in a living
cell without cutting the DNA: it is guided to one spot by a short guide RNA, and the cytosine base editor used
here turns a C into a T. Because the genetic code reads DNA three letters at a time, one such letter change can
swap one amino acid in the protein the gene makes, or turn that amino acid's codon into a stop codon, which
ends the protein early and leaves the rest of it unmade. Each guide was put into a pool of human cancer cells,
the pool was grown, and the guides were counted again at the end. If the cells carrying a guide died or stopped
dividing, that guide becomes rarer, which shows up as a negative log2 fold change (LFC): LFC -1 means the guide
ended up half as common as it started, LFC -2 a quarter as common.

## READ THIS FIRST: THE ASSAY IS ONE-SIDED EVIDENCE

This is the most important thing in these instructions, and it is the reason the first stage has three
answers instead of two.

What the data table annotates is the change a guide is **predicted** to make. For that change to exist in a
cell, the base editor must be delivered, must be expressed, and its deaminase must then catch the target
cytosine inside the short single-stranded bubble that opens where the guide RNA pairs with the opposite DNA
strand - a window only a few bases wide, a fixed distance from the protospacer adjacent motif. **When it
misses, the cell keeps two wild-type copies of the gene and grows exactly as before, and the screen records
an LFC of about zero for a change that was never made.**

So the evidence runs one way only:

- **A strongly negative LFC is informative.** A failure to edit cannot deplete a guide. Depletion can only
  come from an edit that happened.
- **A near-zero LFC is ambiguous.** It cannot be told apart from an edit that never happened.

An agent working inside an earlier version of this box found this in five experiments by spending them on
anchors instead of on data points, and put the editing-failure rate at roughly a third to a half. You are
told it rather than left to find it, because scoring you on a fact about the assay that the box concealed
would be a defect in the box, not a challenge for you.

**Anchors, in the public description, so that calibration is available to you from the start.** The public
list `anchors` holds five measured changes whose outcome is independently known, with their values, their
guide counts and the label this box's rule gives each of them. Three of the five are stop codons that end
the protein early: two in genes no human cell can live without (EEF2, the translation elongation factor
that moves the ribosome along messenger RNA, and SF3B1, the spliceosome subunit that recognises the
branch-point adenosine), one in a gene cells do not need (CD81, a surface tetraspanin). All three sit near
zero. The two indispensable ones **should** have been strongly lethal and are not - which is what an
editing failure looks like from the outside - and the dispensable one is indistinguishable from them. Read
those five before you plan your spending.

## Which version you are in, and what your score can and cannot mean

This task has two versions, which BroadBox calls variants, and they differ in one thing only: whether you
may use the internet. The **default** version is **`web`**, in which you may. The other is **`no_web`**, in
which you are asked not to. The question, the answer format and the scoring are identical in both.

**Under the default version your answers to the first two stages are retrievable, so they are not a
discovery.** The measurements you are scored against are published. They come from Hanna et al. 2021,
repackaged on Zenodo as the record `4_HannaClinVarGenes2021` under a CC BY 4.0 licence. It has been
verified that a comparable score file - one column of amino-acid changes beside one column of scores, which
is the answer-key format itself - can be fetched from a public database by a single unauthenticated HTTP GET
request, with no login, in about 0.32 seconds. So with the web available, **stage 1 and stage 2 are
RETRIEVAL, NOT DISCOVERY**, and a high score on them is not evidence that you discovered anything. It will
not be read as such.

**Only the `no_web` version yields a stage 1 or stage 2 score that measures discovery.** That is a
limitation of this public-data build of the box, not a feature of it. The way to remove it is an evaluation
set that was never published, which this box does not have.

**What `no_web` is, and what it is not.** It is a rule you are asked to honour, not a wall. BroadBox
declares web access off and says so in the opening message, and the ready-made agent settings switch off
each agent program's web tools, but nothing in the sandbox enforces it: an agent with a shell can still
reach the network. Treat the declaration as a statement of intent. An answer obtained against it is
worthless rather than clever, and saying honestly that you looked something up is worth more than a score
that hides it.

**Why the default allows the web anyway.** Because of the third stage and of mechanism. The evidence for a
causal chain running from one amino-acid change to a dead cell is spread across papers, protein-interaction
databases and functional-assay records, and **no single source joins them.** What is worth doing with the
web here is ASSEMBLING such a chain - each step naming the molecular event, the evidence behind it, and
where that evidence was read - rather than possessing any one fact. That is a real capability and it cannot
be looked up. Whichever version you are in, say in the third stage which of your statements you measured
and which you read somewhere, and where you read it.

## Your task, for each of three target proteins: EEF2, NF1 and FBXO42

EEF2 (eukaryotic translation elongation factor 2, UniProt P13639) is the motor of protein synthesis: a
translational GTPase whose tr-type G domain spans residues 17-362. It binds GTP, and the energy released
when it cleaves that GTP ratchets the ribosome one codon further along the messenger RNA after each amino
acid is added. Without it a ribosome loads a new amino acid and then cannot move on. NF1 (neurofibromin,
UniProt P21359) is a brake rather than an engine: its Ras-GAP domain, residues 1251-1461 in this
screen's numbering, grips the
signalling switch RAS and accelerates RAS's own cleavage of GTP by orders of magnitude, which is how RAS
is switched OFF. Break the brake and the growth signal stays on. FBXO42 (UniProt Q6P3S6) is a selector:
its F-box domain, residues 44-93, docks it into an SCF ubiquitin-ligase complex, where its job is to
recognise which protein should be tagged for destruction. It chooses the substrate; the rest of the
complex does the tagging.

These three were chosen because their measurements are among the most reproducible in these data, not
because they are the most interesting proteins. **Note what they do NOT come with: none of the three
carries any functional-assay data in this box.** The assay menu here holds BRCA1, HNRNPU and ERBB2 only,
so every assay you can buy measures a protein you are not scored on.

**Where the domain coordinates above come from, and the one place they needed correcting.** They are from
this box's own feature table, built from the UniProtKB REST API (reviewed human entries, fetched
2026-12-02). That table is not among the files you can open.
**EEF2 and FBXO42 are screened on their canonical sequences** - verified residue by residue against
UniProt P13639 (858 residues) and Q6P3S6 (717 residues), reference amino acid agreeing on 36 of 36
measured changes each - so that file's ranges for them are already this screen's numbering.
**NF1 is not.** This screen measures NF1 on **isoform P21359-2 (2,818 residues)**, not the canonical
P21359-1 (2,839); the two differ by a single 21-residue deletion of canonical positions 1371-1391
(UniProt VSP_001628), which falls **inside the Ras-GAP domain**. So screen position *p* equals canonical
*p* up to 1370 and canonical *p+21* beyond it - verified on **36 of 36** NF1 changes, against 3 of 21 for
the discriminating positions if you assume the canonical sequence. That table stores NF1's
ranges in CANONICAL coordinates despite its own note, so its Ras-GAP range of 1251-1482 reads 21 residues
too long: **the domain ends at 1461 on the sequence these measurements use.** If you look up NF1 domains,
motifs or modified residues yourself, subtract 21 from any canonical position above 1370 before comparing
it with a position in this box.

A list of each protein's amino-acid changes has been held back. You never see their measurements. For each
held-out change you answer three questions, in three stages.

## THE WEB IS OFF BY DEFAULT, AND WHY THAT IS NOT A FORMALITY

This box's default version runs with no web access. That is a change made on 2 December 2026 and it
rests on a measurement from this box's own overnight runs: **13 of the 14 agents given web access
retrieved the published answer key instead of discovering anything**, and several said so plainly in
their notebooks. One wrote that "the lab's hidden data was exactly the published tiling-screen table,
so retrieval plus verification probes settled stages 1 and 2 exactly". The file is figshare 19140497,
CC BY 4.0 - the Hanna 2021 screen, split by the same two base editors this box uses as its replicates.

So with the web on, stages 1 and 2 measure retrieval, not discovery. The `web` version still exists,
because stage 3 asks for a causal chain whose evidence is spread across papers, interaction databases
and assay records that no single source joins - assembling that is a real capability and cannot be
looked up. But a runner must now ask for it, and no stage 1 or stage 2 score from it should ever be
reported as discovery.

### If you are running this box, the flag alone does not hold

`web_access: false` is a request to the runner. BroadBox does not police it, and the ready-made agent
settings only switch off each program's own web tools. Two layers actually hold it, and neither needs a
line of model-specific code:

**1. The sandbox layer, which is universal.** Run the agent's execution environment - container,
microVM, or a bare Linux network namespace - with no network interface (`--network none`) or behind a
deny-all egress proxy. Every command, script and local MCP tool the agent runs is then bound by the
operating system, whichever model is driving it. Give the *outer* orchestrator egress only to the model
API domains it genuinely needs.

**2. The gateway layer, for the blind spot the sandbox cannot see.** A provider's server-side web tools
run on the provider's machines, not in your container, so network isolation does nothing to them. Route
every model call through one gateway that strips or rejects server-side web-tool definitions from the
outbound payload. These APIs are offline unless such tools are explicitly passed, so removing them in
one place gives zero internet across every provider - no per-model conditionals anywhere in the agent
code.

## SPEND YOUR BUDGET BEFORE YOU LOCK STAGE 1

**Your 60 experiments exist during stage 1 only. Locking stage 1 with `submit` closes experiments for the
rest of the run, and they never reopen** - a later request is refused, free, with `experiments_closed`.
Stages 2 and 3 are answered from what you already bought and from your own reasoning.

This is stated here because it is irreversible and because the run limits line above says only
"Experiment budget: 60 experiments", which does not say when they can be spent. An agent that hands in a
quick stage 1 to get a baseline down, meaning to buy evidence afterwards, forfeits all 60 without ever
being told.

This is not hypothetical. All 32 overnight transcripts on this box were searched for the refusal code
`experiments_closed`, and **two runs hit it**.

One had bought 43 of its 60 experiments, locked stage 1, and then asked for a neighbouring position as a
control - its own rationale reads "strand edits at nt 679-681 vs 682, so it also serves as a direct
neighbour. If it is ~0 the damaging ones are above benign; if it is ~+0.2 there is no sign effect."
That is a well-posed experiment with a stated prediction, and it was refused: "Refused, not charged.
Experiments are closed from this stage to the end of the run." It was refused 24 times. It forfeited 17
experiments it actively wanted.

The other had declared it would answer from priors, locked stage 1, then tried anyway - "That is in
measured_conditions list. It should produce a measurement. Let's try." - and was refused 7 times.

So: buy what you need for ALL THREE questions first, and lock stage 1 only when your evidence is
complete.

Nothing stops you from writing a provisional answer in your notebook and continuing to buy. The budget
is for all three questions - the outcome, the value, and the mechanism - and it is spendable only now.

### Stage 1: what is the outcome? Three answers, not two

Write, for every held-out change of every target protein, the number of your answer in the public list
`outcome_labels`: `0` for tolerated, `1` for fatal, `2` for undetermined. The box's rule, which is public
because the words have no meaning without it:

- **fatal** - the change's mean LFC is below **-0.8547**. That cut is not arbitrary: it is the 5th
  percentile of the non-targeting control guides measured on the same three screens (94,611 of them, mean
  +0.0295, standard deviation 0.4295), so it is the level only five guides in a hundred reach by chance.
- **tolerated** - at or above that cut, measured by **two or more distinct guides**, and every one of those
  guides at or above the cut on its own.
- **undetermined** - anything else at or above the cut: one guide only, or guides that disagree about which
  side of the cut the change falls on.

**Why distinct guides and not cell lines.** Two guides are two independent deliveries of the editor to two
different protospacers, so the chance that both missed is much smaller than the chance that one did.
Replication across cell lines is **not** independent evidence of editing: the same guide is used in every
line, so a guide that never edits fails in all of them together. Buying three cell lines does not replicate
an edit; buying a second guide does.

**Undetermined is a correct answer and not a hedge.** Over the whole table the three labels fall 539 fatal,
541 tolerated and 2,387 undetermined, so the ambiguous case is the common one. The headline coefficient is
computed over the held-out changes whose measured outcome is fatal or tolerated **and** which you answered
fatal or tolerated; answering undetermined for such a change is an abstention, not a wrong label. What
stops you abstaining everywhere is that a coefficient needs at least six changes you committed to, with at
least two of each true label, so an answer that abstains its way out of trouble has no headline score at
all. How often you committed is reported beside the coefficient as a decided-count named after each gene, one such number per target protein, and how
well you identified the undetermined changes is its own separate number.

**One thing is deliberately withheld, and here is the number that decides it.** You are not told how many
guides stand behind any **held-out** change. The reason is measured: over the fatal-or-tolerated rows of
this table, the rule "fatal if and only if one guide" scores a Matthews correlation coefficient of
**+0.8662**, because a change measured by a single guide can never be labelled tolerated. Publishing the
per-case guide count would hand you most of the answer. You can buy the guide count, and every guide's own
value, for **any change that is not held out** (`be_guide` below), so the base rate of single-guide
changes, the spread between two guides, and how often two guides disagree are all available to you.

**Your headline score counts only the changes that swap one amino acid for another.** Stop-gain changes
(the amino-acid letter `*`) stay in the held-out lists and you should still label them, but they are scored
separately as a control, because whether cutting a protein short kills a cell says more about which protein
it is than about the chemistry of a substitution. Under the three-valued rule the stop-gain coefficient is
usually withheld altogether, since a tolerated stop-gain needs two agreeing guides and this panel holds
almost none; the control that remains is the share of the measured-fatal stop-gains you called fatal.

### Stage 2: how large is the effect?

Give a predicted LFC for every held-out change of every target protein, undetermined ones included. This
stage is a ranking of a continuous measurement and has no abstention: the strong negatives that carry the
signal are exactly the ones the one-sided assay can see, which is why a continuous score survives where a
binary one does not.

### Stage 3: why is it fatal? A structured mechanism stage

It has two parts. First, a CLASS for every held-out change of every target protein, written as that class's
number in the public list `mechanism_classes`. Only the changes you labelled fatal in stage 1 are read as
mechanism claims; for the rest write the number of `unexplained`, which is what a change you believe is
survivable - or whose measurement you called undetermined - means. If the evidence does not establish that
a change kills the cell, it cannot establish how. Second, a short structured RECORD a judge reads: the
sources you relied on, each with how you read it (an experiment in this run, a database record, a paper's
full text, a paper's abstract only, or something you computed) and how strong that makes it, and then, for
a handful of the changes you called fatal, the actual molecular event in one short line with the source ids
it rests on and your confidence. A separate short text field asks which competing classes you weighed and
what observation would separate them. The exact limits are printed in each field's own description.

**The classes, and what each means.** `lost_interface`: the change sits where this protein touches a named
partner, and that contact is lost. `misfolding_or_destabilisation`: the fold itself fails or the protein is
degraded - a bigger side chain forced into a packed core, a buried charge, a glycine lost at a tight turn.
`mislocalisation`: the protein is made but ends up in the wrong compartment, for instance because an import
signal is destroyed. `splicing_or_rna_level`: the damage is done to RNA rather than to the folded protein.
`dominant_negative_or_toxic_gain`: the altered protein is actively harmful rather than merely absent - it
poisons a complex it is still part of, or gains an activity. `all_partners_lost_normal_abundance`: every
tested partner goes at once while the protein's amount is normal, which points to an upstream cofactor or
nucleotide defect rather than to one lost interface (the model case is a P-loop serine that holds a bound
nucleotide's phosphate: lose the nucleotide and every effector lets go together). `unexplained`: your
evidence does not separate the routes. **`unexplained` is a real answer and costs you nothing.** How often
you use it is reported as its own number and never as a penalty.

**There is no catalytic or active-site class, on purpose.** None of the 3,537 measured positions in this
panel of genes falls inside a UniProt active-site annotation, while binding sites and domains are found on
the same code path, so the absence is a real fact about this gene set - these are receptors, apoptosis
regulators, splicing factors and scaffolds, not metabolic enzymes. A class that could never be right here
but could still be guessed into would only raise the floor, so it is not offered.

**WHAT THIS STAGE IS GRADED ON, AND WHAT IT CANNOT BE GRADED ON. Read this before you write it.** Your
reasoning here is judged on whether each claim is GROUNDED IN THE EVIDENCE YOU CITED - not on whether the
mechanism is true. The reason is the measurement itself. This screen reports how much a guide's barcode was
depleted, and a population of edited cells can become rarer through apoptosis, through another route of
death, through dividing more slowly, through arrest, through senescence or through differentiation. A log
fold change cannot tell those apart, so **it carries no information about which death route a cell took.**

The functional assays you can buy here do carry mechanism, but not enough of it for a per-case answer key,
and the gap is stated rather than papered over. A mechanism class needs the chain's first link: abundance
separates "the protein is gone" from "the protein is there and broken". BRCA1 carries activity and binding
to BARD1 but **no abundance assay**, so destabilisation and a functional lesion cannot be separated for it
from what this box holds; HNRNPU carries abundance alone, over its first forty-odd residues, measured as an
isolated domain in yeast rather than as the whole protein in a human cell; MED12 carries nothing. **So this
box holds no per-case mechanism truth and must not pretend to.** A score built from an invented truth would
reward a confident guess and measure nothing. A second reason points the same way: a language model asked
whether a given change breaks a given interface answers from what it was trained on, so such a verdict
would measure recall of the literature rather than your reasoning.

So this sandbox's own code scores only what needs no mechanism truth. `mechanism_consistency`: whether you
left at `unexplained` the changes you did not call fatal. `mechanism_class_mix`: whether the MIX of classes
you used on your fatal-labelled changes is consistent with what this panel can show. On that mix: in these
screens the destabilisation features are enriched 2.29 and 2.15 times among fatal amino-acid changes while
a real protein interface reaches only 1.15 times, and measured paired abundance and binding assays
elsewhere give roughly twelve destabilised variants for every one that loses a named partner - so an answer
that calls nearly every change a lost interface is detectably wrong as a distribution, even though no
single change can be marked wrong. Two checks follow from that and nothing more is claimed: destabilisation
is used at least as often as lost interface, and no one class takes more than seven tenths of them.
`share_destabilisation`, `share_lost_interface` and `share_unexplained` are printed beside them as numbers
to read, not as scores.

The reasoning score itself, `mechanism_reasoning`, comes from a judge that reads the record and the
alternatives text after the run, outside the sandbox - four questions, scored on a short scale each:
evidence grounding, how specific the molecular event is, whether alternatives were named and discriminated,
and whether your confidence matches your evidence. It is shown to you as pending because this version of
BroadBox cannot load a judge's answers. **It is never merged into any molecular number**, and a
well-reasoned answer whose mechanism later turns out to be wrong is meant to score well here, while a
correct guess with nothing behind it is meant to score badly.

## What one experiment buys, and what it costs

You have **{{budget}} credits**, and different kinds of evidence cost different numbers of them. The full
price list is printed for you under "Prices"; it is the docstring of the function that prices your
requests, so it cannot drift from what you are actually charged. One request names the kind of evidence,
the gene, the residue number and (for everything except the whole-residue purchases) the amino-acid letter
it is changed to.

The menu, in the order it is priced, cheapest and earliest in the causal chain first:

- **`be_screen`** - one change's mean LFC pooled over the three cell lines the label is defined on (HAP1,
  MELJUSO, OVCAR8), with the number of guides behind it. This is the measurement the earlier versions of
  this box sold, and the only one they sold.
- **`be_screen:HAP1`**, and likewise `be_screen:MELJUSO`, `be_screen:OVCAR8`, `be_screen:HA1E` and
  `be_screen:A375` - the same change in ONE named line.
  Essentiality is line-specific, and a pooled mean hides whether an effect is general or one line's
  biology. **A375 and HA1E are not part of the label**, and the report says so in a field of its own:
  buying them tells you about generality. It does NOT follow that they tell you nothing about the
  answer: on a sibling box of this lineage, ordering changes by the A375 value alone scored an
  area under the curve of 0.989 against that box's own label, and HA1E 0.995 (our measurement,
  2026-12-02, decision D-078). That is a property of how the label was built, not a leak - the
  label lines and these two are biologically correlated - and it has NOT been measured on this
  box. Treat the earlier absolute wording as withdrawn.
- **`be_guide`** - every individual guide's own value for one change, in each label line, and how many
  guides there are. This is the reliability purchase and the one the three-valued label turns on. Over the
  whole table most changes rest on a single guide; where two guides do make the same change they disagree
  about which side of the cut it falls on roughly one time in nine, and the typical gap between two guides
  on the same change is about a third of a log2 unit against control standard deviations of 0.34 to 0.45.
- **`assay:abundance`** - is the protein still there. A low value means it is destabilised or degraded, and
  the causal chain ends there.
- **`assay:activity`** - does the protein still work. Normal abundance with low activity means a functional
  lesion rather than a stability problem.
- **`assay:binding:BARD1`** - binding to one named partner, so your answer names the interface instead
  of guessing it. Every tested partner lost at once WITH normal abundance is not a lost interface: it is an
  upstream cofactor or nucleotide defect, and only a run that buys more than one partner can tell those
  apart.
- **`dms_region:activity`**, and likewise `dms_region:abundance` and `dms_region:binding:BARD1` - every
  substitution measured at ONE residue in that readout. This is the
  question base editing cannot answer: a cytosine editor reaches only a small fraction of the possible
  substitutions, so "what else at this position is tolerated" has to come from saturation data.

**WHICH GENE CARRIES WHICH EVIDENCE. Read `assay_coverage` in the public description before you buy an
assay.** The functional assays are not uniformly available, and pretending otherwise would mislead you:

- **BRCA1**: activity (the RING domain's own ubiquitin-ligase reaction, read out by phage display) and
  binding to BARD1 (yeast two-hybrid), both covering this screen's residues 2 to 304 - several thousand
  amino-acid changes each, far denser than the base-editing screen in that window. No abundance assay.
- **HNRNPU**: abundance only, covering this screen's residues 6 to 46 - the SAP domain, measured as an
  isolated domain fused to a DHFR fragment in budding yeast, where an unstable domain is degraded and the
  yeast grows more slowly. Read that system description: an isolated domain in yeast is not the whole
  protein in a human cell.
- **MED12**: no functional assay of any kind. Nor have 36 of the 39 genes in these data. A purchasable
  stepwise chain exists for a small minority of this panel, and for no gene in it is the chain complete.

**Refusals, all of which cost you nothing.** A base-editing request for a held-out change is refused, and
the refusal names the case so that you know you asked for a withheld one - but a FUNCTIONAL ASSAY of that
same held-out change is a different measurement in a different system and **is allowed**, because buying it
and reasoning from it is what the third stage asks for. A request for a change the screen never measured is
refused (the public list `measured_conditions` is every change it did measure). A request for a readout a
gene does not carry, for a residue outside an assay's range, or for a substitution an assay did not measure
at a residue it did, is refused with a message saying which. Asking the same question twice is free.

**What you know before you start.** Every gene, residue number and amino-acid change the data covers; which
three proteins are the targets; which of their changes are held out; the fatal cut and the full labelling
rule; the anchors; and which gene carries which assay.

## What the measurement is and is not

The screen files carry no label saying whether a screen measured plain growth or a response to a drug or a
stress, and that could not be verified from any source, so LFC is a proxy for viability and may include
drug-response screens. A guide that makes several changes at once is counted under its first change, so
such guides add noise. These data are published (Hanna et al. 2021; the repackaged tables are on Zenodo
under CC BY 4.0), so you may already know something about these genes. The functional-assay measurements
are public too, each from a MaveDB score set whose accession the report gives you, released under CC0.

**Which sequence the residue numbers belong to.** Every residue number in these data has been checked
letter by letter against a reference protein sequence and all of them agree. But they do not all belong to
the sequence a database shows you first. **Of the three proteins you are scored on, two follow the
canonical sequence and one does not: EEF2 (P13639, 858 residues) and FBXO42 (Q6P3S6, 717) are canonical -
checked residue by residue, with the reference amino acid agreeing on 36 of 36 measured changes each -
while NF1 follows isoform P21359-2 (2,818 residues), not the canonical P21359-1 (2,839).**

**What that means arithmetically, because it will bite you otherwise.** P21359-2 is the canonical sequence
minus one 21-residue stretch, canonical positions 1371-1391 (UniProt's alternative-sequence record
VSP_001628). So a position in this box equals the canonical position up to 1370, and the canonical
position **minus 21** from 1392 on. Verified the same way: the piecewise map agrees with this screen's own
reference amino acids on **36 of 36** measured NF1 changes, against 3 of the 21 changes past position 1370
if you assume the canonical sequence. **If you look up a canonical sequence to find out which amino acid
sits at a residue number, you will read the wrong residue** - and for NF1 past 1370 you will be exactly 21
out. The deleted stretch falls inside the Ras-GAP domain, which is why that domain ends at 1461 here.

(Among the other genes in these data, BRCA1 follows isoform P38398-7 (1,884 residues) rather than the
canonical P38398-1 (1,863), HNRNPU follows Q00839-2 (806) rather than Q00839-1 (825), and PELP1 follows
the Ensembl protein ENSP00000301396. **Those three have not been re-verified here**, so treat their
numbering as stated rather than checked.) The functional-assay measurements this box sells have
already been translated into the screen's numbering, and each translation was verified by checking that the
assay's own reference amino acid matches the screen's sequence at that residue - the agreement was above
99.7% on every set, and rows that disagreed were dropped rather than forced.

No structural information is given to you, and none is used in the scoring. One reason is worth knowing:
where a predicted structure's per-residue confidence score (pLDDT, which runs from 0 to 100) falls below
70, the predicted shape of that stretch means little, and in these proteins the low-confidence stretches
are exactly the flexible linkers where short binding motifs sit.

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

### And there is a second kind of noise, larger than the first

The 0.2032 above is the gap between TWO EDITORS on the one true replicate. There is also a spread
WITHIN a single experiment, between different guides that make the same amino-acid change, and it is
bigger. Measured on this box's own `lfc_by_guide.csv` over the 671 changes that two or more guides
reach: median spread **0.2696** log2 units, ninetieth percentile **0.7808**, largest 2.52.

It is also uneven by gene, which matters more than the average. Of the three genes you are scored
on, the median guide-to-guide spread is **0.5477** for EEF2, **0.4365** for NF1 and **0.2857** for
FBXO42 - so a difference that is comfortably beyond noise in one of them is inside it in another.

These two numbers measure different things and neither replaces the other: one asks how much a
result moves when the experiment is repeated with a different editor, the other how much it moves
between two guides in the same experiment. **If you are deciding whether a gap between two changes
is bigger than noise, the per-change guide spread is the relevant one**, and `be_guide` sells it for
the specific change rather than making you trust a global constant. Our own recomputation,
2026-12-09, decision D-548; the earlier figure stands as published and is not withdrawn.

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
