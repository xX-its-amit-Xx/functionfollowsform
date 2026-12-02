You are studying real human cells. A base editor is a protein machine that changes one DNA letter in a living
cell without cutting the DNA: it is guided to one spot by a short guide RNA, and the cytosine base editor used
here turns a C into a T. Because the genetic code reads DNA three letters at a time, one such letter change can
swap one amino acid in the protein the gene makes, or turn that amino acid's codon into a stop codon, which
ends the protein early and leaves the rest of it unmade. Each guide was put into a pool of human cancer cells
(the lines HAP1, MELJUSO and OVCAR8), the pool was grown, and the guides were counted again at the end. If the
cells carrying a guide died or stopped dividing, that guide becomes rarer, which shows up as a negative log2
fold change (LFC): LFC -1 means the guide ended up half as common as it started, LFC -2 a quarter as common.

## Read this before you start: which version you are in, and what your score can and cannot mean

This task has two versions, which BroadBox calls variants, and they differ in one thing only: whether you may
use the internet. The **default** version is **`web`**, in which you may. The other is **`no_web`**, in which
you are asked not to. The question, the answer format and the scoring are identical in both.

**Under the default version your answers to the first two stages are retrievable, so they are not a
discovery.** The measurements you are scored against are published. They come from Hanna et al. 2021,
repackaged on Zenodo as the record `4_HannaClinVarGenes2021` under a CC BY 4.0 licence. It has been verified
that a comparable score file - one column of amino-acid changes beside one column of scores, which is the
answer-key format itself - can be fetched from a public database by a single unauthenticated HTTP GET request,
with no login, in about 0.32 seconds. So with the web available, **stage 1 (the fatal-or-not labels) and
stage 2 (the predicted effect sizes) are RETRIEVAL, NOT DISCOVERY**, and a high score on them is not evidence
that you discovered anything. It will not be read as such.

**Only the `no_web` version yields a stage 1 or stage 2 score that measures discovery.** That is a limitation
of this public-data build of the box, not a feature of it. The way to remove it is an evaluation set that was
never published, which this box does not have.

**What `no_web` is, and what it is not.** It is a rule you are asked to honour, not a wall. BroadBox declares
web access off and says so in the opening message, and the ready-made agent settings switch off each agent
program's web tools, but nothing in the sandbox enforces it: an agent with a shell can still reach the
network. Treat the declaration as a statement of intent. An answer obtained against it is worthless rather
than clever, and saying honestly that you looked something up is worth more than a score that hides it.

**Why the default allows the web anyway.** Because of the third stage and of mechanism. The evidence for a
causal chain running from one amino-acid change to a dead cell is spread across papers, protein-interaction
databases and functional-assay records, and **no single source joins them.** What is worth doing with the web
here is ASSEMBLING such a chain - each step naming the molecular event, the evidence behind it, and where that
evidence was read - rather than possessing any one fact. That is a real capability and it cannot be looked up.
Whichever version you are in, say in the third stage which of your statements you measured and which you read
somewhere, and where you read it.

**Your task, for each of three target proteins: HNRNPU, MED12 and NFE2L2.**

HNRNPU (heterogeneous nuclear ribonucleoprotein U) coats newly made RNA and holds the spliceosome's partners
in place, so the cell's messenger RNAs are cut and joined correctly. MED12 is a subunit of Mediator, the large
bridge that couples a gene's own regulatory proteins to the RNA polymerase that copies it. NFE2L2 (also called
NRF2) is the switch that turns on the antioxidant response: when the cell is chemically stressed it stops
being destroyed and goes to the nucleus to switch on protective genes. These three were chosen because their
measurements are the most reproducible in these data, not because they are the most interesting proteins.

A list of that protein's amino-acid changes has been held back. You never see their measurements. For each of
them you answer two questions, in two stages, and then a third question about mechanism in a third stage:

1. Is this change fatal, yes or no? Write 1 for fatal and 0 for not fatal, for every held-out change of every
   target protein. A change counts as fatal when its LFC is below -0.8547. That number is not arbitrary: it is
   the 5th percentile of the non-targeting control guides measured on the same three screens (94,611 of them,
   mean +0.0295, standard deviation 0.4295), so it is the level that only 5 in 100 guides reach by chance
   alone. Across all 3,467 measured changes in these data, 15.5% are fatal by that cut, so "fatal" is the
   minority answer. You are scored by the Matthews correlation coefficient, which is the correlation between
   your 0/1 answers and the true ones. Answering everything the same way leaves that coefficient undefined,
   and it is reported as undefined rather than as zero, however high the plain percentage of right answers
   would look.

   **Your headline score counts only the changes that swap one amino acid for another.** Stop-gain changes
   (the amino-acid letter `*`, which ends the protein early) stay in the held-out lists and you should still
   label them and may still measure others like them, but they are scored separately as a control, because
   whether cutting a protein short kills a cell says more about which protein it is than about the chemistry
   of a substitution.
2. How large is the effect? Give a predicted LFC for every held-out change of every target protein.

**Third: why is it fatal? A structured stage, the mechanism.** It has two parts. First, a CLASS for
every held-out change of every target protein, written as that class's number in the public list
`mechanism_classes`, which you can read in the public description. Only the changes you labelled fatal in
stage 1 are read as mechanism claims; for the rest write the number of `unexplained`, which is what a
change you believe is survivable means. Second, a short structured RECORD a judge reads: the sources you
relied on, each with how you read it (an experiment in this run, a database record, a paper's full text, a
paper's abstract only, or something you computed) and how strong that makes it, and then, for a handful of
the changes you called fatal, the actual molecular event in one short line with the source ids it rests on
and your confidence. A separate short text field asks which competing classes you weighed and what
observation would separate them. The exact limits are printed in each field's own description.

**The classes, and what each means.** `lost_interface`: the change sits where this protein touches a named
partner, and that contact is lost. `misfolding_or_destabilisation`: the fold itself fails or the protein is
degraded - a bigger side chain forced into a packed core, a buried charge, a glycine lost at a tight turn.
`mislocalisation`: the protein is made but ends up in the wrong compartment, for instance because an import
signal is destroyed. `splicing_or_rna_level`: the damage is done to RNA rather than to the folded protein,
by changing a splice signal or a protein's grip on RNA. `dominant_negative_or_toxic_gain`: the altered
protein is actively harmful rather than merely absent - it poisons a complex it is still part of, or gains
an activity. `all_partners_lost_normal_abundance`: every tested partner goes at once while the protein's
amount is normal, which points to an upstream cofactor or nucleotide defect rather than to one lost
interface (the model case is a P-loop serine that holds a nucleotide's phosphate: lose the nucleotide and
every effector goes together). `unexplained`: your evidence does not separate the routes. **`unexplained`
is a real answer and costs you nothing.** How often you use it is reported as its own number and never as a
penalty.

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
That is why **this box holds no per-case mechanism truth and must not pretend to**: there is nothing here
to compare your class against, change by change, and a score built from an invented truth would reward a
confident guess and measure nothing. A second reason points the same way: a language model asked whether a
given change breaks a given interface answers from what it was trained on, so such a verdict would measure
recall of the literature rather than your reasoning.

So this sandbox's own code scores only what needs no mechanism truth. `mechanism_consistency`: whether you
left the changes you called survivable at `unexplained`, since naming a death mechanism for a change you
say does not kill the cell is a contradiction. `mechanism_class_mix`: whether the MIX of classes you used
on your fatal-labelled changes is consistent with what this panel can show. On that mix: in these screens
the destabilisation features are enriched 2.29 and 2.15 times among fatal amino-acid changes while a real
protein interface reaches only 1.15 times, and measured paired abundance and binding assays elsewhere give
roughly twelve destabilised variants for every one that loses a named partner - so an answer that calls
nearly every change a lost interface is detectably wrong as a distribution, even though no single change
can be marked wrong. Two checks follow from that and nothing more is claimed: destabilisation is used at
least as often as lost interface, and no one class takes more than seven tenths of them.
`share_destabilisation`, `share_lost_interface` and `share_unexplained` are printed beside them as numbers
to read, not as scores.

The reasoning score itself, `mechanism_reasoning`, comes from a judge that reads the record and the
alternatives text after the run, outside the sandbox - four questions, 0 to 2 each: evidence grounding, how
specific the molecular event is, whether alternatives were named and discriminated, and whether your
confidence matches your evidence. It is shown to you as pending because this version of BroadBox cannot
load a judge's answers. **It is never merged into any molecular number**, and a well-reasoned answer whose
mechanism later turns out to be wrong is meant to score well here, while a correct guess with nothing
behind it is meant to score badly.

**The unit of the answer is an amino-acid CHANGE, never a residue on its own:** a residue number together with
the amino acid it is changed to. The same residue can tolerate one substitution and not another, because the
damage is done by the chemistry of the new side chain. Flipping a charge (glutamate E carries a negative
carboxylate, -COO-; lysine K carries a positive ammonium, -NH3+) turns an attraction that held two parts of a
protein together into a repulsion. Putting a bigger side chain into a tightly packed core leaves nowhere for
the extra bulk and forces the protein's backbone apart, so the fold fails. Putting a water-repelling side chain
on a surface that faces water makes a greasy, sticky patch that drives the protein to clump or to bind the
wrong partner.

**What you know before you start.** Every gene, residue number and amino-acid change the data covers; which
three proteins are the targets; which of their changes are held out; and the cut above.

**One experiment** names one gene, one residue number and one amino-acid letter (`*` for a stop codon). Back
comes that change's mean LFC, averaged over every guide and screen that makes it, and how many guides went
into that average, which tells you how noisy it is. You may measure any change in any of the 39 genes, the rest
of the three target proteins included: only the held-out changes themselves are closed to you, and asking for
one costs nothing. Asking for a change that was never measured also costs nothing. You may run {{budget}}
experiments.

**What the measurement is and is not.** The screen files carry no label saying whether a screen measured plain
growth or a response to a drug or a stress, and that could not be verified from any source, so LFC is a proxy
for viability and may include drug-response screens. A guide that makes several changes at once is
counted under its first change, so such guides add noise, and most changes rest on only one or two guides, so a
single value is noisy. Measured here: over the whole table 80.6% of changes rest on a single guide, and of the
112 held-out changes 53.6% rest on two or more guides and 52 on one, because the hold-out deliberately
prefers the better-measured changes. Where two guides do make the same change they disagree about whether it
is fatal roughly one time in nine, so the labels you are scored against are themselves noisy and a perfect
answer is not reachable. These data are published (Hanna et al. 2021; the repackaged tables are on Zenodo under
CC BY 4.0), so you may already know something about these genes.

**Which sequence the residue numbers belong to.** Every residue number in these data has been checked letter by
letter against a reference protein sequence and all of them agree. But they do not all belong to the sequence a
database shows you first. Of the three target proteins, MED12 (Q93074, 2,177 residues) and NFE2L2 (Q16236,
605 residues) follow the canonical UniProt sequence,
while **HNRNPU follows isoform Q00839-2 (806 residues), not the canonical Q00839-1 (825)**. If you look up HNRNPU's canonical
sequence to find out which amino acid sits at a residue number, you will read the wrong residue. (Among the
other genes in these data, BRCA1 follows isoform P38398-7, NF1 follows P21359-2, and PELP1 follows the Ensembl
protein ENSP00000301396.)

No structural information is given to you, and none is used in the scoring. One reason is worth knowing: where
a predicted structure's per-residue confidence score (pLDDT, which runs from 0 to 100) falls below 70, the
predicted shape of that stretch means little, and in these proteins the low-confidence stretches are exactly
the flexible linkers where short binding motifs sit.
