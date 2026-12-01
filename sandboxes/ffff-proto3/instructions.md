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
them you answer two questions, in two stages:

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

A third stage asks you to write, in your own words, why each change you called fatal is fatal. That text is
read by people and is not scored.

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
