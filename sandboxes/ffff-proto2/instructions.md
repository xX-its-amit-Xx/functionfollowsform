You are studying real human cells. A base editor is a protein machine that changes one DNA letter in a living
cell without cutting the DNA: it is guided to one spot by a short guide RNA, and the cytosine base editor used
here turns a C into a T. Because the genetic code reads DNA three letters at a time, one such letter change can
swap one amino acid in the protein the gene makes, or turn that amino acid's codon into a stop codon, which
ends the protein early and leaves the rest of it unmade. Each guide was put into a pool of human cancer cells
(the lines HAP1, MELJUSO and OVCAR8), the pool was grown, and the guides were counted again at the end. If the
cells carrying a guide died or stopped dividing, that guide becomes rarer, which shows up as a negative log2
fold change (LFC): LFC -1 means the guide ended up half as common as it started, LFC -2 a quarter as common.

**Your task, for each of three target proteins: HNRNPU, KPNB1 and SF3B1.**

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
single value is noisy. These data are published (Hanna et al. 2021; the repackaged tables are on Zenodo under
CC BY 4.0), so you may already know something about these genes.

**Which sequence the residue numbers belong to.** Every residue number in these data has been checked letter by
letter against a reference protein sequence and all of them agree. But they do not all belong to the sequence a
database shows you first. Of the three target proteins, KPNB1 and SF3B1 follow the canonical UniProt sequence,
while **HNRNPU follows isoform Q00839-2, not the canonical Q00839-1**. If you look up HNRNPU's canonical
sequence to find out which amino acid sits at a residue number, you will read the wrong residue. (Among the
other genes in these data, BRCA1 follows isoform P38398-7, NF1 follows P21359-2, and PELP1 follows the Ensembl
protein ENSP00000301396.)

No structural information is given to you, and none is used in the scoring. One reason is worth knowing: where
a predicted structure's per-residue confidence score (pLDDT, which runs from 0 to 100) falls below 70, the
predicted shape of that stretch means little, and in these proteins the low-confidence stretches are exactly
the flexible linkers where short binding motifs sit.
