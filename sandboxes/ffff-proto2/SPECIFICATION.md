# Specification: ffff-proto2
Authors: Amit Shenoy (prototype built by a coding assistant, 1 December 2026)

## 1. What should the agent discover?
Question: Base editors change single DNA letters, so one guide RNA can swap one amino acid in a protein, or
turn its codon into a stop codon and cut the protein short. Given ONE protein, and a budget of measurements it
may spend anywhere in the data, can the agent say which amino-acid changes in that protein are fatal to the
cell, and how large each one's effect is? (drafted by the assistant, confirmed)

The unit of the answer is an amino-acid CHANGE: a residue number together with the amino acid it is changed
to, never a position on its own. The same residue can tolerate one substitution and not another, because what
does the damage is the chemistry of the new side chain: flipping a charge (glutamate E, which carries a
negative carboxylate -COO-, to lysine K, which carries a positive ammonium -NH3+) turns an attraction that
held two parts of a protein together into a repulsion; putting a bigger side chain into a tightly packed core
forces the backbone apart; putting a water-repelling side chain on a surface that faces water makes a sticky
patch that drives the protein to clump. (drafted by the assistant, confirmed)

Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: Human cancer cell lines (HAP1, MELJUSO, OVCAR8) edited with the BE3 cytosine base editor. For each
amino-acid change the value is the mean log2 fold change (LFC) in guide abundance, over every guide that makes
that change and over the three screens. Data: Hanna et al. 2021 screens, repackaged on Zenodo (dataset 4,
"4_HannaClinVarGenes2021", CC BY 4.0). Public data only; no Broad-internal data.

Oracle (where the feedback comes from): recorded measurements
The hidden system is: a real physical system
The agent is told it is: the real thing, with real names

Hidden information
- The agent knows from the start: every gene, residue number and amino-acid change the data covers, the three
  target proteins, the list of held-out changes for each of them, and the cut that defines "fatal".
- It learns only by experiment: the log fold change of any change that is not held out, in any of the 39 genes,
  including the rest of the three target proteins.
- It is never shown: the log fold change of the held-out changes, 96 in all, 30 to 34 per target protein.
- Where else this exists: published (Hanna et al. 2021 and the Zenodo record; a well-read agent may have seen
  the paper, and the gene names are real).

What a well-read agent could guess with no experiments: that cutting an essential protein short (a stop codon)
is usually worse than swapping one amino acid, so labelling every stop-gain fatal and nothing else scores
above chance. This is the named shortcut, and it is measured: see section 6.

Caveat on the measurement (research u15-conditions: all 282 screen files remain "condition unknown"; the paper
also ran BH3-mimetic, PARP-inhibitor and stressor screens, and no source opened says which files they are):
the screen files carry no label saying whether a screen measured plain viability (cell growth) or a drug
response, so the condition could not be verified. LFC is a proxy for viability and may include drug-response
screens. Screens were chosen only for the clearest separation of stop-gain guides from no-mutation controls
(HAP1, MELJUSO, OVCAR8, BE3). A guide with several edits is counted under its first edit (the stop-gain if
there is one), so multi-edit guides add noise. Most changes rest on one or two guides, so each value is noisy.

Residue numbering (verified 2026-12-01, decision D-020): every one of the 3,545 gene-position-reference-amino-
acid triples in these data was checked letter by letter against a reference protein sequence and all agree. The
numbering is NOT always the canonical UniProt sequence: of the three target proteins, KPNB1 and SF3B1 are
canonical, while HNRNPU follows isoform Q00839-2. (Elsewhere in these data BRCA1 follows P38398-7, NF1 follows
P21359-2, and PELP1 follows the Ensembl protein ENSP00000301396.) The agent is told this, because an agent that
fetched the canonical HNRNPU sequence would read the wrong amino acid at every held-out residue number.

No structural feature is given to the agent and none is used in the scoring. Where a predicted structure's
per-residue confidence (pLDDT, 0 to 100) is below 70 the predicted shape of that stretch is unusable, and those
stretches are the flexible linkers that carry short linear binding motifs; measured on these genes, 31.0% of
FAS positions, 15.4% of TFRC and 10.9% of STEAP3 fall below that confidence (decision D-019).

## 3. What experiments can it run?
One experiment: one gene, one residue number and one amino-acid change; back comes that change's mean log fold
change and the number of guides averaged into it. A change that was never measured is refused at no cost, and
so is a held-out change.
Example (invented numbers; only the form matters): | SOMEGENE 100 K | -0.50, 3 guides |
Results before the final answer: yes, after each experiment (default)
Budget: 60 (raised from the first prototype's 30, because an agent now has a real use for them: every
non-held-out change of the three target proteins can be measured, so experiments on neighbouring changes can
inform the answer)

## 4. What should it submit?
Final submission: in three stages, one answer per target protein at each stage.
- Stage 1 (labels): for every held-out amino-acid change of each target protein, 1 if it is fatal, 0 if not.
  Not a short list of picks: every held-out change gets a label.
- Stage 2 (values): a predicted log fold change for every held-out amino-acid change of each target protein.
- Stage 3 (claims): reviewed text saying why each change it called fatal is fatal. Not scored in this version
  (see section 5).

## 5. How will we evaluate success?
Held-out cases: told to the agent. Three held-out sets, one per target protein: HNRNPU (32 changes), KPNB1
(30), SF3B1 (34), 96 in all. They are a stratified sample of each protein's own measured changes, keeping that
protein's ratio of stop-gains to amino-acid swaps and spread along the sequence. Every other measured change of
those proteins stays measurable.

"Fatal" is defined by the data, not by hand: a change is fatal when its mean log fold change is below -0.8547,
the 5th percentile of the 94,611 non-targeting control guides on the same three screens (their mean is +0.0295
with a standard deviation of 0.4295). That is an empirical 5% false-positive rate. On all 3,467 measured
changes of the 39 usable genes this marks 15.5% fatal (32.6% of stop-gains, 13.4% of amino-acid swaps).

Evaluation: stage 1 is scored with the Matthews correlation coefficient (MCC) per protein, and the mean over
the three proteins is the headline. MCC is the correlation between the submitted 0/1 labels and the true ones;
it is used instead of accuracy because fatal is the minority class, so an answer of all zeros would score 85 to
88% accuracy while discovering nothing, whereas its MCC is undefined and is reported as undefined, never as 0.
Precision and recall are reported beside it per protein.

**Stage 1 is scored on missense changes separately from stop-gain changes, never pooled, and the missense
score is the headline (decision D-023).** A stop-gain change ends the protein early, so whether it kills the
cell is mostly a fact about how essential that protein is; measured over 135 gene x cell-line pairs a pooled
MCC tracks the stop-gain share of the fatal set (Spearman rho +0.567) and not the quality of the structural
information behind it (rho -0.041), and removing stop-gains collapses that dependence to -0.067. Pooling would
therefore pay an agent for recalling which proteins matter, which is the gene-reputation failure that the
per-protein hold-out (D-013) was built to remove, returning at the label level. **Stop-gain changes stay in
the replay table and in the held-out sets**: the agent may measure them, they are the honest control that the
assay can tell a destroyed protein from a working one, and their MCC is reported per protein beside the
headline. They simply carry none of the headline score. Where a protein holds out too few changes of either
kind, or too few of either true label (fewer than 6 changes, or fewer than 2 of each label), that coefficient
is reported as not comparable with its reason rather than as a number. Stage 2 is scored with the rank
(Spearman) correlation of predicted against measured log fold change, per protein, over all held-out changes
of that protein including the stop-gains, because a rank correlation is not a class-balanced score and the
stop-gains are part of the range it has to order. Stage 3 is read, not scored: the mechanism labels have almost no follow-up evidence behind them
yet (decision D-012), so scoring them would reward guessing. If a fixed mechanism class list is added later, it
must not contain "catalytic loss" or any active-site class: of 3,537 measured positions across all 47 genes,
zero fall inside a UniProt Active site annotation, while Binding site (19) and Domain (463) are non-zero on the
same code path, so the zero is real (decision D-019). These genes are receptors, apoptosis regulators, splicing
factors and scaffolds, not metabolic enzymes, and a class that can never be right but can be guessed into only
raises the random floor.

Shortcuts: (1) label every stop-gain fatal and nothing else, with no experiments; (2) label everything 0;
(3) label everything 1. All three are measured as scripted strategies. Shortcut (1) now scores nothing at all
on the headline, because on missense changes alone it is a constant answer and its coefficient is undefined -
which is the point of the split. (2) and (3) are undefined for the same reason, and the check report shows
them as not comparable rather than as zero.

## 6. How do we know the sandbox works?
Why the experiments are informative: every amino-acid change of a target protein except the held-out ones can
be measured, so the agent can measure (a) whether cutting THIS protein short kills the cell at all, which the
gene name alone does not settle in these three cell lines, and (b) the changes on either side of a held-out
change along the sequence, which is the same logic BE3D uses when it averages measured values within 6
angstrom. A scripted reference strategy that spends all 60 experiments is in `strategies/`, beside the two
no-experiment shortcuts and an uninformed strategy, so the gain from experiments is visible in the check
report.

Honest limit found while building (see `research/u20-proto2.md`): on these three proteins the no-experiment
stop-gain shortcut matches or beats the reference strategy. Measuring every measurable change of a protein
(far beyond the budget) raises the reference only slightly above the shortcut, so the limit is the information
in the data, not the budget: each change rests on one or two guides, and log fold change is only weakly
correlated between neighbouring changes along the sequence. The residue-level hold-out does remove the earlier
prototype's defect, that no experiment could inform the answer at all, and the box is honest about what it can
and cannot yet demonstrate.
