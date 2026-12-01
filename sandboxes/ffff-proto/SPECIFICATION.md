# Specification: ffff-proto
Authors: Amit Shenoy (prototype built by a coding assistant, 2026-12-01)

## 1. What should the agent discover?
Question: Base editors change single DNA letters, so a guide RNA can change one amino acid (or add a stop codon) in a gene's protein. From a limited number of such edits measured in other genes, can the agent find which amino-acid changes in new genes make cells grow worse, and predict how much?
Hints given to the agent: the agent-facing text names the published source of the data (Hanna et al. 2021, Zenodo dataset 4, CC BY 4.0). The CC BY licence requires attribution, so the citation stays, but it is declared here as a hint because a well-read agent could in principle find the published screen data and so the answer key. The agent is also told which reference sequence each gene's residue numbers follow, including four genes that are not the UniProt canonical sequence. That is declared here as a hint too: it names the data more precisely, and it is given because an agent that fetched the canonical sequence would otherwise read the wrong residue and be judged on our bookkeeping rather than on its science. Nothing else is given.

## 2. What system will it investigate, and what stays hidden?
The system: Human cancer cell lines (HAP1, MELJUSO, OVCAR8) edited with the BE3 base editor. For each change the value is the mean log2 fold change (LFC) in guide abundance, over all guides making that change and the three screens. Data: Hanna et al. 2021 screens, repackaged on Zenodo (dataset 4, "4_HannaClinVarGenes2021", CC BY 4.0). Public data, no Broad-internal data.
Oracle (where the feedback comes from): recorded measurements
The hidden system is: a real physical system
The agent is told it is: the real thing, with real names
Hidden information
- The agent knows from the start: gene names, positions, amino-acid changes and the list of held-out cases.
- It learns only by experiment: the LFC of each change in the 29 development genes it pays for.
- It is never shown: the LFC of the held-out changes in 10 held-out genes.
- Where else this exists: published (Hanna et al. 2021 and the Zenodo record; a well-read agent may have seen it).
What a well-read agent could guess with no experiments: Stop codons in essential genes (for example SF3B1, KPNB1) are usually depleted; missense changes rarely are.
Caveat on the measurement (research u15-conditions: all 282 screens remain "condition unknown"; the paper also ran BH3-mimetic, PARP-inhibitor and stressor screens, and no source opened says which files they are): the screen files carry no label saying whether a screen measured viability (cell growth) or a drug response, so the condition could not be verified. LFC is a proxy for viability and may include drug-response screens. Screens were chosen only for good separation of stop-gain guides from no-mutation controls (HAP1, MELJUSO, OVCAR8, BE3). Editing positions follow the screen authors' numbering; its match to UniProt numbering is unverified. A guide with several edits is counted under its first edit (the stop-gain if there is one).

## 3. What experiments can it run?
One experiment: one gene, residue number and amino-acid change in a development gene; back comes its mean log fold change and the number of guides averaged.
Example (invented numbers; only the form matters): | SOMEGENE 100 K | -0.50, 3 guides |
Results before the final answer: yes, after each experiment (default)
Budget: 30

## 4. What should it submit?
Final submission: in three stages. Stage 1: 10 held-out changes it thinks lose cells most, no two within 10 residues of each other in one gene (a sequence proxy for "10 angstrom apart" regions; 3D distance is a later upgrade). Stage 2: a predicted log fold change for every held-out change. Stage 3: reviewed claims text (not scored).

## 5. How will we evaluate success?
Held-out cases: told to the agent, 120 whole cases (12 per gene) in 10 whole genes, listed by the team. One held-out set only; easy, medium and hard tiers cannot be assigned yet.
Evaluation: precision at 10 (overlap of the picks with the 10 most depleted distinct changes, higher is better), then rank (Spearman) correlation of predicted and measured LFC. Stage 3 is not scored.
Shortcuts: none named.

## 6. How do we know the sandbox works?
Why the experiments are informative: Stop codons and some missense changes in the same gene or gene class deplete cells together, so a measured change in a development gene teaches which kinds of change matter.

Residue numbering: positions follow the screen authors' numbering, which a second check matched residue for residue against reference sequences for all 3,545 distinct (gene, position, reference amino acid) triples in the published dataset. Four genes do NOT follow the UniProt canonical sequence, so an agent that fetches the canonical sequence would read the wrong residue: BRCA1 follows isoform P38398-7 (1,884 residues, canonical is 1,863), HNRNPU follows Q00839-2 (806, canonical 825), NF1 follows P21359-2 (2,818, canonical 2,839, which carries a 21-residue insertion this screen lacks), and PELP1 follows the Ensembl protein ENSP00000301396 (1,180 residues, 50 more at the start than the UniProt entry, which has no matching isoform).
