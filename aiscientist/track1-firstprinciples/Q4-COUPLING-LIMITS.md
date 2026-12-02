# Q4-COUPLING-LIMITS.md — what a coevolution statistic cannot separate, measured

Track 2 (evolution, sequence and structure to function), Queen 4 (coevolution). Written 2026-12-02,
before any coupling statistic was computed, so that the limits are a pre-registration and not an
excuse written after a disappointing number.

**Words spelled out at first use, because a document is read alone.**
*Coevolution*: two positions in a protein whose amino-acid identities change together across
species. *Column*: one position of a protein, read down a stack of aligned sequences from many
species — an alignment is that stack, and a column is one vertical slice of it. *Mutual information
(MI)*: a measure, in bits, of how much knowing the amino acid in one column tells you about the
amino acid in another; zero when they are independent. *Average product correction (APC)*: a
subtraction applied to each pair's MI, built from the two columns' average MI with everything else.
*Direct coupling analysis (DCA)*: a model fitted to the whole alignment at once that tries to
separate two columns' direct dependence from dependence routed through other columns.
*Pseudolikelihood*: a cheap way to fit that model, one column at a time against all the others.
*Neff* (effective number of sequences): the sequence count after near-duplicate sequences are
down-weighted, so that two hundred near-identical mammals count for far less than two hundred.
*AUROC* (area under the receiver operating characteristic curve): the probability that a randomly
chosen fatal position scores above a randomly chosen non-fatal one; 0.5 is chance. *MCC* (Matthews
correlation coefficient): a correlation between predicted and true binary labels, where 0 is chance
and 1 is perfect, and which — unlike accuracy — is not flattered by a rare positive class.
*Relative solvent accessibility (RSA)*: how much of a residue's surface is reachable by water in the
folded structure; near 0 is buried in the core, near 1 is fully exposed. *Log fold change (LFC)*:
how much a cell population carrying one edit grew or shrank relative to the starting pool, on a
logarithmic scale, so a strong negative number means the edited cells died out.

---

## The point, first

A high mutual information between two columns has **three possible causes, and the statistic cannot
tell them apart**. Two of the three are uninteresting for our question, and the published
measurements say the uninteresting two are the larger part of the signal. Worse, the correction
everybody uses — APC — has been measured to remove mostly the *wrong one* of the three.

And on our side of the problem, the numbers are now measured rather than guessed. The bar is low and
the sample is small:

| quantity | value | the measure that produced it |
|---|---|---|
| positions with a usable missense label | **3,154** | distinct (gene, canonical position) with a measured missense change and a control threshold; stop-gains excluded (D-023) |
| of those, fatal | **631 (20.01%)** | at least one change at that position with LFC below the 5th percentile of non-targeting control guides for the same editor and cell line |
| intraclass correlation of the fatal label by gene | **0.1132** | one-way random-effects estimator over 47 genes, mean 67.1 positions per gene |
| design effect from that clustering | **8.49** | 1 + (mean cluster size − 1) × ICC |
| **effective** positions, not 3,154 | **372** | 3,154 ÷ 8.49 |
| smallest AUROC this sample can detect | **0.611** | 80% power, two-sided alpha 0.05, on the clustered effective n |
| AUROC of **protein length alone**, pooled | **0.585** | Mann-Whitney AUROC, 3,154 positions, score = the gene's length, constant within a gene |
| AUROC of burial (1 − RSA), pooled | **0.599** | same, 2,828 positions carrying an RSA value, predicted AlphaFold model |
| AUROC of burial, **within gene**, count-weighted | **0.568** | per-gene AUROCs averaged, weighted by positions |

Read those last three rows together, because they are the whole problem in three numbers. **A score
containing no residue-level information at all — the protein's length, identical for every position
in the gene — reaches pooled AUROC 0.585.** Burial, a real structural quantity, reaches 0.599.
The detection floor is 0.611. So the window in which coupling degree can be both *statistically
visible* and *not explicable as a per-gene constant* opens only above about **0.61**, and anything
reported between 0.50 and 0.61 is not a finding.

That is the honest frame. It was computed before the statistic.

---

## The three causes, with the mechanism of each

### 1. Direct — the two residues interact
Two side chains touch. The clearest case is a salt bridge: the carboxylate of an aspartate or
glutamate carries a negative charge, the ammonium of a lysine or the guanidinium of an arginine
carries a positive one, and at a few ångströms the electrostatic attraction is worth a kilocalorie
or two of folding stability. If a lineage flips the negative partner to positive, the pair now
repels and the fold loses that stability — unless the partner flips the other way in the same
lineage. Over millions of years the two columns' identities therefore move together. The same
signature arises without contact when two residues jointly line a pocket, or jointly hold a
hydrophobic core at the right volume: change one and the other must compensate.

**This is the only cause we want**, and it is the one a position-by-position conservation score
cannot see: a position can be variable across species yet absolutely constrained *given* its
partner.

### 2. Transitive — both coupled to a third position
If position A is directly coupled to C, and B is also directly coupled to C, then A and B correlate
with each other while never touching. Two clocks set from the same radio time signal agree to the
second and are connected to nothing but the transmitter. In a protein this happens constantly,
because a core is a web: dozens of residues are all constrained by the same packing. DCA exists to
attack exactly this — it fits a model in which every pair has its own direct parameter, so the
dependence that runs through C is absorbed by A–C and B–C instead of appearing as A–B. Morcos and
colleagues state the purpose plainly: *"Crucial to this inference is the ability to disentangle
direct and indirect correlations, as accomplished by the recently introduced direct-coupling
analysis"* (Morcos et al. 2011, Abstract, PART).

Mutual information, even with APC, **does not do this at all**. MI-APC is a pairwise statistic with
no model of the other L−2 columns. So every transitive correlation in the protein's core stays in
the MI-APC table, and a core residue acquires a large apparent degree for a reason that is
geometric bookkeeping, not biology.

### 3. Phylogenetic — both just track the species tree
The sequences in an alignment are not independent samples: they are leaves of a tree, and close
relatives share most of their state because they share an ancestor, not because of any constraint.
Two positions that happened to change on the *same branch*, once, leave every descendant of that
branch carrying both changes — and the pair then looks strongly coupled from a single historical
accident. Vorberg, Seemayer and Söding give the two-position worked example (2018, Introduction,
FULL): after two independent mutations in two branches, *"The first and second position will
therefore appear to be statistically coupled even though they are not."*

---

## The result that changes the design: APC corrects the wrong one

The standard correction is MIp = MI − APC, where (Dunn, Wahl and Gloor 2008, Section 2, PART —
verbatim) *"We use MIp to denote the difference, i.e., MIp(a, b) = MI(a,b) − APC(a,b)"*, and the
correction term is, in the paper's own prose (Section 2, PART — verbatim), the quantity that
*"may be expressed as the product of the average MIb values of positions a and b with all other
positions in the set"*, *"divided by the average MIb of all positions in the set"*. The paper's
title is *"Mutual information without the influence of phylogeny or entropy..."*, and the natural
reading — that APC removes the phylogenetic cause — is the reading this track would have taken.

**That reading is wrong, and the correction has been measured.** Vorberg, Seemayer and Söding 2018
(FULL) name three noise sources — *"random sampling noise due to the limited number of sequences,
phylogenetic noise due to the evolutionary relatedness of sequences in the MSA, and entropic noise
or rather bias, which biases high-entropy columns towards higher scores"* (Introduction) — and then:

- *"The observation that both corrections can be expressed as a product of two factors depending
  only on each column separately explains partly the success of APC and suggests that it mainly
  corrects for entropy noise."* (Introduction)
- *"Taken together, these three insights explain why the APC includes the EntC, which corrects for
  most of the bias."* (Discussion, "The average product correction explained")
- *"The contribution of entropy noise to the drop in precision is roughly two times larger than
  that of the phylogenetic noise."* (Results, on synthetic alignments simulated along a star tree
  and a binary tree with known couplings)

So: the dominant background is **entropy** — how variable each column is on its own — and APC mostly
removes that one. Entropy per column is, to a monotone transformation, *the conservation statistic
Queen 3 is building*. Which means the single largest thing MI-APC has in common with the rest of
Track 2 is not an independent witness at all; and this project's own rule (D-034) is that two
agreeing estimates built the same way are **one** estimate. A coupling degree that correlates with
lethality only because its columns are conserved is Queen 3's deliverable with a more expensive
computation in front of it.

There is a second, sharper warning in the same paper, and it is about our workflow rather than our
statistic (Introduction, FULL): *"We repeatedly made the experience that a promising extension to
the standard MRF model that considerably improved the contact prediction performance before applying
the APC was doomed to failure because it inexplicably yielded worse results than the baseline method
after applying APC."* Any improvement we find pre-correction must therefore be re-measured
post-correction before it is believed.

## And the result that says the whole family of methods may be measuring conservation

Talavera, Lovell and Whelan 2015 (FULL) tested the premise directly, on two curated phylogenies
(155 rat trypsin sequences, 73 human pepsin sequences) and on the 150-family PSICOV benchmark whose
families range from 150 to 74,836 sequences. Their finding, verbatim (Results, "Evolutionary Origin
of Observable Covariation"):

> *"In all cases single substitutions substantially outnumber double substitutions, meaning that the
> majority of the covariation signal originates from single site substitutions, rather than
> correlated substitutions occurring on the same branch, and that the slight increase in double
> changes may be evidence of a weak coevolutionary signal."*

And the consequence that bears on our bar (Results, "The Relationship between Covariation and
Evolutionary Rate", FULL):

> *"strategies based on the tree structure such as the ratio between single and double substitutions
> or based on an evolutionary model (e.g., the mean of the sites evolutionary rate) perform as well
> as, and even can outperform, the best covariation-based approaches"*

A single-position rate statistic matching a pair statistic is exactly the "one witness, two coats"
failure. Their mechanism for why pair methods nonetheless find contacts is also measured: entropy
and evolutionary rate correlate at R = 0.92 (trypsin) and 0.90 (pepsin); corrected covariation
measures select slowly evolving sites; slowly evolving sites sit in the core; and in trypsin, of the
105 pairs in which both residues are completely buried, 67.6% are within 10 Å of each other. So the
pair statistic finds contacts **by finding the core**. In our problem the core is burial, which is
Track 1's declared input and measured here at pooled AUROC 0.599.

**What this does NOT establish**, and the distinction matters: both of those papers measure contact
prediction, not fitness. It is entirely possible for a statistic to be a poor contact detector and a
useful lethality detector — a position whose *partners* are many may be load-bearing for reasons
that have nothing to do with whether the top-ranked pair is a true contact. That is the one genuine
reason to run this at all, and it is a hypothesis, not a result.

---

## The control, and the honest admission that the brief's version is not enough

The brief assigned two controls: **column-wise permutation within clades**, and **clade-balanced
subsampling**. Both are worth running. Neither separates the three causes, and for the second one
the primary record says so explicitly (Vorberg et al. 2018, Introduction, FULL):

> *"the stochastic noise, entropy-dependent noise and phylogenetic noise cannot be modified
> independently (for example by subsampling), as these noise sources are indirect, complex
> consequences of learning on only a limited number of sequences that are statistically dependent on
> each other according to their phylogenetic relationship."*

That is a published, direct contradiction of the assumption behind clade-balanced subsampling as a
clean phylogenetic control, and reporting it is more useful than quietly running the control anyway.
So the control battery is four nulls, each targeting a named cause, with what each one leaves alone
stated beside it:

| null | how it is built | which cause it removes | what it leaves untouched |
|---|---|---|---|
| **N1. Within-clade column permutation** | shuffle each column's values independently among the sequences **inside** each clade, keeping clade membership and each column's amino-acid composition exactly | all real coupling, within and between clades | between-clade structure, so the tree's deep shape still generates apparent coupling. This null is therefore a floor for *within-clade* coupling only |
| **N2. Clade-balanced subsampling** | draw equal numbers of sequences per clade, repeatedly; recompute | reduces the weight of over-represented clades | nothing cleanly. Per S6 above, it changes sampling noise, entropy and phylogeny together. Report it as a **stability** check, never as a phylogenetic control |
| **N3. Entropy-matched pair null (analytic)** | for each observed pair, compare its MI-APC against the distribution of MI-APC over pairs matched on both columns' reweighted entropy to within a fixed tolerance | the entropy cause — the one Vorberg et al. measure as the largest | direct and transitive coupling, and phylogeny insofar as phylogeny acts through entropy |
| **N4. Tree-preserving generative null** | simulate sequences down the gene's own estimated tree under a model with **zero** pairwise couplings (the CCMgen design, Vorberg et al. 2018, FULL) | nothing real, by construction — it is a pure phylogeny-plus-entropy world | this is the only null in the list that cleanly isolates "what the tree alone produces", which is why it is specified even though it is the most work |

The **reporting rule** that follows, and it is the deliverable: a pair is reported as coupled only
with its value, the 95th percentile of the matched null, and the fraction of top-ranked pairs that
survive each null separately. The template is the collaborator's own permutation null in D-053,
whose 95th percentiles of +0.08 and +0.12 are what licensed their claim that their signal was real
and their search simply could not find more of it. A number without its null is not reportable here.

**The transitive cause has no null.** It is not removable by any shuffle, because it is a real
statistical dependence in the real alignment. It is removable only by *modelling*, which is what DCA
does. So the design has one arm for it: where a Pfam domain window is deep enough, run a
pseudolikelihood DCA on that window and report, for the top MI-APC pairs, what fraction survive in
the DCA ranking. The pairs that MI-APC ranks highly and DCA does not are the transitive ones, and
their count is the measurement of how much of the MI-APC table was transitive. That comparison is
the only honest estimate of cause 2 available at this scale, and it is bounded to the domains.

---

## Can we even run the DCA arm? The depth and coverage numbers, curated

From the InterPro application programming interface (API) on 2026-12-02 (FULL; the JSON records are
cached in `Q4-coupling-pfam_raw.json`, and `Q4-coupling-pfam_domains.csv` carries one row per domain instance):

| quantity | value | measure |
|---|---|---|
| genes with at least one Pfam domain | **47 of 47** | `/entry/pfam/protein/uniprot/{acc}/`, one call per gene |
| Pfam domain instances | **131** | match fragments, canonical coordinates |
| distinct Pfam families | **105** | distinct accessions among those matches |
| annotated screen positions inside a Pfam domain | **13,689 of 31,200 (43.87%)** | union of domain ranges intersected with `canonical_position` |
| **labelled missense** positions inside a Pfam domain | **1,390 of 3,154 (44.07%)**, of which **294 fatal** | `Q4-coupling-realised_n.csv` |
| of those, in windows whose raw UniProt match count exceeds 100 × window length | **775 (180 fatal)** | upper-bound depth band |
| labelled positions in a gene whose coordinates need remapping | **594**, of which **143** inside a domain | BRCA1, HNRNPU, NF1, PELP1 |

The depth thresholds come from the primary record (Morcos et al. 2011, PART): *"such studies require
a large number (e.g., the order of 1,000) of homologous yet variable protein sequences"*
(Introduction), *"an effective number of Meff of approximately 250 is already sufficient to reach TP
rates close to one"* ("Intradomain Contacts"), and *"Sequence datasets were extracted primarily from
Pfam families with more than 1,000 nonredundant sequences"* (Methods).

**Two warnings about the depth column, both of which are the kind of error this project has made
before.** First, `counters.proteins` from InterPro is the raw number of UniProt proteins matching
the family's hidden Markov model — **it is not Neff**, and the gap between them is exactly the
near-duplicate down-weighting, typically a factor of several. Every ratio in
`Q4-coupling-pfam_domains.csv` is therefore labelled `raw_seqs_over_L_upper_bound`, and an upper bound is
safe in one direction only: a window that fails it certainly fails the real ratio, a window that
passes it may still fail. Second, the frequently quoted "Neff/L ≥ 1" rule is **NOT established by
anything read here** — the one paper that would establish it returned a bot-verification page and is
tagged NOT-OPENED in `Q4-coupling-sources.csv` row S10. Q4 therefore uses the Meff counts above, which were
read, and treats any Neff/L figure as a convenience ratio with no primary record behind it.

And the realised sample for the DCA arm, after clustering: **1,390 positions in 47 genes, intraclass
correlation 0.1282, design effect 4.66, effective n 298, minimum detectable AUROC 0.611** (naive,
unclustered, it would read 0.552 — the gap between 0.552 and 0.611 is precisely the overstatement
that ignoring gene clustering would have produced).

---

## The power calculation, stated as the negative result's denominator

If coupling degree shows nothing, this is the sentence that ships with it, and every number in it is
in `Q4-coupling-power.json` and `Q4-coupling-realised_n.json`:

> Coupling degree, computed as mutual information with average product correction on *N* positions
> across 47 genes, separated fatal from non-fatal positions with AUROC *X* (95% confidence interval
> ...), against a minimum detectable AUROC of **0.611** at 80% power and two-sided alpha 0.05 on an
> effective sample of **298–372 positions** (3,154 raw positions, or 1,390 inside a Pfam window,
> divided by a design effect of 4.66–8.49 arising from an intraclass correlation of the fatal label
> by gene of 0.113–0.128). The comparison bar was pooled AUROC **0.585** for protein length alone
> and **0.599** for burial. **This study could not have detected an AUROC below 0.611, so a result in
> that range is an absence of power and not an absence of effect.**

That last clause is the project's own standing rule (one metric's zero is not an absence) applied
before the fact rather than after.

**What would make it a real negative rather than an underpowered one.** Three things, all
pre-specified: (a) the within-gene AUROC, which removes the length component entirely, is reported
alongside the pooled one, and the pooled-minus-within-gene gap is quoted; (b) degree is partialled
on reweighted column entropy, so the claim is about coupling and not about conservation; (c) the
analysis is repeated on the 775 positions in the deepest windows, where the statistic has the best
chance, and a null result *there* is worth far more than a null result over all 1,390.

---

## What this contribution cannot say

This is the most useful section in the document, and it is written at the same length as the claims.

1. **It cannot say that a coupled pair is in contact.** MI-APC has no model of the other columns, so
   every transitive correlation remains in the table. Only the DCA arm addresses that, and only
   inside Pfam windows, which hold 1,390 of 3,154 labelled positions (44.07%).
2. **It cannot say that a high-degree position is load-bearing *because* of coupling.** The measured
   literature says the majority of the covariation signal comes from single-site substitutions
   (Talavera et al. 2015, FULL), that the correction we apply mostly removes entropy rather than
   phylogeny (Vorberg et al. 2018, FULL), and that entropy noise is about twice phylogenetic noise.
   Unless degree survives partialling on column entropy, the honest description of the result is
   "conservation, computed expensively".
3. **It cannot separate the three causes.** Not with these controls, not with any. N1 bounds
   within-clade coupling, N3 bounds the entropy cause, N4 bounds what the tree alone makes, and the
   DCA comparison bounds the transitive part — four partial bounds, not a decomposition. The
   residual after all four is still a mixture.
4. **It cannot use clade-balanced subsampling as a phylogenetic control.** The primary record says
   the noise sources cannot be modified independently by subsampling (S6, FULL). It is a stability
   check.
5. **It cannot detect an AUROC below 0.611** on the clustered effective sample, or an AUROC below
   about 0.585 that is distinguishable from a statistic that is nothing but protein length.
6. **It cannot say anything about the 1,764 labelled positions outside Pfam windows** for the DCA
   arm — 55.93% of the labelled sample. For those, only the orthologue-alignment MI arm applies, and
   its depth is the depth of one human gene's orthologues, which is far below the Meff of 250 that
   Morcos et al. report as sufficient for high true-positive rates.
7. **It cannot use the domain coordinates for BRCA1, HNRNPU, NF1 or PELP1 as fetched.** InterPro
   returns canonical coordinates; those four genes are screened on P38398-7, Q00839-2, P21359-2 and
   ENSP00000301396 (D-300). 594 labelled positions, 143 of them inside a domain, are affected. PELP1
   is worse than the other three: its screened sequence is an Ensembl protein identifier with no
   UniProt isoform suffix, so there is no isoform record to map against, only an alignment.
8. **It cannot escape the one-sided label.** A position with no fatal change is "tolerated or never
   edited", at an editing-failure rate of roughly a third (D-045). Every AUROC here is measured
   against a contaminated negative class and is biased towards 0.5 by an unknown amount. A low AUROC
   is therefore *doubly* uninformative: it could be no signal, no power, or label contamination.
9. **It cannot say which amino acid to put at a coupled position.** Degree is a property of a
   position, not of a substitution, and our editors reach only 26 of 380 ordered substitutions and
   never introduce proline, alanine, glycine or valine (D-015, D-306). A pair statistic says nothing
   about the 354 substitutions the assay cannot make; that is Queen 5's deliverable, not this one.
10. **It cannot claim corroboration from agreement with Queen 3's conservation score.** They share
    the same alignments, and APC's background term is built from column-wise averages that are
    close kin to column entropy. Agreement between them is one estimate reported twice (D-034).
11. **It has computed no coupling.** Every number in this document is a feasibility number, a bar,
    a confound or a power figure. Nothing here says the signal exists or does not. The files that
    would say so are `coupling_pairs.csv` and `coupling_degree.csv`, and they do not exist yet.
12. **The APC formula was not read verbatim.** Equation 5 of Dunn et al. 2008 is rendered as an
    image on the page that was opened; only the prose description and the MIp definition were read
    (S1, PART). The worker must verify the formula against the PDF before implementing it, and must
    not take it from this document.

---

## The generalisable principle, because it is not about proteins

The shape of this problem recurs wherever a correlation is computed over non-independent units.
Two columns of a protein alignment are correlated for three reasons: they interact, they are both
tied to a third thing, or they share an ancestor. Swap the nouns and you have the standard problem
of observational statistics — confounding, mediation, and shared history — and the three fixes are
always the same three: model the third variable rather than correct for it (DCA, or a regression
with the mediator in it); match or stratify on the nuisance quantity (the entropy-matched null, or
propensity matching); and simulate the dependence structure with the effect set to zero (the
tree-preserving generative null, or a parametric bootstrap). The reason the third one is the
strongest is that it is the only one that constructs the world in which the claim is false and shows
what that world produces. The same move is what separates a real excess of cases from a clustering
of relatives in epidemiology, and a real trading signal from a backtest in finance: build the null
world, then ask whether the real number lives outside it.

And the specific trap here generalises too: **the correction everyone uses may not correct what its
title says it corrects.** APC was adopted because it worked, and the measurement of *why* it works
came ten years later and said "mostly entropy, not phylogeny". Before trusting any standard
correction, find the paper that measured what it removes — not the paper that proposed it.

---

## Files

| file | what it holds |
|---|---|
| `Q4-coupling-power.py`, `Q4-coupling-power.json`, `Q4-coupling_power.csv`, `Q4-coupling_power_by_gene.csv`, `Q4-coupling_feasibility.csv` | the clustered power calculation and the pair-count feasibility |
| `Q4-coupling-fetch_pfam.py`, `Q4-coupling-pfam_domains.csv`, `Q4-coupling-pfam_gene_coverage.csv`, `Q4-coupling-pfam_raw.json` | the curated Pfam domain windows and family depths from InterPro |
| `Q4-coupling-realised_n.py`, `Q4-coupling-realised_n.csv`, `Q4-coupling-realised_n.json` | the intersection of labelled positions with domain windows, by depth band |
| `Q4-coupling-confound_bar.py`, `Q4-coupling-confound_bar.csv`, `Q4-coupling-confound_bar.json` | the length and burial bars, pooled and within gene |
| `Q4-coupling-sources.csv` | every external claim with its primary record, read method and what it does not establish |
| `Q4-COUPLING-DATA-PROVENANCE.md` | column-by-column provenance for the curated tables |
| `Q4-SPEC-coupling.md` | the implementation specification for the worker |

Run environment: resource guard read `HALT ram_free=22.8GB (18%) cpu=53% commit=93%` at the start of
this work and `WARN ram_free=25.9GB (21%) cpu=38% commit=86% c_free=24.8GB d_free=3.8GB` partway
through. Every script in this set is pure standard library, streams its inputs, and holds nothing
large in memory; the heaviest operation performed was 152 HTTPS requests to InterPro at roughly three
per second. No alignment was built and no model was loaded, because that is the worker's step and it
is the step that needs OK rather than WARN.
