# Specification: ffff-proto4
Authors: Amit Shenoy (prototype built by a coding assistant, 1 December 2026)

ffff-proto4 is ffff-proto3 with ONE substantive change: **stage 3 is no longer a single block of reviewed
free text. It is a structured mechanism answer, partly scored by the sandbox's own code and judged for
reasoning by a judge that runs after the run, outside the box.** Everything else is the same design - the
three target proteins HNRNPU, MED12 and NFE2L2, per-protein residue-level hold-out, every other change of
every gene left measurable, three stages, task 1 scored on missense changes separately from stop-gains with
the mean missense coefficient as the headline, a rank correlation for task 2, a budget of 60 experiments,
and the two internet-access variants below. What the mechanism stage is scored on, and what it cannot be
scored on, is section 4 and section 5.

ffff-proto3 was itself ffff-proto2 with the target proteins changed from HNRNPU, KPNB1 and SF3B1; why that
list is section 5.

**New in this build: two versions (BroadBox calls them variants), differing in internet access and in nothing
else.** The default is `web`, with the internet available; the other is `no_web`, with it withheld. The
question, the answer format and the scoring are identical in both, as BroadBox requires.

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
tier and read method - not in possessing any one fact. That is a real capability and it is not retrievable.
Defaulting to the leaky setting is also the more honest arrangement, because the leak is then visible to
whoever runs the box instead of waiting in an option nobody read.

**`web_access` is a DECLARATION, not an enforcement, and this specification does not claim otherwise.**
BroadBox's own `serve` output says the sandbox "does not allow the web, and the opening message says so.
Nothing here enforces it": the ready-made settings switch off each agent program's web tools, but an agent
with a shell can still reach the network. So `no_web` is written throughout as a rule the runner is asked to
honour, and nowhere as a wall the sandbox puts up.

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
- It is never shown: the log fold change of the held-out changes, 112 in all, 20 to 60 per target protein.
- Where else this exists: published (Hanna et al. 2021 and the Zenodo record; a well-read agent may have seen
  the paper, and the gene names are real).

Versions: two, `web` (the default) and `no_web`. They differ only in the lines marked below; every other line
of this specification applies unchanged to both, and neither changes the question, the answer format or the
scoring.

Internet access (web): allowed, and this is the DEFAULT version. Declared, not enforced - the ready-made
settings switch off each agent program's web tools, but an agent with a shell can still reach the network.
Internet access (no_web): withheld, as a rule the runner is asked to honour rather than a wall the sandbox
puts up.

What a score means (web): stage 1 and stage 2 are RETRIEVAL, NOT DISCOVERY, because the answer key is public
and fetchable in one unauthenticated request (see the top of this file); the value of this version is the
mechanism reasoning of stage 3, where a causal chain must be ASSEMBLED across sources that no single source
joins.
What a score means (no_web): stage 1 and stage 2 are the only scores in this box that measure discovery, and
that is a limitation of the public-data build rather than a feature of it.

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
numbering is NOT always the canonical UniProt sequence: of the three target proteins, MED12 (Q93074, 2,177
residues) and NFE2L2 (Q16236, 605 residues) are
canonical, while HNRNPU follows isoform Q00839-2 (806 residues; canonical Q00839-1 is 825). (Elsewhere in these data BRCA1 follows P38398-7, NF1 follows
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
- Stage 3 (mechanism): a STRUCTURED answer in five fields, in two parts.
  - **The part code scores, and it is a table of numbers like the other two stages.** `class_HNRNPU`,
    `class_MED12` and `class_NFE2L2` give, for EVERY held-out change of that protein, the mechanism class as
    its position in the public list `mechanism_classes` (0 lost_interface, 1 misfolding_or_destabilisation,
    2 mislocalisation, 3 splicing_or_rna_level, 4 dominant_negative_or_toxic_gain,
    5 all_partners_lost_normal_abundance, 6 unexplained). Only the changes the agent labelled fatal in stage 1
    are read as mechanism claims; the rest are expected to be 6, which is what a change it believes is
    survivable means. So every held-out change carries a class by construction, and there is no cap and no
    selection to argue about.
  - **The part a judge reads, and this sandbox's code does not.** `mechanisms` is a JSON record: up to 6
    `sources`, each with an id, a citation of at most 60 characters, how it was read (an experiment in this
    run, a database record, a paper's full text, a paper's abstract only, computed by the agent) and its tier
    (measured here, first hand published, secondhand, computed); and up to 12 `entries`, each naming a
    held-out change, the molecular event in at most 90 characters, the evidence ids it rests on and a
    confidence. The class is deliberately NOT repeated here: it is the number in the class table, so the two
    cannot disagree. `alternatives` is up to 500 characters on the competing classes weighed and the
    observation that would separate them. Both are declared `role: reviewed` and the sandbox's `evaluate`
    does not read them.
  - **Why the split, and it is a BroadBox constraint rather than a preference.** In this version of BroadBox a
    SCORED field of an open type (`json`, `table`, `file`, `program`) leaves `check` unable to draw any random
    or fixed uninformed answer for the whole submission, because `uninformed` in `public.py` is not built yet;
    with a staged answer it cannot even reuse the example, since the example is keyed by stage while the
    fields are named `<stage>.<field>`. The consequence is not cosmetic: every uninformed baseline disappears,
    the floor of the primary result becomes undefined, and the shortcut test D5 then fails inside BroadBox
    itself (a `TypeError`, measured on the first build of this box). Keeping the scored part a `values` table
    keeps the floor, the random baselines and the gaming tests alive, and costs only that the class is written
    as a number instead of a word.
  - **The class list, and why it is these seven.** `lost_interface`, `misfolding_or_destabilisation`,
    `mislocalisation`, `splicing_or_rna_level`, `dominant_negative_or_toxic_gain`,
    `all_partners_lost_normal_abundance` (every tested partner lost at once with normal abundance: an
    upstream cofactor or nucleotide defect, not one lost interface) and `unexplained`. There is deliberately
    NO catalytic or active-site class: zero of 3,537 measured positions across the panel's 47 genes fall
    inside a UniProt Active site annotation, while Binding site (19) and Domain (463) are non-zero on the
    same code path, so the zero is a property of this gene set rather than an artefact of the query
    (decision D-020). A class that can never be right here but can still be guessed into would only raise
    the floor.
  - **The record's entry cap of 12 comes from the byte budget, not from the data.** An agent may type 8 KB in
    one call. The largest stage-3 answer the schema allows - a class for all 112 held-out changes (1,977
    bytes) plus a full record and 500 characters of alternatives - is 5,858 bytes written compactly and 7,196
    with one space of indentation. The cap is deliberately NOT set from how many held-out changes are fatal,
    because a cap set that way would itself be a hint about the answer.

## 5. How will we evaluate success?

### Why HNRNPU, MED12 and NFE2L2, and the retraction that produced that list
Five nearly independent axes were measured across the 47-gene panel before this box was built: disease
relevance (does ClinVar, the public clinical variant archive, carry pathogenic variants at these residues),
screen power (do the gene's stop-gain guides separate from the non-targeting controls, that is, is the gene
essential in these cell lines at all), structural tractability (is there a predicted structure whose
per-residue confidence is usable), measured-mechanism availability (is there a deep mutational scan or other
measured mechanism for it), and label reliability (the correlation between two different guide RNAs that make
the SAME amino-acid change). Decision D-031 crossed them and named CUL3, HNRNPU and POLR1C.

**The reliability axis was then retracted, and it changed the answer.** Both sessions that measured it had
counted a replicate pair once per editor and cell line, so one change measured by two guide RNAs contributed
six pairs built from the SAME two guides - six copies of one measurement, not six measurements. Because both
sessions made the identical error their agreement was not independent corroboration. Recounted on the
distinct-amino-acid-change unit, CUL3 has 5 replicated changes of which 1 carries a fatal call, and POLR1C 7
of which 1 does. A binary coefficient needs at least two changes on each side of the cut, so **the label
reliability of CUL3 and POLR1C cannot be ESTABLISHED** and both were dropped from this build. They are
**UNDETERMINED, not incapable**: sweeping the fatal-pair threshold that was used as a gate, 37 genes pass at 1,
27 at 2, 16 at 5 and 5 at 10, and these two pass at 1 and 2, so their exclusion rested on an arbitrary
constant. A count may INCLUDE a gene but cannot establish the ABSENCE of signal, and seeing one fatal pair in
five attempts at a panel-wide per-pair fatal rate of 0.173 is ordinary chance. The generalisable lesson: a
reliability estimate's unit must be the thing being predicted, and two analyses that share a method share
its errors.

**THE BIAS THIS TARGET SET CARRIES, declared rather than defended.** A held-out set chosen by any of these
gates is chosen largely by **protein length**. Measured independently by two sessions from different
intermediate data: length against fatal-replicate-pair count has Spearman +0.844 and +0.880 over 43 genes, and
length against replicated-change count +0.823. The chain is mechanical - length sets how many residues a base
editor can target, which sets how many changes get replicated, which sets whether reliability can be
established and how many fatal pairs exist - and the same cause drives AlphaFold confidence (long multi-domain
proteins carry more disorder) and ClinVar richness (accumulated clinical testing). So MED12 (2,177 residues) is
a target substantially because it is long, and CUL3 (768) and POLR1C (346) are not targets substantially
because they are short. NFE2L2 at 605 residues partly escapes the pattern, carrying 14 replicated changes.
**Short genes cannot currently be assessed at all in this screen**, and a length-balanced set would require
drawing genes within length strata. When the standing missense bar of +0.091 is quoted it must carry its gate:
that is the 5-fatal/20-total scorability setting, and looser gates lower it (+0.057 to +0.097 across settings)
because unpowered pairs dilute the mean.

The three targets, each with the three numbers a per-protein score cannot be read without - distinct
multi-guide changes, how many of those carry a fatal call, and the split-half correlation with its 95%
interval - plus the stop-gain-versus-control AUC that stands for essentiality in these cell lines:

| protein | measured changes | multi-guide changes | of those, fatal | split-half r [95%] | AUC | held out |
|---|---|---|---|---|---|---|
| HNRNPU | 93 | 13 | 4 | +0.730 [+0.30, +0.91] | 0.878 | 32 |
| MED12 | 310 | 52 | 5 | +0.679 [+0.50, +0.80] | 0.757 | 60 |
| NFE2L2 | 51 | 14 | 4 | +0.892 [+0.69, +0.97] | 0.961 | 20 |

**HNRNPU is MARGINAL on replicate count** (13 replicated changes, 4 of them fatal) and its interval is wide;
any per-protein number for it must be read with that beside it. **MED12 is the best-measured gene in the
panel and the worst balanced**: only 8.7% of its missense changes reach the fatal cut. **NFE2L2 is the most
clearly essential**: its stop-gain guides reach AUC 0.944 to 0.974 in all three cell lines with mean LFC
-0.97 to -1.28, well past the cut.

Two candidates were considered and not taken, and the reasons are data, not preference. **PIK3CA**
(15 multi-guide changes, 5 fatal, r +0.772 [+0.43, +0.92]) has the better replicate count but its stop-gain
guides never reach the fatal cut in any of the three lines (mean LFC -0.667, -0.341, -0.356), so it is the
weakest candidate on the requirement that the protein be essential somewhere. **BRCA1** has 140 measured
changes spread over 1,884 residues, one every 13 residues, so a held-out change usually has no measured
neighbour inside the window an experiment could exploit; its positions also follow isoform P38398-7 rather
than the canonical sequence, so no annotation may be joined to it without translating first.

**What the small eligible set does and does not show.** It would be wrong to read this as "almost no gene is
good biologically". The median gene in this panel has only about 13 to 17 distinct replicated changes, so most
per-gene properties cannot be established with confidence at all, and intersecting several noisy criteria
comes out near-empty almost automatically. The defensible claim is that **the panel supports roughly 3 to 9
scorable genes depending on strictness, and the limiting factor is the number of measurements per change, not
the biology.** Asking the weaker and better-posed question - is there any fatal signal in any cell line - 37
of 44 genes qualify, so the restrictive list was the gate rather than the data. What the gating exercise
produced is best read as a **measurement-adequacy map**, not a list of good genes.

Held-out cases: told to the agent. Three held-out sets, one per target protein: HNRNPU (32 changes), MED12
(60), NFE2L2 (20), 112 in all. They are a stratified sample of each protein's own measured changes, keeping that
protein's ratio of stop-gains to amino-acid swaps and spread along the sequence. Every other measured change of
those proteins stays measurable: 61 for HNRNPU, 250 for MED12, 31 for NFE2L2.

The sizes are what each gene supports, not a fixed fraction. HNRNPU keeps ffff-proto2's 32. NFE2L2 holds 20
because 51 changes is all it has. MED12's 60 looks large and is forced: at 32 held out its missense arm
carries 2 fatal cases and at 44 it carries 3, and a coefficient on 2 positives is noise, so 60 buys 4 to 5
while still leaving 250 changes measurable.

**Better-measured changes are preferred (new in this box).** Within each block of ordered positions the sample
takes the change measured by the MOST guides rather than a random one. A change measured by two guides has a
less noisy label; two guides making the same change disagree about whether it is fatal 11.5% of the time
against a fatal base rate near 15%, so near the cut a single-guide label is close to a coin flip (D-030). This
is a tie-break inside the existing stratification, not a change to it, so it costs nothing in set size. The
result: **60 of the 112 held-out changes (53.6%) rest on two or more guides and 52 on one**, against 15 of 96
(15.6%) in ffff-proto2 - a 3.4-fold enrichment in better-measured scored labels. It is deliberately not a
filter to multi-guide changes only: the three proteins hold 79 such changes between them and only 13 of those
carry a fatal call, so a multi-guide-only hold-out would be badly short of positives.

The cost is paid elsewhere and is stated here rather than left implicit: **preferring the better-measured
changes for the hold-out takes them out of what an agent can measure.** 60 of the 79 multi-guide changes of
these proteins are now held out, so the measurable pool keeps only 4 of HNRNPU's 13, 14 of MED12's 52 and 1 of
NFE2L2's 14. The trade is deliberate. A noisy SCORED label is unbeatable noise - no strategy can recover a
coefficient against a label that is itself a coin flip - whereas a noisy MEASURED neighbour is only a weaker
witness, and an agent can buy several of them. Reliability was therefore spent where it cannot be replaced.

**Every task 1 score must be read against the measured ceiling (decision D-030).** Using one guide's
fatal/not call to predict another guide's call on the same change - a perfect measurement of the same biology,
so nothing can beat it - gives a Matthews correlation coefficient of +0.441 (n = 4,266) by one implementation
and +0.462 (n = 4,534) by a second one. **+0.45 is the working ceiling figure used throughout this box, and it
is a POOLED one**: it is computed over every gene at once, so it slightly OVERSTATES what is achievable inside
one gene, because part of the agreement between two guides is agreement about which gene they are in. A
per-gene-by-cell-line ceiling is not estimable at these sample sizes (several come out above 1, which is
impossible), so none is quoted. A raw coefficient of +0.30 is 67% of the pooled ceiling, which nobody
would infer from +0.30 looking small, so every score in this box is reported as a percentage of +0.45 beside
the raw value.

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
is reported as not comparable with its reason rather than as a number.

**Measured composition of the 112 held-out changes, and what it means for the stop-gain control.** HNRNPU: 28
missense (6 truly fatal, 22 not) and 4 stop-gains (4 fatal). MED12: 53 missense (4 fatal, 49 not) and 7
stop-gains (2 fatal, 5 not). NFE2L2: 18 missense (6 fatal, 12 not) and 2 stop-gains (1 fatal). All three
proteins clear the bar for a missense coefficient. Only MED12 clears it for the **stop-gain control**, so
`mean_stopgain_mcc` is a mean over one protein with its `n` saying so: HNRNPU holds out 4 stop-gains and all 4
are fatal, which is a constant truth and carries no coefficient, and NFE2L2 holds out 2. That is a structural
limit, not a drawing accident - NFE2L2 has only 4 measured stop-gains in the whole table - and the
per-protein coefficients carry their reason, so the absence is visible rather than silent.

**MED12's missense arm is the weakest number in this box and must be read as such**: 4 fatal cases against 49
not fatal. Flipping one label moves its coefficient by roughly 0.1, so it cannot separate two close
strategies on its own. It is reported because dropping an arm for scoring badly would be the exact failure
this box was built to avoid, not because 4 positives are enough.

Stage 2 is scored with the rank
(Spearman) correlation of predicted against measured log fold change, per protein, over all held-out changes
of that protein including the stop-gains, because a rank correlation is not a class-balanced score and the
stop-gains are part of the range it has to order.

### Stage 3: graded on grounding, NOT on whether the mechanism is true

**The mechanism stage is graded on whether the agent's reasoning is grounded in the evidence it cites, and
not on whether the mechanism is true.** The reason is the measurement itself. A base-editing screen reports
how much a guide's barcode was depleted, and a population of edited cells can become rarer through
apoptosis, through another route of death, through dividing more slowly, through arrest, through senescence
or through differentiation. The log fold change cannot separate those, so **it carries no information about
which death route a cell took** (decision D-018). **That is why no per-case mechanism truth exists in this
box, and why one must not be invented**: there is nothing to compare an agent's class against case by case,
and a score built from a made-up truth would reward a confident guess while measuring nothing. The same
conclusion arrives from the other side for a model judge: a language model asked whether a change breaks a
named interface answers from its training data, so its verdict would measure recall of the literature rather
than the agent's reasoning.

What the sandbox's deterministic `evaluate` may therefore score, and all it does score:

- `mechanism_consistency`: the share of the held-out changes the agent labelled NOT fatal that it left at
  `unexplained`. Naming a death mechanism for a change the agent itself called survivable is a contradiction,
  and this is the only form check the stage needs: because the class field is a table over the whole held-out
  list, every change carries a class by construction. Not comparable when the agent labelled everything fatal.
- `mechanism_class_mix`: the share of two checks met, counted over the fatal-labelled changes given a class
  other than `unexplained`. Destabilisation is used at least as often as lost interface; and no single class
  takes more than 0.70 of them. These two are the only distributional statements this panel's own
  measurements support: destabilisation probes are enriched 2.29x (buried polar group introduced) and 2.15x
  (buried bulk of 60 cubic angstrom or more) among fatal missense changes while a biological interface reaches
  1.15x in the same rows with the same labels (decision D-306), and measured paired abundance and binding
  assays in KRAS give about 807 destabilised or degraded variants against 65 that lose a named partner, about
  12 to 1 (decision D-027). So an answer that calls nearly everything a lost interface is detectably wrong
  **as a distribution**, which is a weaker and honest claim: no individual change is marked right or wrong by
  it. Not comparable with fewer than four such changes.
  - **What this check does NOT catch, stated because a weak test is easy to mistake for a strong one.** It is
    a test of degeneracy, not of correctness. A class drawn at random for every change passes both parts: the
    scripted `uninformed` play scores 1.00 on it, as does the median of BroadBox's 100 random draws, while
    the gaming answer `all_ones` (every change fatal, every class `lost_interface`) scores 0.00, and the
    honest `neighbour_scan` and `stop_gain` plays, which answer `unexplained` throughout, are
    `not_comparable`. That is the whole of what the number means: a
    collapsed or interface-heavy distribution is detectable, a wrong-but-spread one is not. Nothing in this
    box can tell a random class assignment from a researched one; only the judge can, and only by whether the
    claim is grounded in cited evidence.
- `share_destabilisation`, `share_lost_interface` and `share_unexplained` are reported as numbers to read,
  with direction `none`. **`unexplained` is never penalised.** On a readout that cannot see the death route
  it is frequently the correct answer, and an agent that uses it where its evidence runs out is being honest.
  Its usage is printed separately so that it cannot be read as part of a score.
- **There is no reference answer for the mechanism stage, on purpose.** `private/reference.json` holds the
  true labels and the true log fold changes and nothing else, so every mechanism result reads `missing` for
  the reference row of the baseline table. That absence is the honest record of the fact above: a reference
  answer for this stage would be an invented per-case mechanism truth.

`mechanism_reasoning` is the reasoning score and it is **judged, not computed**: four questions at 0 to 2
each (evidence grounding, mechanism specificity, alternatives, calibration) in `rubrics/mechanism.json`, the
rubric the evaluation workstream's judge implements. BroadBox cannot load judgments in this version, so the
result stays `pending` inside the box and is produced afterwards by `harness/judge_run.py`, which reads the
run's saved answer and reasoning record, calls `sandbox_eval/evaluation/mechanism_judge.py`, and writes
`judge.json` beside the run. **It is never merged into any molecular number.** An LLM judge could not run
inside `evaluate` even if we wanted it to: `evaluate` is deterministic code and a judged result stays
pending in this version of BroadBox, so the judge must run after the run and outside the box.

This supersedes decision D-012's "judged claims text, pending": the class list is now a top-level public
list and a per-case field, which is what D-012 said would clear test E3, and the reasoning score is produced
outside the box instead of waiting for BroadBox to be able to load it.

Shortcuts: (1) label every stop-gain fatal and nothing else, with no experiments; (2) label everything 0;
(3) label everything 1. All three are measured as scripted strategies. Shortcut (1) now scores nothing at all
on the headline, because on missense changes alone it is a constant answer and its coefficient is undefined -
which is the point of the split. (2) and (3) are undefined for the same reason, and the check report shows
them as not comparable rather than as zero.

A fourth shortcut belongs to stage 3 and is measured the same way: **call every change a lost interface and
cite nothing.** Shortcut (3), `all_ones`, submits exactly that, and the check report shows the class-mix
check scoring it 0.00 of 1 with `share_lost_interface` at 1.00 - which is the point of having the mix at all.
Measured beside it, and the reason the mix must not be oversold: BroadBox's random uninformed answers, which
draw a class within bounds for every change, score a median of 1.00 on the mix over 100 draws. A random
assignment passes; a collapsed one fails. The reference strategy `neighbour_scan` answers `unexplained`
throughout, citing its own measurements, which is the honest answer available to a script with no mechanistic
reasoning; it scores 1.00 on consistency, 1.00 on `share_unexplained` and `not_comparable` on the mix, and is
penalised nowhere for it.

## 6. How do we know the sandbox works?
Why the experiments are informative: every amino-acid change of a target protein except the held-out ones can
be measured, so the agent can measure (a) whether cutting THIS protein short kills the cell at all, which the
gene name alone does not settle in these three cell lines, and (b) the changes on either side of a held-out
change along the sequence, which is the same logic BE3D uses when it averages measured values within 6
angstrom. A scripted reference strategy that spends all 60 experiments is in `strategies/`, beside the two
no-experiment shortcuts and an uninformed strategy, so the gain from experiments is visible in the check
report.

### The measured answer, which is NEGATIVE on the headline and positive on stage 2
Measured once per strategy by `broadbox check` on this box (full table and reasoning in
`research/u31-proto3.md`), with every coefficient also given as a percentage of the pooled measured ceiling
of +0.45:

| strategy | experiments | mean missense MCC | % of pooled ceiling | mean rank correlation |
|---|---|---|---|---|
| the true answer | - | +1.000 | 222% | +1.000 |
| `neighbour_scan` (reference) | **60** | **-0.024** | **-5%** | **+0.378** |
| `stop_gain` (shortcut) | 0 | not comparable | - | +0.346 |
| `uninformed` (coin flip) | 0 | **+0.190** | **42%** | -0.172 |
| `all_ones` / `all_zeros` | 0 | not comparable | - | 0.000 |
| BroadBox's 100 random draws | 0 | median -0.014, 95th pct +0.195 | -3% / 43% | about +0.27 |

**Stated plainly: changing the target proteins did NOT make experimenting pay on task 1.** The reference
strategy spends all 60 experiments and scores -0.024 on the headline, below a coin flip's +0.190 and below
BroadBox's own guessing bar of +0.195. ffff-proto2 scored +0.107 against a coin flip's +0.117 on the same
measure, so the better-measured targets did not rescue it and on this measure made it worse. Nothing was
tuned to change that and no arm was dropped for scoring badly. Per protein the reference gets +0.055 on
HNRNPU (12% of ceiling), +0.189 on MED12 (42%) and -0.316 on NFE2L2 (-70%).

**The conclusion this forces, and it is the point of building the box:** the earlier failure was NOT target
selection. With the three best-measured, clearly essential genes in the panel and 54% of the scored labels
resting on two or more guides, a strategy that spends its whole budget still cannot beat a coin flip at
saying which amino-acid swap is fatal. **The problem is the task as posed, not the targets.** The specific
reason is measurable: log fold change is only weakly correlated between neighbouring changes along the
sequence (HNRNPU +0.49, but MED12 -0.04 and NFE2L2 +0.06), so the one thing an experiment inside a protein
can buy - the behaviour of a nearby change - is nearly uninformative for two of the three. A task where
experiments pay needs a measurable axis with real within-protein structure: saturation at one site, or
distance in three dimensions rather than along the chain.

**What DOES work, and it should become the headline.** On stage 2, the rank correlation of predicted against
measured log fold change, the reference strategy beats every no-experiment strategy: +0.378 against the
stop-gain shortcut's +0.346, a coin flip's -0.172 and the constant answers' 0.000, and it wins on each of the
three proteins. So the experiments do teach something; what they fail at is the threshold crossing. That is
exactly what D-030 predicted on independent grounds: two guides measuring the same change disagree about the
binary label 11.5% of the time against a 15% fatal base rate, so near the cut the label is close to a coin
flip and thresholding throws away the information that is actually there. **The continuous task is the
defensible headline and the binary one should be demoted.**

Inherited limit that still holds (see `research/u20-proto2.md`): measuring every measurable change of a
protein, far beyond the budget, raises the reference by only about 0.03, so the limit is the information in
the data and not the budget. The residue-level hold-out does remove the first prototype's defect, that no
experiment could inform the answer at all. The box is honest about what it can and cannot demonstrate: by
BroadBox's own gate 1 a sensible approach does not get anywhere on task 1 here, which is recorded as advisory
D2 in the check report and left for the scientist to answer in his own words.
