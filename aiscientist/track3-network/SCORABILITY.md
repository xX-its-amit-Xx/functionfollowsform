# SCORABILITY: which rows did the instrument actually measure?

Track 3, Queen 1 (Q1). Built 2026-12-02. Deliverable: `aiscientist/track3-network/data/scorability.csv`,
21,000 rows, one per (gene, position, reference amino acid, substituted amino acid, cell line) over
47 genes and 5 cell lines.

Companion files, all under `aiscientist/track1-firstprinciples/`:
`T3-Q1-PROVENANCE.md` (every column's source and read method), `T3-Q1-MOTIF-SIDECAR.md` (the motif
source, read verbatim), `T3-Q1-SPEC.md` (what a worker implements), `data/T3-Q1-*.json`,
`scripts/T3-Q1-*.py`.

---

## Words used here, spelled out at first use

A document is read alone, so nothing is assumed from an earlier report.

- **Base editor.** A protein machine that changes one DNA letter into another without cutting the
  double helix. Ours is a **cytosine base editor (CBE)**: a disabled Cas9 protein (it still finds and
  grips a chosen 20-letter stretch of DNA, but its cutting jaw is broken) fused to **rat APOBEC1**, an
  enzyme that strips the amine group (-NH2) off carbon 4 of a cytosine ring. The stripped base is
  uracil, which the cell's copying machinery reads as thymine. So a C-G rung of the DNA ladder becomes
  a T-A rung. Addgene's records for this paper name the two editors used: **BE3.9max** (plasmid 158581)
  and **BE4max** (plasmid 158582). Both use rat APOBEC1.
- **Guide RNA (sgRNA, single guide RNA).** A short RNA that pairs with one DNA strand and so tells the
  editor where to sit. Where it pairs, the other strand is pushed out as a single-stranded bubble, and
  only cytosines inside that bubble are reachable by the deaminase.
- **Log fold change (LFC).** How much the population of cells carrying one guide shrank or grew across
  the screen, on a doubling scale. Minus one is roughly half as many cells as the controls.
- **Bystander edit.** A second cytosine in the same bubble that the enzyme also converts. One guide
  then makes more than one change, and the shrinkage cannot be blamed on one of them.
- **Matthews correlation coefficient (MCC).** A score for a yes/no prediction that uses all four cells
  of the confusion matrix, so it sits near zero for any constant answer. Plain accuracy does not:
  calling nothing fatal scores about 0.80 on this panel, which is why this project never quotes
  accuracy.
- **Spearman correlation (rho).** Correlation computed on ranks rather than raw values, so it measures
  whether two quantities rise together without assuming a straight line.
- **5' and 3'.** The two ends of a DNA strand, named after which carbon of the sugar ring carries the
  free chemical group. "The base 5' of the target cytosine" means the base immediately before it, in
  the direction the strand is conventionally read.
- **Coding sequence (CDS).** The exons of a gene spliced together, with the untranslated ends removed:
  the letters that are actually read three at a time to specify amino acids.
- **Wilson interval.** A confidence interval for a proportion that behaves correctly when the count is
  near zero or near the denominator, unlike the textbook normal interval.

---

## The one-line answer

**Of the 7,101 missense rows in the 44 non-test-box genes that currently carry a scorable
fatal-or-tolerated label, 1,893 (26.7%) are rows no guide ever isolated**: every guide annotated for
that change also changed a second amino acid, or also hit an untranslated region or a splice site. The
shrinkage of those rows is a fact about a *pair* of lesions, not about the substitution the row is
named after. That is the score-mover, and it is a measurement correction, never a discovery.

**The second half of the question — editing propensity from the deaminase's sequence preference — is
dead, and not for the reason the kill criterion anticipated.** It is dead because the screen's own
annotation contains **zero** cytosines with a guanine immediately 5' of them, where a motif-blind
sample of the same coding sequences would have contained about 962 of 3,655 (log10 P = -484.7). The
filter was applied before we ever saw the data. See "The motif is not weak, it is absent" below.

---

## What each verdict means, and what it does not

The file carries two verdict columns. `verdict_attributability` is two-valued and is the one that
ships. `verdict` is the three-valued column the question asked for; **its third value is empty**, for
the reason just given, and the two columns are therefore identical in this build. Both are kept so
that nobody later mistakes an empty category for an untested one.

### `measured` — 15,366 rows of 21,000 (73.2%)

**Means:** at least one guide in the library is annotated to make this amino-acid change *and nothing
else* — no second amino-acid change, no untranslated-region edit, no splice-site edit. So there exists
at least one measurement whose shrinkage, if the edit happened, is attributable to this change alone.

**Does NOT mean:**
- **It does not mean the edit happened.** `n_edits` in the source table counts *predicted* edits, from
  the design pipeline, not observed ones. D-045 measured the editing-failure rate at roughly a third
  from anchor changes whose answer was already known. Nothing in this file disambiguates a near-zero
  LFC; that still needs an editing-efficiency or allele-frequency readout, which this screen does not
  contain.
- **It does not mean the measurement is precise.** A `measured` row may rest on a single guide. Guide
  count is deliberately *not* an input to the verdict, which is the whole point, so it is also not
  improved by it. `n_guides` is carried as a separate column so a worker can combine them, and must
  report them separately if it does.
- **It does not mean the annotation is right.** 494 of the 3,714 distinct (gene, position, reference,
  substituted) changes have **no single-base cytosine-editor route at all** from the matched coding
  sequence — for example glycine to lysine (GGA to AAA) and proline to phenylalanine (CCT to TTT) need
  two cytosines converted on the same strand. Komor 2016 states the editor is processive within its
  window, so two changes at once is expected chemistry, not an annotation error; but it does mean those
  rows rest on an assumption about joint editing that we have not verified.

### `unattributable` — 5,634 rows of 21,000 (26.8%)

**Means:** every guide annotated for this change also makes something else — a second amino-acid
change (5,609 rows) or an untranslated-region or splice-site edit (25 rows). No measurement in the
screen isolates it.

**Does NOT mean the change is harmless or that the row is noise.** The opposite: the fatal rate among
`unattributable` rows is **19.29%** against **11.54%** among `measured` rows, a ratio of **1.672**
(missense, 44 non-test-box genes, label by the public three-valued rule). The mechanism is
straightforward and should be stated rather than hidden: a guide that changes two amino acids has two
chances to break the protein, so its barcode disappears more often. **Excluding these rows is therefore
not label-neutral** — it removes a subset enriched for fatal. Any worker that drops them must report
the fatal base rate before and after, and must recompute the fixed-budget MCC on the reduced set rather
than inheriting the old budget. This is the single most likely way to turn this correction into a
silent inflation of the score.

The 25 untranslated-region and splice-site cases are worth naming individually because they are small
and severe: 7 distinct guides, among them **SF3B1 P1090S** (whose guide also edits `EXON23:-3`, a
splice acceptor region), **BAX W158\*** (`EXON5:+1`), **BCL2L1 W188\*** (`EXON2:+1`), **RNH1 W319\***
(`EXON8:+1`) and **RNH1 W262\*** (`EXON7:+1`). A splice lesion removes or retains a whole exon, which
is a far larger event than one substitution, so these rows are the least attributable in the table.
They were found by reading the 48 tokens that would not parse as amino-acid edits, not by dropping them.

### `unmeasured` — 0 rows

**Means:** nothing, in this build. The category was defined as "the chemistry says this edit probably
did not happen", operationalised as a guanine immediately 5' of the target cytosine, the one contrast
the primary literature asserts. **No row in the panel qualifies.** Reporting it as a category with zero
members, rather than deleting it, is deliberate: a reader must be able to tell "we tested this and found
none" from "we never looked".

---

## The motif is not weak, it is absent

This is the finding that matters most from Q1's second half, and it reverses the question.

**What the primary literature says, read PART and quoted verbatim.** Komor AC, Kim YB, Packer MS,
Zuris JA, Liu DR, *Nature* 2016;533:420-424,
[doi:10.1038/nature17946](https://doi.org/10.1038/nature17946), read PART from the PubMed Central
record PMC4873371 (JATS XML, Results section and Figure 2 legend, parsed by script 2026-12-02):

> "Editing efficiency was independent of sequence context unless the base immediately 5' of the target
> C was a G, in which case editing efficiency was substantially lower (Fig. 2a)."

> "BE1 activity followed the order T C >= C C >= A C > G C, with maximum editing efficiency achieved
> when the target C is at or near position 7"

**No rate ratio is given in the text.** "Substantially lower" is the whole quantitative claim; the
per-base numbers exist only in Figure 2a and 2b, whose values the text does not state. Two further
honest qualifiers that travel with that quote: those measurements are for **BE1** (rat APOBEC1 fused to
a fully disabled Cas9, with no uracil-glycosylase inhibitor) acting **in a test tube on a synthetic
60-base-pair substrate**, not BE3 or BE4 in human cells; and the paper's statement about APOBEC1's own
preference ("Although the preferred sequence context for APOBEC1 substrates is TC or CC") is a citation
to earlier work, so within this paper it is SECONDHAND.

Komor AC, Zhao KT, Packer MS, Gaudelli NM, Waterbury AL, Koblan LW, Kim YB, Badran AH, Liu DR,
*Science Advances* 2017;3:eaao4774, [doi:10.1126/sciadv.aao4774](https://doi.org/10.1126/sciadv.aao4774),
read PART from PMC5726555 (Results, parsed by script 2026-12-02), is the BE4 paper and gives **no rate
ratio either**. Its one relevant sentence adds a qualifier that cuts against a clean rule:

> "We previously reported that base editing efficiency by BE3 can be lower for some (but not all)
> target C's that are immediately downstream of a G (6), consistent with the known sequence preference
> of APOBEC1 (Fig. 2B and fig. S2, A and B) (21)."

"Some (but not all)" is the primary record's own estimate of how reliable the rule is.

**What our own data show.** The 5' base was derived for every annotated edit from the coding sequence
alone (no guide needed), by the method in `T3-Q1-PROVENANCE.md`. Over 3,655 distinct
(gene, position, reference, substituted) changes with a resolved 5' base:

| base 5' of the target cytosine | observed in the screen | opportunity in the same coding sequences |
|---|---|---|
| T (5'-TC-3', favourable) | 1,381 | 8,161 (27.15%) |
| C (5'-CC-3', favourable) | 1,176 | 7,650 (25.45%) |
| A (5'-AC-3', neutral) | 1,098 | 6,336 (21.08%) |
| **G (5'-GC-3', disfavoured)** | **0** | **7,909 (26.31%)** |

"Opportunity" is the measure, and it is stated because the zero is the whole point: every position in
the 47 screen-matched coding sequences where a single cytosine-to-thymine change on the coding strand,
or a single guanine-to-adenine change on the coding strand (which is a cytosine-to-thymine change on
the template strand), alters the amino acid; 30,056 positions in all.

Expected count of 5'-G rows under motif-blind sampling: **961.8 of 3,655. Observed: 0.**
log10 P(exactly zero) = **-484.7**. Restricted to the single commonest clean class, glutamine to stop:
opportunity 1,584 positions of which 484 (30.56%) carry a 5'-G; observed 259 annotated positions, of
which 5'-G = 0; expected 79.1; P(zero) = 9.6 x 10^-42.

**What this is, and what it is not.** The *effect* is measured by me and is not in doubt. The *cause* is
my inference and is labelled as such: the most economical explanation is that the design or annotation
pipeline behind this library (Broad Institute Genetic Perturbation Platform; the paper's own supplementary
Table S1 is the per-guide table its authors' analysis code reads) **does not annotate a cytosine as an
edit when a guanine sits immediately 5' of it**, precisely because APOBEC1 edits those poorly. I could
not confirm that rule in any open record: the CRISPick design tool's public page shows only a terms gate
(NOT-OPENED beyond that), and no search found documentation of the rule. So: the absence is established;
the attribution to a designer rule is a hypothesis.

**Three consequences the project should carry forward.**
1. **The propensity half of Q1 cannot be built from this screen**, and the kill criterion fires. Not
   "the motif shows no effect at low power" — there is no contrast to have power over. The prespecified
   stop-gain positive control is recorded as **UNRUNNABLE**, with the zero denominator named, because a
   comparison of favourable against disfavoured rows has no disfavoured group at any sample size.
2. **The remaining motif variance is a distinction the primary literature says does not matter.** What
   is left is T and C (favourable, 12,838 rows) against A (neutral, 5,486 rows) — and Komor 2016's
   sentence is that efficiency was *independent* of context except for G. So `propensity_computed` in
   this file is an ordinal encoding of a contrast the source explicitly calls null. It ships as a
   column, labelled computed, and **must not be used as a feature**.
3. **This narrows what D-045's editing failures can be.** Roughly a third of annotated edits appear not
   to happen, and it is now measured that 5'-G context is not among the causes, because no 5'-G row is
   in the data. The remaining candidates are position inside the editing window relative to the
   protospacer adjacent motif, guide expression and delivery, and local chromatin — and the first of
   those needs the guide sequence, which is the next item.

---

## The guide sequences: seven routes tried, none open

Q1's first job was to fetch the Hanna 2021 library's guide sequences, which would make window position
computable and would overturn the king's finding F1. **They were not obtainable.** The routes tried, each
with its read method, so that the next agent does not repeat them:

| route | result | read method |
|---|---|---|
| PubMed record, PMID 33606977 | abstract and metadata only; pagination `1064-1080.e20` shows ~20 pages of supplemental material exist | ABSTRACT |
| PubMed Central | **not in PMC**; identifier conversion returns no PMCID for 33606977 | FULL (the conversion record) |
| Europe PMC core record | `isOpenAccess: "N"`, `inPMC: "N"`, `inEPMC: "N"`, `hasSuppl: "N"`, one full-text URL with `availability: "Subscription required"` | FULL (the JSON record) |
| cell.com full text | HTTP 403 Forbidden — a bot wall. Stopped there; not evaded | NOT-OPENED |
| Addgene, article page for PMID 33606977 | 5 plasmids (pMT_025, pLX_313-EGFP, pRDA_256 = BE3.9max, pRDA_078 = BE4max, pRDA_085), **no pooled sgRNA library** | FULL (the page) |
| Broad Institute GPP portal, pooled-library directory and CRISPick | "Directory not specified"; CRISPick shows only a terms gate | NOT-OPENED beyond the gate |
| `github.com/ruth-hanna/base-editor-screen-analysis` (first author's own analysis repository) | full file tree read; **no guide-sequence file**. Its code reads `Table_S1_filtered_BE3_v1.csv`, so Table S1 is the per-guide table, and the columns the code touches are `Gene symbol`, `Mutation bin` and LFC z-scores | FULL (the git tree and two notebooks) |
| Zenodo BE3D deposit, `4_HannaClinVarGenes2021.zip`, the copy this project holds | 6 columns: `ID, Gene, Mutation_list, Mutation_type, Mutation_Category, sgRNA_score`. No sequence column | FULL (the README and the file headers) |

**The honest statement of the negative, with its measure.** Europe PMC's `hasSuppl: "N"` is **Europe PMC's
indexing of a subscription record, not evidence that the paper has no supplementary tables** — the
pagination `.e20` says it does. So the correct form is: *the supplementary tables were not opened, and
whether they contain guide sequences is unknown.* A source behind a paywall is silent, not empty. What
*is* established is narrower and still useful: **no open route reachable from here publishes them**, and
**the per-guide table the authors' own code reads is referred to by annotation columns only**.

One route not tried, and the right next step for whoever has access: the Sequence Read Archive
deposits cited by secondary sources (PRJNA638656 in the authors' repository README, PRJNA746395 in a
review) contain the raw reads, from which the guide sequences present in the library could in principle
be recovered. That is a data-processing project, not a fetch, and it is not Q1's.

A separate note, since a future worker will want a *quantitative* motif source if one is ever needed:
the place to look is not Komor at all but the BE-Hive work of Koblan, Arbab, Shen and Liu, which reports
dinucleotide-context dependencies for rat-APOBEC1-BE4 across roughly 14,000 target sequences. I did not
open it (NOT-OPENED) because our data has no motif variance to calibrate against, so it would have been
a number with nothing to multiply.

---

## The prespecified tests, every one reported

Decisions were taken on the **44 genes that are not proto5 targets**. BRCA1, HNRNPU and MED12 are
reported separately and used for nothing, because proto5 is the test box (`HIERARCHY.md`). Nothing in
this build has a tunable parameter, and proto5's `private/` was never opened.

### (a) The leakage test — decides whether the mask ships

**(a1) Spearman of `propensity_computed` with `n_guides`: rho = -0.0094**, n = 14,162 missense rows
over the 44 decision genes (proto5 targets, reported only: rho = -0.0435, n = 2,416). The propensity is
not guide count. It is also, as said above, not useful.

**(a2) MCC of the mask used alone as a fatal/tolerated classifier, missense-only, per gene.**
Mask = `verdict == unattributable`, scored as a prediction of fatal.

| set | mean MCC over genes | range | genes with a defined MCC |
|---|---|---|---|
| the mask, 44 decision genes | **+0.1091** | -0.50 to +0.7341 | 41 of 44 (3 undefined) |
| **comparator: "fatal if and only if one guide" (D-051)** | **+0.7839** | +0.4564 to +1.0 | 42 |
| the mask, proto5 targets (not used) | +0.2218 | +0.1123 to +0.3643 | 3 |

**Verdict: the mask ships, and here is the full reason, including the part that is uncomfortable.**

It ships because it is demonstrably *not* guide count in disguise, which is what the test was for:
- Spearman(mask, `n_guides`) = **-0.0943** — near zero and, if anything, the wrong sign (a change with
  more guides is slightly *less* likely to have all of them carry bystanders).
- Spearman(mask, `n_edits_max`) = **+0.6145** — the mask is driven by the bystander count, which is
  what it is made of.
- Its MCC of +0.1091 is a seventh of the guide-count rule's +0.7839 on the same rows and the same
  labels.

It does not ship clean, and the prespecified criterion said "materially above zero". +0.1091 is above
zero, and the cause is fully identified rather than waved away: the fatal rate among `unattributable`
rows is 1.672 times that among `measured` rows (19.29% against 11.54%), because two amino-acid changes
are two chances to kill. **That is a real property of the instrument, not a leak of the label.** The
consequence is a reporting obligation, not a rebuild: see the warning under `unattributable` above, and
failure mode F3 in `T3-Q1-SPEC.md`. A worker that drops these rows and keeps the old fatal budget will
raise its MCC for no reason at all.

Three genes have an undefined MCC on the decision set and one gene reaches -0.50; those are small
denominators, and per D-021 undefined is reported as undefined, never as zero. Per-gene counts are in
`data/T3-Q1-prespecified-tests.json`.

### (b) The internal positive control — **UNRUNNABLE**, and why that is the result

The test was to compare the fatal fraction of favourable-motif stop-gain rows against
disfavoured-motif ones, in genes whose stop-gains deplete at all. **The disfavoured group has n = 0 in
the whole panel.** With a zero denominator there is no power at any sample size, so this is not a null
result — it is an absent contrast, and it is recorded as `TEST_STATUS: UNRUNNABLE` in the JSON rather
than as a passed or failed test.

What can be reported instead, over the 1,508 stop-gain rows in the depleting gene x cell-line pairs,
is the one contrast that does exist — and it runs *against* the motif hypothesis, which is worth saying
out loud:

| motif class | fatal / n | fatal fraction | Wilson 95% interval |
|---|---|---|---|
| favourable (5'-TC or 5'-CC) | 341 / 999 | 0.3413 | 0.3126 to 0.3713 |
| neutral (5'-AC) | 154 / 379 | 0.4063 | 0.3581 to 0.4565 |
| ambiguous (two candidate bases of different class) | 37 / 130 | 0.2846 | 0.2141 to 0.3675 |
| **disfavoured (5'-GC)** | **— / 0** | **undefined** | **undefined** |

The favourable group's fatal fraction is *lower* than the neutral group's, and the intervals barely
overlap. Komor 2016's sentence predicts no difference between these two ("independent of sequence
context unless ... a G"), so the most likely explanation is a confound rather than chemistry.
**Before this is read as anything at all, here is what else differs between those two groups**, as the
house rule requires: variant type is held fixed (stop-gains only), but gene is not, cell line is not,
guide count is not, and above all the **amino-acid identity is not** — a 5'-AC context at a stop-gain
means a different codon mix (the reference residue must be one whose codon can be reached that way)
and therefore a different set of positions in different proteins. This contrast is not interpretable
as a motif effect and is reported only so that nobody later finds it and thinks it was hidden.

### (c) The matched background — used everywhere, never a panel-wide mean

Every enrichment in this deliverable is computed against the silent-guide null **for the same gene and
the same cell line**. The null comes from the 10,716 silent guide rows: per (gene, cell line), the mean
LFC, its standard deviation, and the fraction crossing the fatal cut. 230 gene x cell-line pairs.
All four numbers are carried on every row of `scorability.csv` (`silent_null_mean`, `silent_null_sd`,
`silent_null_frac_below_cut`, `silent_null_n`), so a downstream user cannot accidentally reach for a
panel average.

**The limitation that must travel with the null, and it is severe: 43 of the 230 gene x cell-line pairs
have a silent-guide fraction below the cut of exactly zero**, which makes a ratio-style enrichment
undefined for them. Those are small denominators — the median silent-guide count per pair is in the
tens, not hundreds (ARNT has 30 per line, BAK1 18). So for nearly one pair in five, the matched
background is too thin to divide by, and the worker must use a difference with an interval rather than
a ratio. `enrichment_undefined_because_null_is_zero` flags them in the JSON.

**What the silent-guide null does not cover.** A silent change should not kill a cell, so where a silent
guide depletes, the cause is a bystander edit, a splice effect, or guide toxicity. The null therefore
absorbs all three and cannot separate them; it is a floor for "how much depletion does a guide of this
library in this cell line produce without changing a protein", which is exactly the right floor, and is
not an estimate of any one of those three mechanisms.

### Resolution of the 3,331 rows with `n_edits == 0` and a mutation category

Not an anomaly, and not dropped. Cross-tabulating `n_edits` against `category` over all 230,156 rows
resolves them exactly and completely:

| category | n_edits = 0 | = 1 | = 2 | = 3 |
|---|---|---|---|---|
| Intron | **2,196** | 0 | 0 | 0 |
| Splice Site | **888** | 0 | 0 | 0 |
| UTR | **247** | 0 | 0 | 0 |
| Missense | 0 | 15,093 | 8,515 | 462 |
| Nonsense | 0 | 1,494 | 1,303 | 114 |
| Silent | 0 | 9,463 | 1,217 | 36 |

2,196 + 888 + 247 = **3,331**, every one with an empty `mutation_list`. These are the three categories
that carry no amino-acid edit by definition: an intron, a splice site and an untranslated region are
outside the codon series. There is no missing data here. They are excluded from `scorability.csv`
because the file's unit is an amino-acid change and they have none — which also means
**`scorability.csv` is silent about 3,331 guide rows that the screen did measure**, and a splice-site
guide is one of the most informative rows in the table. That is a gap in this deliverable, not in the
data.

A second anomaly, found by reading the 48 tokens that would not parse rather than discarding them:
`mutation_list` is **not** always a list of amino-acid edits. Seven distinct guides carry tokens like
`UTR` or `EXON23:-3` alongside an amino-acid change. A naive parser that tests "first letter differs
from last letter" reads `UTR` as a U-to-R substitution; that mistake would have created 12 phantom
"Silent category with an amino-acid change" anomalies. With the tokens handled properly, **the number
of silent-labelled guides that actually carry an amino-acid change is zero.** The earlier count was an
artefact of the parser, and is retracted here before it was ever published.

---

## What this file cannot say

See `T3-Q1-SPEC.md` for the implementation spec and its failure modes, and the "cannot say" section at
the end of this queen's report. The four that matter most:

1. **It cannot say an edit occurred.** Every verdict is about *attributability*, never *occurrence*.
   D-045's one-sidedness is untouched by this work. A `measured` row with LFC near zero is exactly as
   ambiguous as it was before.
2. **`unmeasured` is empty, so the three-valued verdict the question asked for does not exist here.**
   The file ships a two-valued verdict with an empty third category, and the clean fix D-051 asked for
   — an `undetermined` defined independently of guide count — is only **half** delivered: independent of
   guide count, yes (rho -0.0943); but it indexes bystander burden, not editing occurrence, and those
   are different things.
3. **It cannot support a claim that the 5'-G motif does not affect editing.** It supports the much
   narrower claim that this screen's annotation contains no 5'-G rows, so the question is unanswerable
   here. The chemistry may be strong; we have no contrast.
4. **Dropping `unattributable` rows changes the fatal base rate, and the whole correction is worthless
   if that is not re-reported.** 19.29% against 11.54% is not a rounding difference.
