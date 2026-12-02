# T3-Q1-MOTIF-SIDECAR: the source behind `motif_class` and `propensity_computed`

The deliverable's schema requires the motif source and its read method in a sidecar. This is it. The
short version: **the primary literature gives an ordinal statement, never a rate ratio, and the only
level it discriminates has zero members in our data.**

---

## What `motif_class` encodes, and the exact words it rests on

### Primary source 1 — the BE3 paper

Komor AC, Kim YB, Packer MS, Zuris JA, Liu DR. "Programmable editing of a target base in genomic DNA
without double-stranded DNA cleavage." *Nature* 2016;533(7603):420-424.
[doi:10.1038/nature17946](https://doi.org/10.1038/nature17946). PMID 27096365, PMC4873371.

**Read method: PART.** The PubMed Central JATS XML record was downloaded and parsed by script on
2026-12-02; the Results section and the Figure 2 legend were read in full. The Supplementary
Information was **NOT-OPENED**. Quoted verbatim, with the section named, as the house rule allows for
a PART read:

> **Results.** "Editing efficiency was independent of sequence context unless the base immediately 5'
> of the target C was a G, in which case editing efficiency was substantially lower (Fig. 2a)."

> **Results.** "Next we assessed BE1 activity in vitro on all four NC motifs at positions 1 through 8
> within the protospacer (Fig. 2b). BE1 activity followed the order T C >= C C >= A C > G C, with
> maximum editing efficiency achieved when the target C is at or near position 7 (See Supplementary
> Information)."

> **Results**, on APOBEC1 itself. "Although the preferred sequence context for APOBEC1 substrates is
> TC or CC,14 we anticipated that the increased effective molarity of the tethered deaminase and its
> ssDNA substrate upon dCas9 binding might relax this preference."

> **Figure 2 legend.** "a, Effect of changing the sequence surrounding the target C on editing
> efficiency in vitro. The deamination yield of 80% of targeted strands (40% of total sequencing reads
> from both strands) for C 7 in the protospacer sequence 5'-TTATTT C GTGGATTTATTTA-3' was defined as
> 1.0, and the relative deamination efficiencies of substrates containing all possible single-base
> mutations at positions 1-6 and 8-13 are shown. b, Positional effect of each NC motif on editing
> efficiency in vitro."

### Primary source 2 — the BE4 paper

Komor AC, Zhao KT, Packer MS, Gaudelli NM, Waterbury AL, Koblan LW, Kim YB, Badran AH, Liu DR.
"Improved base excision repair inhibition and bacteriophage Mu Gam protein yields C:G-to-T:A base
editors with higher efficiency and product purity." *Science Advances* 2017;3(8):eaao4774.
[doi:10.1126/sciadv.aao4774](https://doi.org/10.1126/sciadv.aao4774). PMC5726555.

**Read method: PART** (PMC JATS XML, Results, parsed by script 2026-12-02; the supplementary materials
were NOT-OPENED). The one sentence on the 5' base, verbatim:

> **Results.** "We previously reported that base editing efficiency by BE3 can be lower for some (but
> not all) target C's that are immediately downstream of a G (6), consistent with the known sequence
> preference of APOBEC1 (Fig. 2B and fig. S2, A and B) (21)."

Note what is and is not here. The BE4 paper **adds no number**; it cites Komor 2016 (its reference 6)
and Saraconi et al., *Genome Biology* 2014 (its reference 21) for APOBEC1's own preference. And it adds
the qualifier **"for some (but not all)"**, which is the primary record's own estimate of how reliably
the rule applies.

---

## The honest answer to the question that was asked

The question was whether the record states rat APOBEC1's preference for the nucleotide 5' of the target
cytosine **in the form we need — a rate ratio, not a figure caption.**

**It does not.** Three separate shortfalls, each of which matters:

1. **No rate ratio appears in the text of either paper.** "Substantially lower" is the entire
   quantitative claim about the 5'-G case. The per-base numbers exist only as plotted values in Komor
   2016 Figure 2a and 2b, and the text does not state them. Per the house rule, no number was inferred
   from a figure caption, so none is reported.
2. **The quantified measurements are for BE1, not BE3 or BE4.** BE1 is rat APOBEC1 fused to a fully
   catalytically dead Cas9, with no uracil-glycosylase inhibitor and no nickase. The context experiment
   was run **in vitro on a synthetic 60-base-pair DNA substrate**, with one fixed cytosine at
   protospacer position 7. Our screens used **BE3.9max** and **BE4max** (Addgene plasmids 158581 and
   158582 from this very paper's deposit) in five human cell lines. Komor 2016's own next paragraph
   measures a "5- to 36-fold decrease" going from the test tube into cells, so the in-vitro ordering is
   not a cell-line rate.
3. **APOBEC1's intrinsic preference is SECONDHAND in both papers.** Komor 2016 states it with a
   citation to earlier work; Komor 2017 cites Komor 2016 and Saraconi 2014. Neither measures isolated
   rat APOBEC1's dinucleotide preference itself. Two papers agreeing here is **one estimate**, because
   the second's statement is a citation of the first.

**Where a real rate ratio would come from, if one were ever needed.** Not from Komor at all, but from
the BE-Hive work of Koblan, Arbab, Shen and Liu, which reports dinucleotide-context dependencies for
rat-APOBEC1-BE4 across roughly 14,000 target sequences — the right design, the right editor, and
quantitative. **I did not open it (NOT-OPENED)**, because by the time the question arose our data had
been shown to have no motif variance to calibrate against, so the number would have had nothing to
multiply. A future worker handling a *different* library, one not pre-filtered on the motif, should
start there.

---

## The scale actually used, and the warning that must travel with it

```
motif_class:  T -> favourable    C -> favourable    A -> neutral    G -> disfavoured
propensity_computed:  favourable 1.0    neutral 0.5    disfavoured 0.0
```

This is an **ordinal encoding of an ordinal statement**, not a rate, and it is marked `computed`
everywhere it appears. It leans on exactly one break — G below the other three — because that is the
only break Komor 2016 asserts with a strict ">" and the only one its prose singles out. The T >= C >= A
ordering is written with "greater than or equal", and the companion sentence says efficiency was
*independent* of context except for G, so the encoding treats T and C as one level and does not try to
separate them.

### Why `propensity_computed` must NOT be used as a feature

Two independent reasons, either of which is sufficient.

**First: the level it discriminates has zero members.** Over 3,655 distinct changes with a resolved 5'
base, the counts are T 1,381, C 1,176, A 1,098, **G 0** — against an opportunity of 7,909 of 30,056
positions (26.31%) in the same coding sequences. Expected under motif-blind sampling: 961.8. Observed:
0. log10 P(exactly zero) = **-484.7**. Full calculation and its stated limitations in
`data/T3-Q1-motif-opportunity.json`.

**Second: the variance that remains is a contrast the source calls null.** What is left in the column is
favourable (T or C, 12,838 rows) against neutral (A, 5,486 rows) — and Komor 2016's sentence is that
editing efficiency "was independent of sequence context unless the base immediately 5' of the target C
was a G". So the only discrimination the column can still make is one the primary record explicitly
says does not exist. Any model that gains from it is fitting something else — most likely the codon and
amino-acid composition that a given 5' base implies, which is a confound, not chemistry.

The column ships anyway, for one reason: so that a later agent can *see* that it is constant in the
useful direction, rather than rebuilding it and rediscovering the same zero.
