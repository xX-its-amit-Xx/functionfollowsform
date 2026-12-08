# P1/P2 - Does the kill call differ BETWEEN the five cell lines? (2026-12-08, tick 442)

**The question, as relayed** (Amit via master-session-maker-ae, ordered before any swarm):
*"for how many of the 3,545 verified changes does the kill call differ BETWEEN the five lines
beyond replicate noise? Report the number with the measure, and what that measure cannot
represent, per the negative-claims rule."*

It decides whether the mechanism phase is testable in this dataset at all.

**Read method: OWN-COMPUTATION** over `features/residue_features.csv` (21,900 rows), by
`analysis/P1-between-line-disagreement.py` and `analysis/P2-line-selective-genes.py`, both
written and run this tick. No box `private/` file opened; no held-out label touched. One
literature fact, ABSTRACT-only, cited in section 6.

---

## 0. First, a correction to the question's own denominator

**3,545 is not the number of changes.** It is the number of distinct
(gene, position, reference-amino-acid) **positions** whose numbering D-300 verified
(3,545 of 3,545, zero mismatches; 7 further pairs skipped for non-standard reference
residues). The screen measures **3,650 distinct changes** at 3,544 be3 positions - more
changes than positions, because some positions carry more than one alternative residue.

So the denominators below are **3,650** changes, of which **3,643** carry a verified
reference residue. Reporting against 3,545 would have mixed positions and changes.

---

## 1. The answer, nested loose to strict

Every change is measured in **all five lines** with the be3 editor (A375 also has be4, which
is excluded here - mixing editors would confound editor with line). The call rule is the
box's own, authoritative per D-324: `fatal` if `lfc_mean <= cut`; `tolerated` if above the
cut with >= 2 guides *all* above it (so `lfc_min >= cut`); else `undetermined`. The cut is
per (editor, line), the 5th percentile of that screen's non-targeting controls.

| measure | count | of 3,643 |
|---|---|---|
| **M0** any call difference across the five lines, `undetermined` transitions included | **572** | 15.7% |
| **M1** `fatal` in at least one line AND `tolerated` in at least one other | **55** | 1.5% |
| **M2** M1, and the LFC gap beats between-guide noise (Welch t, two-sided 0.05, Welch–Satterthwaite df) | **8** | 0.22% |
| **M3** M2, and cut-independent: the calls still flip if both lines use the other's threshold | **8** | 0.22% |

**M3 = M2 = 8.** Every disagreement that survives the noise test also survives the
threshold test, so none of the eight is an artefact of the five lines having different cuts.

**Two controls on M1, both pass:**
- Under **one common cut** (-0.83590) instead of five per-line cuts, M1 is **62**, not 55.
  The per-line cuts are therefore *suppressing* about seven disagreements, not manufacturing
  any. Differing thresholds are not the source of the signal.
- **HA1E sits on one side of 45 of the 55 splits** (82%). It is the odd line out twice over:
  the shallowest cut (-0.640 against -0.832 to -0.891) and the only non-cancer line. Most of
  the raw signal runs through the one line that differs most, which is a caution, not a
  refutation - and it survives into M3 only twice.

### The denominator that actually matters: 709, not 3,643

**80.6% of (change, line) cells carry exactly ONE guide** (14,695 of 18,250). Two
consequences, and they dominate everything above:

1. `tolerated` requires >= 2 guides, so a one-guide change **can never be called
   `tolerated` in any line** - its best case is `fatal` vs `undetermined`. An M1
   disagreement is *structurally impossible* for it however line-specific its biology is.
2. With one guide there is no within-cell standard deviation, so the noise test cannot run.

`n_guides` is **identical across all five lines for all 3,650 changes** (the same guide
library was screened in each line), which is a clean control - between-line differences are
not a coverage artefact - and which also means the two consequences above apply to all five
lines together. Only **709 changes have >= 2 guides in every line.** Against that honest
denominator:

- **M1 = 55 of 709 = 7.8%**
- **M3 = 8 of 709 = 1.1%**

(And because `n_guides` is constant across lines, every M1 case automatically has >= 2
guides everywhere: "M1 cases not testable for noise" is **0**.)

---

## 2. The eight, and what they are made of

| change | A375 | HA1E | HAP1 | MELJUSO | OVCAR8 |
|---|---|---|---|---|---|
| BCL2L1 Q183* | +0.077 tol | -0.414 tol | **-1.128 FATAL** | -0.789 und | **-1.229 FATAL** |
| BRCA1 Q1200* | -0.259 tol | **-1.090 FATAL** | **-1.597 FATAL** | **-1.354 FATAL** | **-1.063 FATAL** |
| MED12 R585* | -0.079 tol | **-0.942 FATAL** | **-1.624 FATAL** | -0.822 und | -0.403 tol |
| PELP1 W459* | -0.422 und | **-0.975 FATAL** | **-2.034 FATAL** | **-1.577 FATAL** | -0.587 tol |
| PEX6 W105* | -0.144 tol | +0.058 tol | -0.103 tol | **-1.384 FATAL** | +0.051 tol |
| PEX6 Q219* | -0.058 tol | +0.218 tol | -0.197 tol | **-2.016 FATAL** | +0.310 tol |
| PEX6 Q236* | +0.041 tol | +0.002 tol | -0.135 tol | **-1.599 FATAL** | +0.105 tol |
| PEX6 S807F | -0.179 tol | -0.153 tol | -0.522 tol | **-0.873 FATAL** | -0.175 tol |

**Seven of the eight are stop-gains.** Only `PEX6 S807F` is a missense change. This is the
single most consequential structural fact for the mechanism phase and it is in section 5.

**Four of the eight are PEX6, and all four point at MELJUSO.**

---

## 3. PEX6 -> MELJUSO: ten changes, two genes, one pathway

PEX6's MELJUSO selectivity is not four changes but **seven**, once the strict M3 filter
(which needs a `tolerated` call on the other side) is relaxed to the gene level:

| PEX6 change | A375 | HA1E | HAP1 | MELJUSO | OVCAR8 |
|---|---|---|---|---|---|
| W105* | -0.144 | +0.058 | -0.103 | **-1.384** | +0.051 |
| Q195* | -0.122 | +0.061 | -0.714 | **-2.156** | +0.072 |
| Q219* | -0.058 | +0.218 | -0.197 | **-2.016** | +0.310 |
| W222* | -0.414 | +0.006 | -0.328 | **-2.968** | +0.151 |
| W224* | -0.694 | -0.431 | -1.277 | **-2.611** | -0.800 |
| Q236* | +0.041 | +0.002 | -0.135 | **-1.599** | +0.105 |
| D803N | -1.180 | -0.636 | -1.481 | **-3.343** | -1.115 |

**Six independent stop-gains between residues 105 and 236**, each near-neutral in four lines
and lethal in MELJUSO. Six separate guides at six separate positions agreeing on one line out
of five is internal replication, not noise.

**And PEX10 does the same thing, in the same line:**

| PEX10 change | A375 | HA1E | HAP1 | MELJUSO | OVCAR8 |
|---|---|---|---|---|---|
| E72K | +0.402 | +0.109 | -0.575 | **-1.495** | +0.108 |
| Q78* | +0.325 | +0.292 | -0.378 | **-1.648** | +0.206 |
| P87L | +0.164 | -0.030 | -0.190 | **-1.020** | +0.188 |
| W294* | -0.589 | -0.191 | -0.744 | **-1.668** | -0.240 |
| *L60F* | *-1.123* | *-0.646* | *-1.009* | *-0.990* | *-0.969* | (pan-lethal, not selective) |

**PEX6 and PEX10 act at the same step of the same pathway.** Both are peroxisomal importomer
components in the PEX5 receptor-recycling cycle: PEX10 is a RING-domain ubiquitin ligase that
(with PEX2 and PEX12) ubiquitinates the cargo receptor PEX5, and PEX6 is the AAA-ATPase that
(with PEX1) uses ATP hydrolysis to pull ubiquitinated PEX5 back out of the peroxisomal
membrane so it can carry another cargo. Break either and matrix-protein import stalls.
**Ten changes across two genes at one pathway step, all selective for one line of five.**

Gene-level mean `lfc_mean` confirms the direction with no thresholding at all - MELJUSO is the
only negative value in both genes:

| gene | A375 | HA1E | HAP1 | MELJUSO | OVCAR8 |
|---|---|---|---|---|---|
| PEX6 (180 changes) | +0.001 | +0.033 | +0.027 | **-0.055** | +0.075 |
| PEX10 (51 changes) | +0.025 | +0.071 | +0.025 | **-0.077** | +0.130 |

**The control that matters: MELJUSO is not a globally sensitive line.** Genome-wide fatal
rate is 14.7% for MELJUSO against 12.1% A375, 14.8% HA1E, 17.5% HAP1, 14.3% OVCAR8 - MELJUSO
is mid-pack and *below* HAP1. The PEX effect is gene-specific to MELJUSO, not a line that
dies easily.

### A competing mechanism I cannot rule out, and it is the more interesting one

Four of the six PEX6 stop-gains - **Q219*, W222*, W224*, Q236*** - lie in a region our own
feature table annotates `Alternative sequence: in isoform 3`, i.e. **absent from PEX6
isoform 3**. A stop codon in an exon that a line splices out is harmless in that line. So an
equally good reading of those four is **cell-type-specific isoform usage**: the four tolerant
lines predominantly express isoform 3 and never translate the stop, while MELJUSO expresses
the full-length isoform and is truncated.

That is still context dependence - and still exactly Amit's hypothesis - but it is
**splicing** context, not **buffering** context, and it implies a different experiment.
**W105* and Q195* lie outside that region** and show the same MELJUSO-selective pattern, so
isoform usage cannot explain all six. Both mechanisms may be running.

### The missense/nonsense inversion, which should not happen

PEX6 `T333I` (-1.38/-1.49/-1.59/-1.51/-1.26) and `G505R` (-1.08/-0.84/-1.00/-0.93/-0.90) are
**fatal in all five lines**, while complete nulls at residue 105 are tolerated in four. A
truncation at 105 of a 980-residue protein removes the protein; a single missense cannot be
*worse* than removing it unless the mutant protein is doing active harm. The reading that
fits: **those missense changes are dominant-negative** - a full-length, catalytically dead
PEX6 still binds PEX1 and sequesters it into a non-functional complex, which a truncation
cannot do, because there is no protein left to bind PEX1. Walker-motif AAA-ATPase mutants are
the textbook case of exactly this.

**Status: hypothesis, from the data's internal structure. Not verified.** Our feature table
gives only `Chain` at 333 and 505 - no domain annotation - so I have *not* confirmed those
residues sit in the AAA cassettes. Rung 2 of the ladder should check it first.

---

## 4. The genome-wide scan: 3 of 47 genes, and one is a positive control

P2 flags a gene when one line's fatal count is >= 5 and >= 3x the median of the other four:

| gene | selective line | fatal per line (A375/HA1E/HAP1/MELJUSO/OVCAR8) | enrichment vs that line's own genome-wide rate |
|---|---|---|---|
| **SOX10** | A375 | 8 / 2 / 2 / 4 / 0 | 1.01x |
| **SLC25A28** | HAP1 | 5 / 14 / 17 / 4 / 5 | 1.77x |
| **PEX10** | MELJUSO | 1 / 1 / 1 / 5 / 1 | 0.67x |

**PEX6 is missed by this rule** (MELJUSO 13 vs median-other 6 = 2.2x) because its many
pan-lethal missense changes dilute the ratio, while P1's change-level test catches it. The two
measures are genuinely complementary; neither alone would have found both genes.

**On the enrichment column - it answers a different question than it looks like.** Dividing by
the line's own genome-wide fatal rate tests *absolute* essentiality, not *between-line*
contrast. PEX10 at 0.67x means PEX10 is a less-essential-than-average gene even in MELJUSO;
it does **not** weaken the 5-vs-1,1,1,1 contrast, which is the thing the hypothesis is about.
These are modest-magnitude selective dependencies, not core-essential genes.

### SOX10 -> A375 is the positive control, and the measure passes it

| SOX10 change | A375 | HA1E | HAP1 | MELJUSO | OVCAR8 |
|---|---|---|---|---|---|
| V79M | **-2.167** | +0.355 | +0.445 | -0.581 | +0.517 |
| E133K | **-2.521** | +0.251 | +0.449 | **-1.317** | +0.342 |
| E158K | **-1.194** | +0.011 | +0.272 | -0.627 | +0.163 |
| D293N | **-1.952** | -0.024 | -0.192 | -0.574 | -0.189 |
| W333* | **-4.064** | +0.315 | +0.305 | **-1.740** | +0.226 |

SOX10 is the melanocyte-lineage transcription factor; **A375 and MELJUSO are the two melanoma
lines in the panel.** The gradient is exactly the one the hypothesis predicts:
**A375 (strong, to -4.06) > MELJUSO (intermediate, -1.32 to -1.74) >> HA1E / HAP1 / OVCAR8
(nil, around +0.3).** A known lineage dependency, recovered with the right lineage structure,
from a measure that was given no lineage information. **That is the strongest evidence that
the between-line signal here is biology and not noise** - and it is worth more than the
M3 = 8 headline.

(Why A375 > MELJUSO rather than equal is itself a lead: these two differ in melanocytic
differentiation state, and a differentiation-state split inside one lineage is a cell-*state*
dependency of the kind Amit's hypoxia example describes. Rung 4 should test it.)

---

## 5. What the measure cannot represent

Per the negative-claims rule, each with a second measure of a **different kind** where one
exists.

**(a) The one-guide floor - the big one.** 80.6% of cells have a single guide, so `tolerated`
is unreachable and the within-cell noise test cannot run for them. The call-based measure is
blind to 2,934 of 3,650 changes.
**Second measure, different kind - continuous, no call and no threshold:** the spread of
`lfc_mean` across the five lines. Median **0.359**, **p90 = 0.816**, p99 = 2.172, max 4.379.
The distance from neutral to the fatal cut is about 0.84. **So a tenth of all changes vary
between lines by as much as the entire distance from "no effect" to "lethal"** - a far larger
context-dependence signal than 8 of 3,643 suggests, and one the call-based measure cannot see.
**This is the finding that changes the conclusion**, and it is why the honest answer to Amit
is not "the number is small".

**(b) Calls discretise a continuum.** A change at -0.83 in one line and -0.85 in another
straddles the cut and counts; one at -0.10 vs -0.80 does not, though its real difference is
seven times larger. The measure is maximally sensitive at the threshold and blind elsewhere.

**(c) Between-guide SD is not a biological replicate.** `lfc_sd` is how much different guides
at the same residue disagree, which folds editing efficiency, bystander edits and off-target
activity into "noise". The project's own true-replicate figures are far worse: only **64.8%
of fatal labels replicate**, pooled replicate ceiling **0.7578**. Judged against a real
replicate rather than against guide spread, M2/M3 = 8 is plausibly **optimistic**.

**(d) Ploidy, not cell type.** HAP1 is near-haploid: one edited allele is a complete loss,
where a diploid line needs both. HAP1's highest fatal rate (17.5%) and its SLC25A28
selectivity may be gene dosage wearing cell-identity's clothes. The measure cannot separate
them; per-line copy number would.

**(e) Isoform usage, not buffering.** Section 3. Four of six PEX6 hits sit in an
isoform-3-absent region. Needs per-line transcript data, not more screen data.

**(f) Depletion is not death.** The screen measures dropout from a growing population, which
cannot distinguish killing from arrest. **Sourced:** SOX10 knockdown in human melanoma lines
*"arrested cell growth ... and induced senescence"*, with G1 arrest, reduced MITF, elevated
p21WAF1 and p27KIP2, hypophosphorylated RB and reduced E2F1 - Cronin JC et al., *Cancer
Research* 2013;73(18):5709-18, [DOI](https://doi.org/10.1158/0008-5472.CAN-12-4620), PMID
23913827, via PubMed. **Read method: ABSTRACT only** (NCBI E-utilities; full text not opened).
So our strongest lineage signal is one whose published mechanism is **senescence and cell-cycle
arrest, not death at all** - which the route bank already anticipates as
`L01-cellular-senescence-look-alike-not-death`. Rung 5 must not assume a death route exists.

**(g) No expression data.** Nothing here distinguishes "the buffering paralogue is absent in
MELJUSO" from "MELJUSO is simply more peroxisome-dependent". That gap is open question 2.

---

## 6. What this does to Amit's ladder - the structural finding

His ladder: variant -> structural changes (x5) -> interactors (x200 x5) -> **pruned** by cell
type/state/cycle/localisation (/10) -> death route.

**Seven of the eight strict hits are stop-gains, and a stop-gain's rung 2 is trivial** - there
is no protein, so there is no "set of possible structural changes" and no gained-or-lost
interactor list. The cases that most clearly show context dependence are precisely the ones
that exercise rungs 2 and 3 **least**. Exactly **one** missense change (PEX6 S807F) survives
the strict test.

So the context-dependence signal in this dataset is, almost entirely, a **selective gene
essentiality** signal - the same quantity DepMap measures - and not a signal about what a
substitution does to a protein's structure and binding partners.

**This does not sink the phase; it reorders it.** The ladder should be climbed where the data
can hold it:
- **rung 4 first** (context pruning), on the three or four gene-level dependencies, because
  that is the rung our five lines genuinely speak to;
- **rung 2/3 second and narrowly**, on the one place the data hands us a structural contrast
  worth the work: PEX6's dominant-negative-vs-null inversion (section 3), where nulls are
  tolerated and missense changes are pan-lethal;
- **rung 5 with the death route left open**, and with (f) above forbidding the assumption that
  anything died.

---

## 7. Verdict for the relayed question

**The hypothesis is testable in this dataset, but not at the unit it was asked about.**

- At the **single change** level: **8 of 3,643** (0.22%), or **8 of 709** (1.1%) against the
  only denominator where the test is expressible. Small, and honestly small.
- At the **gene/pathway** level, where pooling independent guides lifts the one-guide floor:
  **3 of 47 genes** by the formal rule, 4 counting PEX6, including a **two-gene, one-pathway,
  ten-change hit (PEX6+PEX10 -> MELJUSO)** and a **known lineage dependency recovered with
  the correct lineage gradient (SOX10 -> A375/MELJUSO)**.
- By the **continuous** measure that needs no call at all: **a tenth of all changes** vary
  across lines by as much as the whole neutral-to-lethal distance.

**So: do not switch datasets, and do not run the phase at the single-variant level.** Run it
on the gene- and pathway-level dependencies, and join per-line expression data to turn
"MELJUSO is different" into "this partner is missing in MELJUSO". That join is the thing this
dataset genuinely cannot supply on its own, and it is open question 2.

---

## 8. Easy defaults taken and logged this tick (not for Amit to decide)

| # | choice | default taken | how to flip |
|---|---|---|---|
| 1 | unit for the mechanism phase | **gene/pathway**, not single change | re-run P1 with a relaxed M1 if a change-level unit is wanted |
| 2 | editor for between-line work | **be3 only** (five balanced lines) | add be4 as an A375-internal editor control |
| 3 | rung order | **4 -> 2/3 -> 5** (section 6) | PROMPTS.md names rung order as mine to default |
| 4 | the three leads to sweep first | PEX6+PEX10 -> MELJUSO; SOX10 -> A375/MELJUSO; SLC25A28 -> HAP1 | add genes by lowering P2's 3x rule |
| 5 | scratch location | repo `analysis/` (scripts are KB-scale; D: has 0.3 GB) | - |

## 9. Still blocked

- **Dashboard/Pages build**: guard HALT->WARN->HALT through this tick and **D: at 0.3 GB**.
  Panels for this result are authored, not deployed. A build is on the heavy list.
- **Open questions 1-3** for Amit (PROMPTS.md 2026-12-07), unchanged; this tick supplies the
  numbers question 2 needs.
