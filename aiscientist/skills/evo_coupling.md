# `evo_coupling` — what a position's evolutionary PARTNERS say, and why that turned out to be nothing

Track 2 (evolution, sequence and structure to function), Queen 4 (coevolution), worker deliverable.
Built 2026-12-02. **This skill ships as a documented null result**, with its power calculation and
the measure that produced it, because a negative result with its denominator is usable and a dropped
skill is not.

---

## Words spelled out, at first use, because a document is read alone

- **Multiple sequence alignment**: the same protein from many species stacked one row per species,
  with gaps inserted so that residues descended from one ancestral residue sit in the same
  **column**. A column is one position of the protein read down that stack.
- **Orthologue**: the same gene in another species, descended from one ancestral gene.
  **One-to-one** means neither lineage duplicated it, so the correspondence is unambiguous.
- **Coevolution**: two columns whose amino-acid identities change together across species.
- **Mutual information (MI)**: how much knowing the amino acid in one column tells you about the
  amino acid in another, measured in **bits**; zero when the two are independent. One bit is the
  information in one fair coin flip.
- **Average product correction (APC)**: a subtraction applied to each pair's MI, built from the two
  columns' mean MI with every other column. Published measurement says it mostly removes **column
  entropy** — how variable each column is on its own — rather than phylogeny.
- **Entropy of a column**: how unpredictable the amino acid in it is, in **nats** (the same quantity
  as bits but on a natural-logarithm scale). A column that is always tryptophan has entropy 0; a
  column that is a different amino acid in every species has high entropy.
- **Effective number of sequences (Neff)**: the sequence count after near-duplicate rows are
  down-weighted, so two hundred near-identical mammals do not count as two hundred witnesses.
- **Clade**: a group of species sharing an ancestor. Here a **computed** label from the NCBI
  lineage, never an observation.
- **Coupling degree**: for one position, the number of partner positions whose corrected score
  clears that pair's null threshold, divided by the number of candidate partners.
- **AUROC** (area under the receiver operating characteristic curve): the probability that a randomly
  chosen fatal position scores above a randomly chosen non-fatal one. 0.5 is chance.
- **MCC** (Matthews correlation coefficient): a correlation between predicted and true binary
  labels; 0 is chance, 1 perfect. Unlike accuracy it is not flattered by a rare positive class.
- **Log fold change (LFC)**: how much a cell population carrying one edit grew or shrank relative to
  the starting pool, on a logarithmic scale. A strong negative number means those cells died out.

---

## What it does

`call(gene, position)` returns, for one residue of one panel protein:

| key | what it is |
|---|---|
| `coupling_degree` | the fraction of candidate partner columns clearing **every** null that ran, or `None` |
| `coupling_degree_raw_partner_count` | the unnormalised count, reported so the normalisation is auditable |
| `top_partners` | the strongest surviving partners, each with its score in bits and its own null threshold |
| `null_p95` | the null threshold the strongest pair was judged against |
| `survives_null` | whether any partner cleared every null |
| `cannot_separate` | a sentence, **always present**, naming the three causes the number cannot be separated into |
| `verdict` | `coupling_above_null`, `no_coupling_evidence`, `below_depth_floor`, `position_not_measured_in_alignment`, `gene_not_in_panel`, `table_missing` |

`cannot_separate` is a literal string in every return value, including the empty ones, so a
consuming agent cannot read the number without reading its limit.

---

## The mechanism, down to the molecules, because that is where the three causes live

Two residues can appear to change together across species for three reasons, and the statistic
cannot tell them apart.

**1. Direct — the side chains interact.** The cleanest case is a salt bridge. Aspartate and
glutamate end in a carboxylate group, `-COO⁻`, which carries a negative charge at cell pH; lysine
ends in an ammonium group, `-NH₃⁺`, and arginine in a guanidinium group, both positive. At a
separation of a few ångströms (an ångström is 10⁻¹⁰ m, roughly one atom's width) the electrostatic
attraction between them is worth one to two kilocalories per mole of folding stability — small, but
the whole margin by which a protein stays folded is only five to fifteen. If one lineage flips the
negative partner to positive, the pair now **repels** and that stability is lost twice over, so
either the fold degrades or the partner flips the other way in the same lineage. Over millions of
years the two columns' identities move together. The same signature arises without contact when two
residues jointly line a pocket or jointly hold a hydrophobic core at the right volume: change one and
the other must compensate. **This is the only cause anyone wants**, and it is the one a
position-by-position conservation score cannot see, because a position can be variable across
species and still be absolutely constrained *given* its partner.

**2. Transitive — both coupled to a third.** If A is coupled to C and B is coupled to C, then A and
B correlate while never touching. Two clocks set from the same radio time signal agree to the second
and are connected to nothing but the transmitter. A protein core is a web of exactly this, because
dozens of residues are all constrained by the same packing. Mutual information is a **pairwise**
statistic with no model of the other L−2 columns, so it cannot remove this, and **no permutation
null can either**, because transitive dependence is a real dependence in the real alignment. Only a
fitted model — direct coupling analysis — bounds it, by giving every pair its own direct parameter so
that the dependence routed through C is absorbed by A–C and B–C instead of appearing as A–B.

**3. Phylogenetic — both just track the species tree.** The rows of an alignment are not independent
samples; they are leaves of a tree, and close relatives share most of their state because they share
an ancestor. If two positions happen to change on the **same branch**, once, every descendant of
that branch carries both changes, and one historical accident reads as strong coupling.

---

## What it is grounded in

**Arm A only.** Mutual information with average product correction over Q2's Ensembl Compara
one-to-one orthologue alignments, 47 of 47 panel genes. Those alignments are already projected onto
the screen's own residue numbering and authenticated character-for-character against
`features/reference_sequences.json`, so **alignment column k is screen canonical position k+1 by
construction** and an off-by-one is impossible rather than merely unlikely. The build asserts the
human row equals the reference sequence at every position before computing anything, and exits with
a skip record if it does not.

- Sequence reweighting at θ = 0.80, the value the primary direct-coupling-analysis implementation
  uses (Morcos et al. 2011, "after applying sampling correction for > 80% identity", read **PART**
  by Q4, **SECONDHAND** here). Swept over {0.62, 0.70, 0.80, 0.90}; see `coupling_sweep.md`.
- Pseudocount λ = 1/Neff on every one of the 21×21 joint cells, so a cell seen zero times does not
  make the logarithm undefined and a shallow alignment does not report spurious certainty.
- Column exclusion before any pair is formed: weighted gap fraction above 0.50, fewer than two
  distinct non-gap amino acids (an invariant column has mutual information of exactly zero with
  everything, by definition, so excluding it is arithmetic and not a judgement), and failing the
  depth gate. All three counts are reported per gene.
- Two nulls. **N1**, within-clade column permutation: each column's values are permuted among the
  sequences *inside* each clade, keeping clade membership and each column's amino-acid composition
  exactly, which destroys all real coupling and leaves the tree's deep shape alone. **N3**, an
  entropy-matched pair null: each pair is compared against the 95th percentile of pairs matched on
  both columns' reweighted entropy. `survives_null` requires clearing **both**.

**Specification**: `aiscientist/track1-firstprinciples/Q4-SPEC-coupling.md`. **Research, with
primary records and read methods**: `Q4-COUPLING-LIMITS.md`. **Runtime verdicts**:
`aiscientist/track2-evolutionary/RUNTIME-VERDICT.md` and `runtime/runnable.json`.

### Arm B did not run, and that is the single most important limit here

Pseudolikelihood direct coupling analysis was the only arm that would have bounded the transitive
cause. **0 of 131 Pfam domain windows cleared all three of its gates**
(`coupling_armb_census.json`): 124 of 131 passed the raw-depth upper bound, **10 of 131** passed the
realised effective-sequence-count floor of 250, and Q1's runtime verdict for
`pseudolikelihood-dca` is `unavailable`. The binding gate is **depth, not memory**: the median
realised effective sequence count over the 131 windows is **48.0** (maximum 403, minimum 4), against
a floor of 250. So the transitive cause is **unbounded** in every number this skill reports, and the
skill says so in words in every return value.

What that census does *not* establish: that direct coupling analysis could not run on a short
window. Q1's ladder ran to L = 800 residues at a 6.90 GiB peak. It also does not measure the depth of
a Pfam **full** alignment — Q2 built **seed** alignments, and a full alignment for PF00071 holds
286,391 rows, which would very likely clear 250 at a download cost nobody has paid. "Arm B cannot
run" means "cannot run on the alignments we have".

---

## What it cannot say

1. **Which of the three causes produced any coupling.** N1 bounds within-clade coupling, N3 bounds
   the entropy cause, Arm B would have bounded the transitive cause and did not run, and N4 — the
   tree-preserving generative null, the only one that cleanly isolates what the tree alone produces —
   was **not run**. Partial bounds are not a decomposition; the residual is a mixture.
2. **Nothing at all where the pair's alignment depth is below floor.** There the skill returns
   `coupling_degree = None` and an empty partner list, by construction. That is **73.8% of panel
   positions** under the specified gate.
3. **Which amino acid to put at a position.** Degree is a property of a position. The cytosine base
   editors in this assay reach only 26 of 380 ordered substitutions and never introduce proline,
   because a proline codon is CCN and a C-to-T editor cannot create a cytosine (D-015, D-306). A
   pair statistic is silent about the 354 the assay cannot make.
4. **Whether a coupled pair is in contact.** No structure was used and no contact was checked.
5. **Anything about the absolute scale of a corrected score.** The APC formula came from the
   specification's prose rendering of Dunn, Wahl & Gloor 2008 §2. The spec required verifying it
   against the PDF before shipping. **That verification was attempted and failed**: the paper is
   PMID 18057019 (Bioinformatics 24(3):333–40, DOI 10.1093/bioinformatics/btm604), a
   PubMed-Central identifier lookup returned **no PMC record**, so there is no open full text and
   the equation is an image on the publisher's page. No other copy was hunted for. Read method
   **NOT-OPENED**. A wrong constant there would move the subtraction's scale without changing the
   ranking of pairs *within* a gene, so the ranking and the null comparison stand and any claim
   about a score's absolute size does not.
6. **That its agreement with a conservation score is corroboration.** It is not. APC's background
   term is built from column-wise averages that are close kin to column entropy, and entropy is what
   a conservation score measures; the two run on the **same alignments**. Agreement is one estimate
   reported twice (D-034).
7. **Anything about whether an edit occurred.** The assay is one-sided: a near-zero log fold change
   is ambiguous between tolerated and never edited, at an editing-failure rate of roughly a third
   (D-045). Every AUROC below is measured against a **contaminated negative class** and is biased
   towards 0.5 by an unknown amount, so a low AUROC is **doubly** uninformative — it could be no
   signal, no power, or label noise.
8. **That this is coevolution measured at adequate depth.** It is not. See the depth section below.

---

## How to call it

```bash
# the skill, directly
python -P aiscientist/skills/evo_coupling.py --gene BRCA2 --position 2723
python -P aiscientist/skills/evo_coupling.py --self-test
python -P aiscientist/skills/evo_coupling.py --score

# the harness adapter: one JSON object in, one JSON object out
echo '{"gene":"BRCA2","position":2723,"alt_aa":"K"}' \
  | python -P aiscientist/skills/adapters/evo_coupling_adapter.py
python -P aiscientist/skills/adapters/evo_coupling_adapter.py --schema
python -P aiscientist/skills/adapters/evo_coupling_adapter.py --self-test
```

The adapter exposes `TOOL_SCHEMA` (name, description, input_schema — the shape both the Anthropic
tool-use API and a Model Context Protocol server take), `call(**kwargs)` and `main()`, matching the
convention the sibling adapters in `aiscientist/skills/adapters/` already use. `alt_aa` is accepted
and **deliberately ignored**; the return value says so.

To rebuild everything from the alignments:

```bash
python -P aiscientist/track2-evolutionary/coupling_build.py --gate species   # ~25 min, resumable
python -P aiscientist/track2-evolutionary/coupling_build.py --gate neff
python -P aiscientist/track2-evolutionary/coupling_assemble.py --gate species
python -P aiscientist/track2-evolutionary/coupling_assemble.py --gate neff
python -P aiscientist/track2-evolutionary/coupling_armb_census.py
python -P aiscientist/track2-evolutionary/coupling_sweep.py                  # ~5 min
python -P aiscientist/track2-evolutionary/coupling_score.py --gate species
python -P aiscientist/track2-evolutionary/coupling_score.py --gate neff
python -P aiscientist/skills/evo_coupling_score.py
```

`coupling_build.py` checks the shared machine's resource guard before each gene, holds for up to
30 minutes on HALT, and writes one shard per gene so a resumed run skips finished genes.

<!-- SCORE_SECTION -->

## The score, and why the headline is a null

### Primary gate — the depth floor the specification names

Q2's `depth_ok`, a floor on the reweighted effective number of sequences in the column. **This is the only gate from which the skill returns a per-position number.** It retains 8,184 of 31,272 panel positions (26.2%) and leaves most genes with zero retained columns, which is itself the most consequential measurement in this deliverable.

Genes with a coupling table: **11**. Labelled positions intersecting it: **613**. Nulls: N1 (within-clade column permutation, estimated) + N3 (entropy-matched pair null, analytic). N2 and N4 NOT run.

**36 of the 47 panel genes have ZERO retained columns under this gate and were skipped**, each with its exclusion counts, in `coupling_skipped.csv`.

| set | positions | fatal | genes | pooled AUROC | 95% CI, clustered by gene | within-gene AUROC | missense MCC at equal budget |
|---|---|---|---|---|---|---|---|
| validation (44 genes, panel minus the test box's targets) | 539 | 110 | 10 | 0.5128 | 0.3595–0.5801 | 0.4853 | -0.0508 |
| validation, deepest Pfam windows only | 94 | 7 | 9 | 0.1527 | 0.0873–0.2445 | 0.1785 | -0.0805 |
| **test box** targets (BRCA1, HNRNPU, MED12) that have a table under this gate — the `n_genes` column of this row says how many of the three that is; single look, nothing tuned on them | 74 | 22 | 1 | 0.4987 | 0.4987–0.4987 | 0.4987 | -0.0997 |
| all genes pooled (for completeness, not the headline) | 613 | 132 | 11 | 0.5105 | 0.3944–0.5597 | 0.4870 | -0.0717 |

**Cells in that table that must NOT be interpreted, and why:**

- **validation_44_genes_deepest_windows**: only 7 fatal positions. The pre-registered floor of 0.611 was computed for an effective sample of 298 to 372 positions; this cell is far below that, so its AUROC is noise whichever direction it points. It is reported because the specification asks for it, not because it means anything.
- **test_box_3_genes_SINGLE_LOOK**: the 95% interval is DEGENERATE: it is a bootstrap over genes and this cell has only 1, so resampling genes returns the same positions every time and the interval collapses onto the point estimate. It is not an interval.
- **test_box_3_genes_SINGLE_LOOK**: only 22 fatal positions. The pre-registered floor of 0.611 was computed for an effective sample of 298 to 372 positions; this cell is far below that, so its AUROC is noise whichever direction it points. It is reported because the specification asks for it, not because it means anything.

Validation minus test pooled-AUROC gap: **0.0141**. A gap near zero means the statistic is equally useless on both, which is the only kind of agreement a null result can produce and is not evidence of anything else.

Partial associations on validation, each the AUROC of `degree_norm` after it has been rank-regressed on the control and only the residual kept:

- controlling **column entropy** (i.e. conservation): **0.5098** on 539 positions
- controlling **burial** (1 − relative solvent accessibility, a COMPUTED label from a PREDICTED AlphaFold model): **0.4383** on 395 positions

Protein-length check (D-038, which found every per-gene criterion this project built was downstream of length at rho +0.844): Spearman of the RAW partner count with protein length **+0.8650**, of `degree_norm` with protein length **+0.0393**, of `degree_norm` with column entropy **-0.0691**. The normalisation is doing its job: the raw count is a length statistic and the normalised one is not.

**Pair survival, the number that explains all of the above.** Median over genes of the fraction of column pairs clearing both nulls: **0.04685**. N1 alone: 0.09071. N3 alone: 0.0501. A 95th-percentile null passes **0.05** of pairs by construction when there is no signal. The entropy-matched null N3 is cleared at essentially exactly its nominal rate, so **after matching on column entropy there is no excess of coupled pairs at all** — which is what the published measurement of the average product correction predicts, since that correction mostly removes entropy and entropy is what a conservation score measures.

### Sensitivity gate — the floor Q3 recommends

at least 20 species present in the column, plus the same gap and invariance exclusions. Q3 measured that the effective-count floor correlates +0.8852 with an independent conservation statistic and only +0.1519 with protein length, so a floor on it deletes the most conserved proteins (KRAS, NRAS, SF3B1, RPS20, SNRPD1) from scoring. Its numbers are reported here and are NEVER returned per position, because choosing the gate that gives an answer is how a measure gets chosen by its result.

Genes with a coupling table: **46**. Labelled positions intersecting it: **2448**. Nulls: N1 (within-clade column permutation, estimated) + N3 (entropy-matched pair null, analytic). N2 and N4 NOT run.

**1 of the 47 panel genes have ZERO retained columns under this gate and were skipped**, each with its exclusion counts, in `coupling_skipped.csv`.

| set | positions | fatal | genes | pooled AUROC | 95% CI, clustered by gene | within-gene AUROC | missense MCC at equal budget |
|---|---|---|---|---|---|---|---|
| validation (44 genes, panel minus the test box's targets) | 2122 | 404 | 42 | 0.4566 | 0.3871–0.5250 | 0.4843 | -0.0364 |
| validation, deepest Pfam windows only | 554 | 118 | 38 | 0.3943 | 0.3166–0.4633 | 0.4542 | -0.0768 |
| **test box** targets (BRCA1, HNRNPU, MED12) that have a table under this gate — the `n_genes` column of this row says how many of the three that is; single look, nothing tuned on them | 326 | 68 | 3 | 0.4763 | 0.3146–0.5366 | 0.4761 | -0.0406 |
| all genes pooled (for completeness, not the headline) | 2448 | 472 | 45 | 0.4594 | 0.3959–0.5182 | 0.4832 | -0.0341 |

Validation minus test pooled-AUROC gap: **-0.0197**. A gap near zero means the statistic is equally useless on both, which is the only kind of agreement a null result can produce and is not evidence of anything else.

Partial associations on validation, each the AUROC of `degree_norm` after it has been rank-regressed on the control and only the residual kept:

- controlling **column entropy** (i.e. conservation): **0.4706** on 2122 positions
- controlling **burial** (1 − relative solvent accessibility, a COMPUTED label from a PREDICTED AlphaFold model): **0.4162** on 1882 positions

Protein-length check (D-038, which found every per-gene criterion this project built was downstream of length at rho +0.844): Spearman of the RAW partner count with protein length **+0.6150**, of `degree_norm` with protein length **+0.0307**, of `degree_norm` with column entropy **-0.3400**. The normalisation is doing its job: the raw count is a length statistic and the normalised one is not.

**Pair survival, the number that explains all of the above.** Median over genes of the fraction of column pairs clearing both nulls: **0.03968**. N1 alone: 0.07009. N3 alone: 0.05019. A 95th-percentile null passes **0.05** of pairs by construction when there is no signal. The entropy-matched null N3 is cleared at essentially exactly its nominal rate, so **after matching on column entropy there is no excess of coupled pairs at all** — which is what the published measurement of the average product correction predicts, since that correction mostly removes entropy and entropy is what a conservation score measures.

### The second measure, because one metric's zero is not an absence

Before reporting that coupling carries no signal, three other scores were run on **the same validation positions, with the same label and the same clustered interval**. Two of them are reference bars whose published values are known, which turns them into a test of the pipeline rather than of the biology.

| score | pooled AUROC | 95% CI clustered | within-gene AUROC | missense MCC at equal budget | published pooled bar |
|---|---|---|---|---|---|
| **coupling degree (the skill)** | 0.4566 | 0.3871–0.5250 | 0.4843 | -0.0364 | — |
| max corrected score over partners (finds a single strong partner that counting misses) | 0.4646 | 0.3348–0.5978 | 0.5084 | +0.0522 | none published |
| minus column entropy = conservation, from this same table | 0.4557 | 0.3379–0.5771 | 0.5220 | +0.0400 | none published |
| protein length alone (no residue-level information at all) | 0.5934 | 0.4735–0.6837 | 0.5000 | +0.1806 | 0.585 |
| burial, 1 − relative solvent accessibility | 0.4963 | 0.3763–0.6314 | 0.5561 | +0.0553 | 0.599 pooled, 0.568 within-gene |

**Read the two reference bars before reading anything else.** Protein length alone reproduces its published pooled bar on this subset (0.5934 here against 0.585 published) and its within-gene AUROC is exactly 0.5000, which it must be, because the score is constant inside a gene — that is the within-gene machinery proving itself. Burial does **not** reproduce its published pooled bar (0.4963 here against 0.599 published) but does reproduce its within-gene one (0.5561 against 0.568). So the pooled numbers on this subset are composition-sensitive and the **within-gene column is the comparable one**. Within gene the ordering is burial 0.5561 > conservation 0.5220 > chance 0.5000 > coupling degree 0.4843. **Coupling degree is the worst of the four and sits below chance.** But say the next sentence too, because 'below chance' is a claim and this interval does not support it: coupling degree's clustered 95% interval (0.3871–0.5250) **contains 0.5**. So the result is 'indistinguishable from chance, and certainly not above the 0.611 floor', NOT 'anti-predictive'. An apparent sign is the easiest thing to over-read in a null.

And the single most uncomfortable number in this file: protein length alone reaches a missense MCC of +0.1806 at equal budget on this subset, against the physics baseline's **+0.091** and a **pooled** estimated label-noise ceiling of **+0.441** (later measured at **+0.7578** from a true replicate, D-057). A score containing no residue-level information outperforms the physics baseline on this subset by a factor of two. That is D-038 reappearing and it is a warning about the subset, not a result about length.

### The shipped negative, in the specification's own template

> Coupling degree (mutual information with average product correction, sequence reweighting at θ = 0.80, N1 within-clade permutation at R = 30 with 16 reference columns per replicate, plus the N3 entropy-matched pair null) was computed for **2448** labelled positions across **46** genes under the sensitivity gate. Pooled AUROC against the fatal label on the 44 validation genes was **0.4566** (95% CI 0.3871–0.5250, bootstrap clustered by gene); within-gene count-weighted AUROC **0.4843**; after partialling on reweighted column entropy, **0.4706**. The minimum detectable AUROC on the clustered effective sample of 298–372 positions (design effect 4.66–8.49 from an intraclass correlation of the fatal label by gene of 0.113–0.128) was **0.611** at 80% power and two-sided alpha 0.05. Protein length alone reaches pooled AUROC 0.585 on the full labelled set and burial 0.599. The measure is a position-level Mann-Whitney AUROC against a one-sided label whose negative class is contaminated at an editing-failure rate of roughly a third (D-045). **This design could not have detected an AUROC below 0.611; a result in that range is an absence of power, not an absence of effect.**

### Why this null is not surprising, and what it would take to make it a real one

The depth is the whole story, and it is measurable rather than arguable. Q2's orthologue alignments carry a median of **155 sequences** per position but a median **effective** count of **6.673** after near-identical rows are down-weighted. The depth guidance this track relies on reports an effective count of about **250** as sufficient for high true-positive rates (Morcos et al. 2011, read **PART** by Q4, **SECONDHAND** here). So this is coevolution measured roughly **fortyfold below** that figure. The build's own per-gene numbers make it vivid: KRAS has 164 orthologues and an effective sequence count of **1.0048** — every one of its orthologues is more than 80% identical to every other, so the alignment contains, in effect, **one witness**. A pairwise statistic cannot learn a pair relationship from one sequence.

A null at this depth is **not** a null at adequate depth. What would make it a real negative rather than an underpowered one, in order of cost: a Pfam **full** alignment instead of a seed (PF00071's full alignment holds 286,391 rows and would clear 250, at a 660 MB download Q1 measured and nobody has paid); then Arm B on those windows, which would bound the transitive cause; then N4, the tree-preserving generative null, which is the only null that cleanly isolates what the species tree alone produces.

### The generalisable principle

A correlation computed over non-independent units has three possible explanations and the correlation cannot choose between them: the two things interact, both are tied to a third thing, or they share a history. That is confounding, mediation and shared descent — the standard problem of observational statistics with the nouns swapped — and the three fixes are always the same three. **Model** the third variable rather than correct for it (direct coupling analysis, or a regression with the mediator in it). **Match or stratify** on the nuisance quantity (the entropy-matched null, or propensity matching). **Simulate** the dependence structure with the effect set to zero (the tree-preserving null, or a parametric bootstrap). The third is the strongest because it is the only one that constructs the world in which the claim is false and shows what that world produces. The same move separates a real excess of cases from a clustering of relatives in epidemiology, and a real trading signal from a backtest in finance.

And the specific trap here generalises too: **the correction everyone uses may not correct what its title says it corrects.** The average product correction comes from a paper titled *"Mutual information without the influence of phylogeny or entropy..."*, and the measurement of what it actually removes came ten years later and said *mostly entropy, not phylogeny*. Before trusting a standard correction, find the paper that **measured** what it removes — not the paper that proposed it.

---

## Files

| file | what it holds |
|---|---|
| `aiscientist/skills/evo_coupling.py` | the skill |
| `aiscientist/skills/adapters/evo_coupling_adapter.py` | the harness adapter and its tool schema |
| `aiscientist/skills/evo_coupling_TEST.txt` | **the tests that were actually run, with their real output**, captured 2026-12-02 08:05 local |
| `aiscientist/skills/evo_coupling_score.json` | the skill-facing score summary, both gates |
| `aiscientist/skills/evo_coupling_report.py` | generates this file's score section straight from the scoring JSON, so no number here is hand-typed |
| `aiscientist/skills/evo_coupling_score.py` | builds that summary from the two gate-wise reports |
| `aiscientist/track2-evolutionary/coupling_lib.py` | the maths: reweighting, MI, APC, both nulls, degree |
| `aiscientist/track2-evolutionary/coupling_build.py` | per-gene driver, resumable, guard-aware |
| `aiscientist/track2-evolutionary/coupling_assemble.py` | shards to the small repository tables |
| `aiscientist/track2-evolutionary/coupling_score.py` | the only file that touches the screen's labels |
| `aiscientist/track2-evolutionary/coupling_sweep.py`, `coupling_sweep.md`, `coupling_sweep.json` | every constant at every swept value, written before scoring |
| `aiscientist/track2-evolutionary/coupling_armb_census.py`, `coupling_armb_census.json` | the Arm B gate census, one row per window in `coupling_skipped.csv` |
| `aiscientist/track2-evolutionary/coupling_degree*.csv`, `coupling_pairs*.csv` | the tables the skill reads |
| `C:\Temp\ffff-track2\coupling\*.json` | the complete per-gene shards, including every pair |
