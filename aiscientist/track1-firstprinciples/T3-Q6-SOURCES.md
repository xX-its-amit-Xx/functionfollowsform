# T3-Q6-SOURCES: where every column came from, how it was read, and what it cannot support

Track 3 queen Q6, 2026-12-02. Companion to the seven `T3-Q6-*` data files and to
`aiscientist/track3-network/data/generated_routes.csv`. The charter is
`aiscientist/track3-network/HYPOTHESIS-CHARTER.md` (committed first, `ec74898`); the funnel report is
`aiscientist/track3-network/GENERATION.md`.

## Read-method tags used here

`FULL` the whole record was read; `PART` named sections; `SCAN` skimmed; `ABSTRACT` abstract only;
`SUMMARY` someone's summary; `SECONDHAND` cited via another document; `NOT-OPENED` not opened.
`FULL by script` means a machine-readable record (JSON or CSV) was parsed in its entirety rather than
read by eye — which is a stronger guarantee on completeness and a weaker one on nuance, since no
free-text caveat in the record was read.

## External records opened in this unit

| record | endpoint or URL | read method | licence | what was taken |
|---|---|---|---|---|
| HGNC gene-symbol registry | `rest.genenames.org/search/locus_group/"protein-coding+gene"` | FULL by script (19,413 docs, `numFound` 19,413) | HGNC data are freely available for research use; the search endpoint returned no licence field, so the licence is **not stated in the record I opened** | the proteome denominator and the symbol list |
| Reactome event hierarchy, human | `reactome.org/ContentService/data/eventsHierarchy/9606` | FULL by script | CC0 | the 237 nodes under `R-HSA-5357801` Programmed Cell Death, and the 194 distinct reaction leaves |
| Reactome participants, per pathway | `/data/participants/<stId>` for the 6 route-level pathways and 2 parents | FULL by script | CC0 | route membership per gene |
| Reactome participants, per reaction | `/data/participants/<stId>` for all 194 reactions | FULL by script | CC0 | exact gene→reaction mapping, by UniProt accession |
| Reactome enhanced reaction records | `/data/query/enhanced/<stId>` for all 194 reactions | FULL by script | CC0 | each reaction's `category` (`transition` 83, `binding` 73, `omitted` 31, `dissociation` 6, `uncertain` 1), `displayName`, inputs, outputs |
| Reactome licence agreement | `reactome.org/license` | FULL (section 1 read in full; sections 3 onward SCAN) | — | the verbatim finding that section 1(c) **Data** places all Reactome data under **CC0**, the Creative Commons Public Domain Dedication, while illustrations and branding are CC BY 4.0 and software is Apache 2.0 |
| Reactome search, MCL1 | `/ContentService/search/query?query=MCL1&species=Homo sapiens` | FULL by script | CC0 | the second-measure test of the MCL1 absence (see below) |

**Nothing was behind a login or a bot check. No record asked me to do anything, and no instruction
embedded in fetched content was acted on.** Reactome returned HTTP 429 (too many requests) on 113 of the
first 195 reaction fetches; those were re-fetched one at a time with a 1.1-second gap and all succeeded,
so no row in these tables rests on a failed fetch. Every fetch's status code was checked.

## Local records used

| file | read method | what was taken |
|---|---|---|
| `C:\Temp\ffff\curated\per_gene_summary.csv` | FULL by script | the 47 base-editing panel genes |
| `assays/catalogue.json` | PART (`genes_with_score_set`, `genes_with_no_usable_rows`, `retrieved`) | the 9 genes with a held multiplexed-assay score set, of which NF2 has no usable rows |
| `aiscientist/track3-network/data/scorability.csv` (Q1) | FULL by script, 21,000 rows | `verdict`, `category`, `ref_aa`, `alt_aa`, `position`, `cell_line`, `mean_lfc` |
| `aiscientist/track3-network/data/cell_line_switch.csv` (Q2) | FULL, 5 rows read by eye | `p53_route_permitted`, `bax_bak_route_permitted`, `switch_rests_on` |
| `PROTO5-SPEC.md` section 2 | FULL | the seven-item evidence menu |
| `analysis/codon_reach.py` | run, output FULL | the 26-of-380 single-nucleotide reach, re-derived independently in this unit and matching |
| `DECISIONS.md` | PART — D-015 and its addendum, D-016, D-017, D-018, D-020, D-036, D-040, D-043, D-044, D-045 only. Not the other 84. | the established facts the charter builds on |

## Column-by-column origin

### `T3-Q6-hgnc_protein_coding.csv` (19,413 rows)
`hgnc_id`, `symbol` — verbatim from the HGNC search response. `locus_group_queried` — the query string,
recorded so the denominator carries its measure. **Cannot support**: a claim about how many human
proteins exist. It is how many **approved HGNC symbols** have locus group "protein-coding gene" on
2026-12-02. Readthrough products, immunoglobulin and T-cell-receptor segments, and genes whose
protein-coding status is disputed are each handled by HGNC's own rules, which I did not read. A different
registry (Ensembl, RefSeq, UniProt reviewed proteome) gives a different number, usually 19,000–20,500.

### `T3-Q6-candidate_space.csv` (202 rows)
`gene_symbol_as_reactome_names_it` — the last whitespace-separated token of each UniProt reference's
`displayName`. This is **Reactome's** gene name, which is usually but not always the HGNC symbol; the
`is_hgnc_protein_coding_symbol` column records the check, and 4 of 202 fail it (`MC159L`, `NS`, `ORF71`,
`RIR1` — viral proteins). `reactome_pcd_route_classes` — which of the six route-level sub-pathways the
gene participates in, by exact UniProt accession, not by string matching. **Cannot support**: that these
202 are the genes with a route to death. They are the genes Reactome has curated into a reaction under
one branch of its hierarchy. The branch excludes ferroptosis and autophagic death entirely, and excludes
MCL1 and BCL2L2 — two canonical BCL-2-family brakes. I tested that absence a second way rather than
asserting it: Reactome's search endpoint returns MCL1 as protein `R-HSA-5661490`, whose reactions are
under STAT3-driven gene expression, so the zero is a curation boundary and not a biological claim.

### `T3-Q6-reachable_substitutions.csv` (30 rows)
`reachable_1_base` — the measure D-015 addendum used: exactly one nucleotide change per codon, that
change being C→T on the sense strand or G→A on the sense strand (which is C→T read on the antisense
strand). 26 pairs. `reachable_adjacent_tandem` — one to three **same-strand** targets in one codon,
contiguous. 29 pairs. `reachable_any_same_strand_subset` — any subset, contiguous or not. Also 29, so
adjacency makes no difference at codon scale. `observed_in_screen` and `n_measured_missense_rows` — from
`scorability.csv`, rows with `verdict == measured` and a missense category. 28 pairs observed, 13,856
rows. `codon_routes` — up to six worked examples per pair, so a reader can check one by hand.
All reach columns are **computed**; the observed columns are **observed** (strictly: observed in the
screen's own annotation of what its guides were predicted to make). **Cannot support**: that a reachable
substitution was made. Reachability is a property of the genetic code and the editor's chemistry;
occurrence needs an editing-efficiency readout, which does not exist in the source screen (D-051). Nor
can it support a claim about adenine editors or codon-level saturation libraries — only the cytosine
editors we have.

### `T3-Q6-menu_coverage.csv` (329 rows, 47 genes × 7 evidence types)
`available` — whether proto5 could return that evidence type for that gene. For `be_screen` and
`be_guide`: gene ∈ the 47 panel. For `assay:*` and `dms_region`: gene ∈ the 9 score-set genes minus NF2.
For `edit_efficiency`: **False for every gene**, because D-051 records that no editing-efficiency readout
exists in the underlying screen — a menu item specified in `PROTO5-SPEC.md` with no data behind it.
**Cannot support**: prices, or whether a purchase answers the question asked. `available` means the box
holds rows of that kind for that gene, not that the measurement is informative.

### `T3-Q6-observable_matrix.csv` (17 rows)
`separates_senescence`, `separates_differentiation`, `separates_slower_division` — **my own judgement**,
not a cited measurement, and the honest label for these three columns is *reasoned*, not *observed*. The
reasoning is physical and stated in the `physical_quantity_measured` column: barcode share is identical
across all five fates by construction, so it separates none; cytochrome c in the cytosol is specific to
mitochondrial permeabilisation, so it separates all three. `purchasable_in_proto5` — from
`PROTO5-SPEC.md` section 2, which is a fact about our own box. `strict_C4_pass` — the conjunction.
**Cannot support**: a claim that the nine non-purchasable observables would work if bought. Each has its
own failure modes (annexin V also stains some non-apoptotic membranes; a beta-galactosidase stain is
read by eye) and I did not open a primary record for any of them in this unit, so every row of the three
separation columns is **reasoned, read method NOT-OPENED on the assay literature**. If a decision rests
on one of those rows, open the assay's primary paper first.

### `data/generated_routes.csv` (233 rows) and `T3-Q6-generated_routes.csv` (identical mirror)
One row per (initiating gene, route class). `steps` — the entry arrow (gene → another UniProt participant
of its lowest-identifier reaction in that route) followed by, where the route requires p53, the
TP53→PMAIP1→BAX prefix, followed by the route's curated terminal chain. Every arrow carries the Reactome
reaction stable identifier it came from. `entry_relation_provenance` — whether the entry arrow's verb came
from Reactome's own `category` field, from a keyword in the reaction's `displayName`, or from nothing (in
which case the relation is `relation_unmapped` and C1 fails). The terminal chains' verbs are **my reading**
of the reaction names and their inputs and outputs, read FULL from the enhanced records; they are curated
by me, not extracted mechanically, and a reader should treat them as one person's reading of a curated
database.
**Cannot support**, and this is the important one: a row passing C1 is **not** a claim that the route runs
when that gene is damaged. The entry arrow says the damaged gene and its partner co-participate in a
Reactome reaction. Co-participation is not causation, and C1 is explicitly a grammar check — it tests that
each node is a molecule, not that the arrow is true. The arrow from "this residue changed" to "this step
fails" is the claim that needs a primary source per hypothesis, and no database supplies it. That is why
`C1_strict_no_blackbox_arrow` exists: 31 of 194 cell-death reactions carry Reactome's own `category =
omitted`, which is Reactome stating that the mechanism between the two named molecules is **not curated**.
A hypothesis resting on one of those arrows names its endpoints and not its mechanism.

### `T3-Q6-funnel.csv` and `T3-Q6-funnel.json`
Stage counts are **genes**, de-duplicated across route classes. `marginal_counts` and
`expected_under_independence` are computed over the 202-gene candidate space, not over 19,413, because
the gates were only evaluated on the candidate space. The five-gate product is **0 by degeneracy** (C4
passes for 0 of 202) and carries no information; the informative comparison is the four non-degenerate
gates at stage S4, where expected is 0.292 and observed is 8. `phi` is the pairwise phi coefficient; six
of the ten pairs are **undefined** because a gate is constant, and `null` in the JSON means undefined,
not zero.
**Cannot support**: any claim that the survivor count is or is not "surprising" without the phi matrix
beside it. phi(C2, C5) = +1.000 exactly, so two of the four gates are one gate, and the 27.4× excess over
independence is entirely that duplication. Collapsing them gives 1.09×.

## What this whole contribution cannot say — the section that matters

1. **It cannot say that 19,413 genes were searched for routes.** The gates were applied to 202 genes. The
   other 19,211 failed C1 **by not being in Reactome's cell-death branch**, which is a statement about
   Reactome, not about them. A gene whose damage kills a cell through a route nobody has curated is
   indistinguishable here from a gene with no route at all. The 0.96% pass rate at S1 is the coverage of
   one database, measured on one day.
2. **It cannot say no testable hypothesis exists.** It says that no hypothesis in this candidate space
   passes these five criteria, with these tables, on 2026-12-02. C4 is the binding criterion and C4 is a
   property of a seven-item menu that we wrote ourselves and can extend. A different box, or this box plus
   a transcriptome readout, would give a different number from the same candidate space without any new
   biology.
3. **It cannot say the eight surviving genes have a route to death.** It says Reactome curates them into a
   cell-death reaction, the guide library makes a reachable change in each, and at least one of our lines
   permits the route class. Whether damaging BAX at methionine 20 actually runs the intrinsic route is
   exactly what the box cannot measure — which is the finding, not a gap in the analysis.
4. **It cannot say the cell lines permit these routes, on our own evidence.** C3 passes at 100%, and every
   pass is labelled `cited (DepMap CRISPR-KO); our own screen cannot rank the lines`, which is Q2's own
   conclusion: once each line's own dynamic range is divided out, the between-line confidence intervals
   all overlap. A filter that fires on everything is not evidence; it is an unbinding criterion.
5. **It cannot distinguish death from arrest, senescence, differentiation or slower division, anywhere.**
   Nothing in this contribution does, and nothing in this box does. Every mean LFC quoted in
   `generated_routes.csv` is a barcode-share change.
6. **The mean LFC values are not fatality calls.** `C5_change_mean_lfc` is the most negative mean among a
   gene's reachable measured changes, pooled across the cell lines present for that change. It has no
   threshold applied, no confidence interval, and it is a selected extreme — the minimum of 20 to 295
   rows — so it is biased downward by selection and must never be quoted as that gene's effect size. This
   is the YAP1 trap (D-308) in a different costume: an extreme quoted without its denominator.
7. **The 26→29 substitution correction is computed, not observed.** The three added pairs (P→F, G→K, G→N)
   are observed in the screen's annotation, and the tandem mechanism is the only one that explains them,
   but I did not open the BE3 or BE4 primary papers in this unit to confirm that rat APOBEC1 converts
   adjacent cytosines in one window at a stated rate. That read is Q1's job and is listed there. The
   correction's direction is safe; its mechanism is **reasoned from the genetic code plus the data**, read
   method NOT-OPENED on the editor papers.
8. **It cannot be scored.** Nothing here is a predictor, so there is no MCC and no comparison against the
   +0.091 baseline or the pooled ceiling. Presenting a funnel count as a result in those units
   would be the tenth retraction. (A note on that ceiling, which changed while this unit was running:
   this task's brief gave it as +0.441 pooled, and commit `675fd99`, landed 2026-12-02 07:12 UTC by a
   sibling session, supersedes it with **+0.7578 measured from a true replicate** rather than estimated.
   Nothing in Q6 rests on either number — Q6 produces no score — but any later document quoting +0.441
   should check that commit first.)
9. **One zero in this work is load-bearing and should be attacked next.** "0 of 17 observables" is the
   claim the whole deliverable rests on, and I tested it only one way — by reading our own menu. The
   second test it deserves is to ask what a reader of the BroadBox sandbox code would find: whether a
   custom oracle could expose a derived observable we have not listed, for instance a per-line contrast
   pre-computed into the public text. I did not open `public.py`. Until someone does, treat the zero as
   measured against `PROTO5-SPEC.md` section 2 and nothing wider.
