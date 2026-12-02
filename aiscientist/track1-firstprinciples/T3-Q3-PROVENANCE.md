# T3-Q3-PROVENANCE.md — where every column came from, and what it cannot support

Track 3, Queen 3, 2026-12-02. Companion to the four comma-separated-value tables and the 18 route
files. Read this before using a number from any of them.

Everything was produced in one session, by one agent, from the sources listed in
`T3-Q3-sources.csv`. No external record was opened other than PubMed (search and metadata, plus
one PubMed Central full text) and five Cellosaurus pages. Nothing was read from the test box's
`private/`, and nothing here was tuned against `ffff-proto5`.

## Read-method vocabulary, used in every table

| tag | what it means |
|---|---|
| `FULL` | the whole record was read |
| `PART` | named sections were read; the rest was not |
| `ABSTRACT` | the PubMed record's title and abstract were read. The full text was **not** opened |
| `NOT-OPENED` | only the existence and citation are known, usually from a title search |
| `OWN-REASONING` | not a literature claim: this project's own arithmetic, labelled as such |

Verbatim quotation appears only from `FULL` and `PART` sources, with the section named.

## How the citations were checked, and why that mattered

Every PubMed identifier in these tables was retrieved on 2026-12-02 and the **returned title was
checked against the claim it is attached to**. This caught three errors that would otherwise have
entered the bank from memory:

- The identifier recalled for "Slee 1999, ordering the caspase cascade" pointed at a 1999 paper on
  urokinase receptor and tumour dormancy. The correct record is PubMed 9922454.
- The identifier recalled for "Kluck 1997, cytochrome c release" pointed at Yang J et al. 1997,
  a different (and still usable) primary record for the same arrow. The bank cites what was
  actually retrieved, under its real first author.
- The paper usually cited as "Doll 2017, ACSL4 dictates ferroptosis sensitivity" came back as
  Kagan VE et al. 2017, with Doll as a middle author. The bank cites Kagan and names the
  confusion in the read note.

**The generalisable lesson**, and it is the reason the project has a read-method rule at all: a
citation recalled from memory is a *guess with a formatting convention*. Three of about forty were
wrong, which is roughly one in thirteen. A bank of 62 arrows built without checking would be
expected to carry four or five wrong attributions, each of which looks exactly as authoritative as
a right one.

## `T3-Q3-sources.csv`

One row per source record cited by a route file.

| column | where it came from |
|---|---|
| `source_key` | the key in the builder's `SOURCES` registry. `none_opened` is the explicit marker for an unsourced arrow |
| `type` | assigned by this curation: `primary_research`, `consensus_nomenclature`, `database_record`, `project_measurement`, `project_reasoning`, `absent` |
| `read_method` | as above. **Inherited by every arrow from its source by construction**, so no citation in this bank can appear without how it was read |
| `pmid`, `doi` | from the PubMed record retrieved on 2026-12-02. Blank where the record has none or where metadata was not retrieved |
| `url` | Cellosaurus page addresses only |
| `citation` | typed from the retrieved record's own title, journal, year, volume and pages |
| `read_note` | what was actually read, **and the biological system** (species, cell type). This column is the one to read before believing a row |
| `used_by_routes` | computed by the builder from the route files |

What it cannot support: it is not a literature review. Each arrow has **one** source, chosen
because it is the record that first established the step or the record that states it most
directly. Where two records are listed for one mechanism (PUMA and NOXA; RIPK3 and MLKL), they are
**not independent witnesses of the same fact** — they are successive papers in one programme,
built on each other's methods. By this project's standing rule, two agreeing estimates built the
same way are one estimate.

## `T3-Q3-nccd2018-vocabulary.csv` — prespecified test (a)

| column | where it came from |
|---|---|
| `nccd2018_term` | typed verbatim from "Box 1 Operational definitions" of Galluzzi L et al., *Cell Death and Differentiation* 2018;25:486–541 (PubMed 29362479, [DOI](https://doi.org/10.1038/s41418-017-0012-4)), retrieved as PubMed Central full text and read PART |
| `nccd_classification` | the **vocabulary's own** classification, not ours: `rcd`, `rcd_variant`, `rcd_instance`, `not_regulated`, `explicitly_not_rcd`, `definition`, `not_a_death_mode` |
| `our_route_id` | our mapping, assigned by this curation |
| `coverage` | computed by the builder: `curated`, `definition_only`, `registered_not_a_modality`, `ours_only` |
| `note` | why a term is registered rather than curated |
| `source`, `read_method` | the single source above, for every row |

Measures to state with the counts: **15 of 15** regulated-death modalities have a file; **3** of
those files are definition-only; **7** were absent from the brief's required set.

What it cannot support: the denominator is one committee's list in one year. It says nothing about
whether our arrows are right, which record is best for each, or whether a route runs in our cells.
Three rows at the end of the table run the test backwards — differentiation, dividing more slowly
and the p53 arrest/death split have **no entry in the vocabulary at all**, because a cell-death
vocabulary has no field for a cell that does not die. Absence there is silence, not evidence.

## `T3-Q3-lookalike-audit.csv` — prespecified test (b)

| column | where it came from |
|---|---|
| `route_id`, `route_name`, `is_death`, `definition_only` | the route files |
| `n_steps`, `n_steps_unsourced` | counted by the builder |
| `names_distinguishing_observable` | computed: true when `distinguishing_observable_from_lookalikes` is non-empty and does not begin "none" |
| `observable_purchasable_in_box` | **our judgement, applied against a frozen list**: the thirteen menu keys read from `starter/sandboxes/ffff-proto5/public.py` on 2026-12-02 (`PRICES`, `BASE_EDITING`, `WHOLE_POSITION` and the `cost()` docstring, read by grep — not the whole file) |
| `box_menu_item` | the exact key when purchasable; empty for all 18 rows |
| `indirect_test_in_box_exists` | computed from the route's `indirect_test_in_box` text |
| `panel_nodes_measured`, `n_panel_nodes` | our route assignment over the panel gene list |

Headline: **18 of 18 routes name an observable; 0 of 18 can buy it; 5 of 18 have an indirect
test.**

What it cannot support: the zero is a property of the menu, not of biology. It would change the
moment the box sold a cell-state readout, and `0 of 18` must always be quoted with "against the
thirteen-item menu as implemented on 2026-12-02". It also audits the *bank*, not an agent: it does
not show the named observables would in fact separate these routes in HAP1, MELJUSO, OVCAR8, HA1E
or A375, where none has been run.

## `T3-Q3-panel-node-coverage.csv`

| column | where it came from |
|---|---|
| `panel_nodes` | **our assignment** of gene symbols to routes, by known biochemical role |
| `n_panel_total` = 47 | the gene column of `C:\Temp\ffff\curated\per_gene_summary.csv`, read FULL by script, 47 rows |
| `frac_of_panel` | computed: `n_panel_nodes / 47` |
| `measure` | the measure, restated in every row so it cannot be separated from the number |

What it cannot support, and this is the row most likely to be misread: **the assignment is a
hypothesis about which route a gene could modify, not a measurement that it does.** No record read
in this unit links TFRC or STEAP3 to ferroptosis; they are in the ferroptosis row because they are
iron-handling proteins. SOX10, PAX8, FOXA2 and ARNT are in the differentiation row because they
are lineage transcription factors, not because any experiment here shows that damaging them causes
differentiation. A reader who takes `frac_of_panel` as "the fraction of the instrument that
measures this route" has over-read it by a wide margin.

Also: a zero in this table is **"0 of 47 by exact gene-symbol membership in the panel list"**. It
is not a statement that the route is irrelevant. Most routes are *downstream* of the damaged
protein, so the normal and expected case is a real route with none of its own genes in the panel.

## The route files

Generated by `T3-Q3-build_route_bank.py`; the script is the editable source. Each file carries the
menu as implemented at curation time (`box_menu_at_curation`), so a later menu change is visible
rather than silent. Field-by-field documentation is in `T3-Q3-SCHEMA.md`.

Two arrows carry `source_key = none_opened` and are counted in `n_steps_unsourced`: R02.S1b
(TRAIL binding TNFRSF10A/B) and R05.S4 (phospho-MLKL rupturing the plasma membrane). Both are
textbook; neither is curated.

## What the whole set cannot support, in one place

1. **No arrow was verified in any of our five cell lines.** Every primary record is from a
   different system; the read notes name them one by one.
2. **No mechanism in this bank can be graded by our oracle.** The log fold change table has no
   information about which death route was taken (D-018), so there is no Matthews correlation
   coefficient here and there should not be.
3. **The p53 cell-line switch rests on genotype, not function**, for all five lines, and on a
   two-step inference over two unread papers for HA1E.
4. **Three records that carry weight were never opened**: Kobayashi 2004 (CUL3–KEAP1–NFE2L2),
   Lane 1979 and Mietz 1992 (SV40 large T antigen and p53).
5. **Forty of fifty sources are abstracts.** Where a number or a direction matters, open the paper
   before you rely on it.
