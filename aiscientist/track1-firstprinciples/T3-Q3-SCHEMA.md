# T3-Q3-SCHEMA.md v1 — the shape of a route file

Track 3, Queen 3. One JSON file per route, in `T3-Q3-routes/`, named
`T3-Q3-<route_id>-<slug>.json`. The files are **generated** by `T3-Q3-build_route_bank.py`; that
script is the editable source and the JSON is the artifact. Edit the script, re-run, never
hand-edit the JSON, or the two will disagree and you will not know which is the curation.

Every abbreviation is spelled out at first use in every file, because a file is read alone.

## Top level

| field | type | meaning |
|---|---|---|
| `route_id` | string | `R01`–`R15` for routes to death, `L01`–`L03` for look-alikes that are **not** death. |
| `route_name` | string | Plain name. A look-alike says so in its own name. |
| `nccd2018_term` | string or null | The matching term in the independent controlled vocabulary (Galluzzi L et al., *Cell Death and Differentiation* 2018, Nomenclature Committee on Cell Death), or a statement that there is none. |
| `nccd2018_definition_verbatim` | string or null | The vocabulary's own words, quoted exactly, from Box 1 "Operational definitions". Quoted because that box was read in full (read method PART of the article). |
| `is_death` | true / false / `"both"` | `false` means the route removes a barcode **without killing the cell**. `"both"` means the same trigger has a death exit and a not-death exit. |
| `definition_only` | boolean | `true` when the route is in the bank for completeness against the vocabulary and **no arrow-level primary record was opened**. A definition-only route is registered, not curated, and must never be quoted as curated. |
| `summary` | string | The mechanism in plain words, down to what binds what. |
| `steps` | array | The arrows. See below. |
| `cell_line_switch` | object | One entry per cell line: HAP1, OVCAR8, MELJUSO, A375, HA1E. |
| `distinguishing_observable_from_lookalikes` | string | **The field this bank exists for**: the measurement that would separate this route from "the cell is alive and dividing more slowly". |
| `observable_purchasable_in_box` | boolean | Whether that observable is on the ffff-proto5 menu. |
| `box_menu_item` | string or null | The exact menu key when it is. |
| `indirect_test_in_box` | string | What the box *can* do that bears on the route — usually a test of whether the route is **available** in a line, never of whether a change **took** it. Starts with "None" when there is nothing. |
| `panel_nodes` | array | Gene symbols of this route that our 47-gene panel measures. |
| `cannot_say` | array | What this route file does not establish. Not a disclaimer: the most useful field here. |
| `box_menu_at_curation` | array | The 13 menu keys as implemented when the file was written, so a later menu change is visible. |
| `n_steps`, `n_steps_unsourced`, `n_steps_read_full_or_part` | integers | Counts, so a reader can see the curation's density without reading it. |

## A step (one arrow)

| field | type | meaning |
|---|---|---|
| `step_id` | string | `<route_id>.S<n>`. |
| `from_molecule` | string | The molecule or state the arrow starts at. A named molecule wherever one exists. |
| `to_molecule` | string | What it becomes or acts on. |
| `relation` | string | The verb, stated mechanically ("oligomerises into a pore", "cleaves the linker", "transcriptionally induces"), not "regulates". |
| `source` | string | Full citation. |
| `source_key` | string | Key into the script's `SOURCES` registry. `none_opened` marks an **unsourced** arrow. |
| `source_type` | string | `primary_research`, `consensus_nomenclature`, `database_record`, `project_measurement`, `project_reasoning`, `absent`. |
| `source_pmid`, `source_doi`, `source_url` | string or null | Identifiers. Every PubMed identifier here was retrieved and its returned title checked against the claim on 2026-12-02. |
| `read_method` | string | `FULL`, `PART`, `ABSTRACT`, `NOT-OPENED`, `OWN-REASONING`. **Inherited from the source by construction**, so a citation can never appear without how it was read. |
| `read_note` | string | What was actually read, and in what system (species, cell type). |
| `cell_lines_capable` | array or string | Lines that can run this step, or a pointer to `cell_line_switch`. |
| `distinguishing_observable` | string | The observable for this step alone. |
| `purchasable_in_box` | boolean | Derived: true only if `box_menu_item` is set. |
| `box_menu_item` | string or null | Exact menu key. |
| `note` | string or null | The caveat that travels with the arrow. |

## A cell_line_switch entry

`{"verdict": ..., "basis": ..., "source_key": ...}`.

`verdict` is one of: `capable`, `capable_in_principle_unmeasured`,
`capable_but_unprimed_hypothesis`, `uncertain`, `unknown`, `unknown_prior_low`,
`probably_vetoed`, `probably_vetoed_by_inference`, `vetoed`, `vetoed_by_definition`,
`not_excluded_by_derivation_but_unknown`, `probably_vetoed_in_an_attached_screen`,
`depends_on_p53_status_see_R03`, `always_available`, `plausible_unmeasured`,
`unknown_cdkn2a_null`, `unknown_immortalised`.

The distinction the vocabulary enforces: **`unknown` means no record said**, and is not a
weaker form of `vetoed`. A record with no field for p53 is silent on p53.

## Rules a route file must obey

1. Every arrow carries a source and a read method, or is explicitly `none_opened` and counted.
2. Verbatim quotation only from `FULL` or `PART` sources, with the section named.
3. The system a record was obtained in (species, cell type) is stated in `read_note` whenever it
   is not one of our five lines — which is every case in this bank.
4. A computed or assigned label says so. `panel_nodes` is **our** assignment of genes to routes;
   the gene list is the instrument's.
5. `cannot_say` is populated before the file is considered done.
