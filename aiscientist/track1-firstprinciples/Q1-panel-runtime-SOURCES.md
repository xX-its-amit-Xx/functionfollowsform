# Q1-panel-runtime.csv — where every column came from, and what it cannot support

47 rows, one per panel gene. Built by `Q1-build-panel-table.py` from probe records written by
`aiscientist/track2-evolutionary/runtime/probe.py` on **2026-12-02**. Nothing in this file is fitted
to any label, and no column was computed from the test box `ffff-proto5`.

**Read methods** used below, as `HIERARCHY.md` requires: **FULL** = the whole record was read;
**PART** = a named portion; **COMPUTED** = this project's own computation, not a reading;
**NOT-OPENED** = never opened, so it is not evidence.

## Column by column

| column | source | read | what it is |
|---|---|---|---|
| `gene` | `features/reference_sequences.json` | FULL (by script) | panel gene symbol |
| `our_reference_id` | same | FULL | the accession whose sequence our screen's positions count along. 43 UniProt canonical, BRCA1 `P38398-7`, HNRNPU `Q00839-2`, NF1 `P21359-2`, PELP1 `ENSP00000301396` |
| `our_reference_length_aa` | same | FULL | residues in that sequence |
| `our_reference_is_uniprot_canonical` | same | FULL | boolean, as that file records it |
| `compara_status` | Ensembl REST `/homology/symbol/human/{gene}?type=orthologues;sequence=protein;aligned=1` | FULL (JSON per gene, cached in `C:\Temp\ffff-track2\msa\compara_panel_*.json`) | HTTP status. 200 for all 47. **This is the SYMBOL endpoint and it is unsafe:** for SNRPD1 it returns SNRPD2, a paralogous Sm protein, with a 200 and no warning. Queen 2 found this and resolves symbols to Ensembl gene ids instead |
| `compara_source_ensembl_gene_id` | same | FULL | the `source.id` field. **It is an Ensembl GENE id (`ENSG...`), not a protein id** — named for what it is after the first version of this table named it wrongly |
| `compara_n_one_to_one_orthologues` | same | COMPUTED from the record | count of homologies with `type == "ortholog_one2one"` |
| `compara_n_distinct_species` | same | COMPUTED | distinct `target.species` among those |
| `compara_align_columns` | same | COMPUTED | length of the human row **including** gaps |
| `compara_human_row_gaps` | same | COMPUTED | `align_columns` minus ungapped length. Non-zero for **19 of 47** genes, which is why a column-to-residue map is mandatory |
| `compara_human_row_ungapped_len` | same | COMPUTED | the human row with gaps removed |
| `compara_row_identical_to_our_reference` | same + `reference_sequences.json` | COMPUTED | exact string equality. **True for 39 of 47** |
| `compara_length_delta_vs_ours` | same | COMPUTED | Compara minus ours, in residues; 0 where the strings are identical |
| `compara_naive_identity_over_overlap` | same | COMPUTED | **screening measure only.** Fraction of positions where the two strings carry the same letter, compared **index by index with no alignment**. A one-residue offset collapses it. Blank where the strings are identical |
| `compara_bytes`, `compara_wall_s` | measured during the request | COMPUTED | payload size and wall time for that gene |
| `pfam_status` | InterPro API `/entry/pfam/protein/uniprot/{acc}` | FULL (JSON per gene) | HTTP status. **SNRPD1 is 503 after three retries** and must not be read as "no domains"; PELP1 was never queried |
| `pfam_n_entries` | same | COMPUTED | number of Pfam entries matching that accession |
| `pfam_residues_in_a_domain` | same | COMPUTED | size of the union of all `entry_protein_locations.fragments` spans, so overlapping domains are counted once |
| `pfam_frac_in_a_domain` | same ÷ `our_reference_length_aa` | COMPUTED | median **0.5365** over the 45 answered genes; **19** are under 0.5 |
| `pfam_note` | — | COMPUTED | `no UniProt accession to query...` for PELP1, `api_error` for SNRPD1, blank otherwise |
| `esm2_150m_windowed_wall_s_measured` | `probe.py --candidate esm2-panel` | COMPUTED, **measured on all 47** | wall seconds to push that gene through ESM-2 150M in 1,022-residue windows with 256 overlap, 2 CPU threads. Panel total **76.7 s**, 62 forward passes, peak 1,107 MiB |
| `esm2_150m_n_windows_measured` | same | COMPUTED | windows actually run for that gene |
| `esm2_150m_full_length_wall_s_interpolated` | `probe.py --candidate esm2-150m` | COMPUTED, **interpolated** | a straight line through the two extreme measured points (189 aa / 0.47 s and 3,418 aa / 16.52 s): `wall_s = 0.004971·L − 0.4694`. **Six proteins were measured, not 47.** True cost is superlinear, so a chord over-reads in the middle of the range |
| `plmdca_feasible_on_this_box` | `probe.py --candidate coevolution` | COMPUTED | `length ≤ 800`, the longest pseudolikelihood DCA that completed. L=1,600 was killed at a 10 GiB cap. **True for 35 of 47** |
| `mi_apc_feasible_on_this_box` | same | COMPUTED | True for every gene: L=3,418 ran in 60.7 s at a 769 MiB peak with 256-column blocking |

## What this table cannot support

1. **It cannot say anything about accuracy.** Every number is a cost, a size, a status code or a
   string comparison. No column was compared with a lethality label, on any box.
2. **`compara_naive_identity_over_overlap` cannot diagnose a mismatch.** It is an index-by-index
   comparison with no alignment, so it answers "do these correspond at the same indices" and nothing
   else. KRAS reads 0.888 at a one-residue delta; SNRPD1 reads 0.093 at the same delta. The second is
   not therefore "a different protein" — it is not yet diagnosed at all.
3. **The eight mismatches are not all isoform problems, and this table did not discover four of
   them.** BRCA1 (−21), HNRNPU (+19), NF1 (+21) and PELP1 (−50) match the deltas `DECISIONS.md`
   D-300 describes. FOXA2 (+6), STEAP3 (+10) and KRAS (−1) are new relative to D-300 — because
   D-300 authenticated our numbering against UniProt while Compara returns the Ensembl
   representative protein — but they were **found first and independently by Queen 2 of this track**
   (`Q2-ALIGNMENT-DEPTH-SOURCES.md` §2, read PART), who also named KRAS's cause (Compara returns the
   KRAS4B splice form at 188 residues). SNRPD1 (−1) is not an isoform at all: Q2 established that
   the symbol lookup returns **SNRPD2, a paralogue**. This table's agreement with theirs is **not
   corroboration** — same endpoint, same comparison, same two sequences, one method run twice.
4. **`pfam_frac_in_a_domain` is 45 genes, not 47**, and a 503 is a property of the service. Treating
   the SNRPD1 blank as zero coverage would be exactly the kind of zero this project has been bitten
   by: a zero that belongs to the measure.
5. **`plmdca_feasible_on_this_box` is a memory verdict on a shared box at WARN**, with 2 threads and
   a 10 GiB cap set by the probe itself. A quieter machine or a smaller optimiser state would move
   the 800-residue boundary. And the 12 excluded genes are the long ones, which carry
   disproportionately many screen rows — so any result restricted to the other 35 inherits a
   protein-length confound, the exact artefact D-038 retracted nine conclusions over (length
   correlates +0.844 with the per-gene criteria that failed).
6. **Timings are one machine on one day.** 2 CPU threads, 20.4 to 25.8 GiB free of 128 GiB, 57
   sibling Claude processes, resource guard HALT then WARN. Each probe record carries its own guard
   reading before and after.
7. **`compara_n_one_to_one_orthologues` is a count of rows, not of independent evidence.** 150
   vertebrate orthologues are not 150 independent observations: closely related species are nearly
   the same sequence repeated. The number that would say how much independent evidence a column
   carries is the effective number of sequences after down-weighting near-identical rows, and **this
   table does not contain it.** Queen 2's table does, and it is sobering: median **155** sequences
   per position against a median **effective number of sequences of 6.673**, with only **26.2%** of
   positions clearing their depth threshold (`aiscientist/track2-evolutionary/alignment_depth_summary.json`,
   read FULL; their computation, not re-derived here). Anyone reading the orthologue count in this
   table as alignment depth will overestimate depth by more than an order of magnitude.
8. **`compara_source_ensembl_gene_id` cannot be assumed to be the right gene.** It is whatever the
   symbol endpoint returned. For SNRPD1 that is the paralogue's gene. Nothing in this table flags it;
   only a sequence comparison does, which is why the identity columns exist.
