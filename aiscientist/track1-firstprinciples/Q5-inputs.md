# Q5 — inputs: where every column came from, how it was read, and what it cannot support

Companion to `Q5-abstain.csv`, `Q5-disorder_mobidb.csv`, `Q5-disorder_check.csv`,
`Q5-abstain_curve.csv`, `Q5-abstain_per_gene.csv`, `Q5-abstain_witnesses.csv`,
`Q5-abstain_numbers.json`. Track 1, queen 5, 2026-12-02.

Read methods: **FULL** whole record read; **PART** named sections; **ABSTRACT** abstract only;
**NOT-OPENED** could not be opened and nothing taken from it. A computed column is marked
**COMPUTED**. A predicted structure is marked **PREDICTED**, every time.

## Chain of custody — and the one input that is a retelling of another

| # | input | what it is | read | depends on |
|---|---|---|---|---|
| I1 | `features/residue_features.csv` | 21,900 rows, 3,658 distinct changes × 6 (editor, cell line); 19,578 missense after dropping stop-gains | FULL by computation | the Hanna 2021 base-editing screen; our own chemistry scales |
| I2 | `features/residue_annotation.csv` | 31,272 rows, one per residue of 47 genes; AlphaFold RSA, pLDDT, phi, psi, the residue-identity check, the canonical flag | FULL by computation | I4, AlphaFold DB (PREDICTED) |
| I3 | `features/reference_sequences.json` | the authoritative sequence each gene's screen positions count along, with the isoform id and the canonical length | FULL | UniProt, Ensembl |
| I4 | `features/baseline_results.json` `_meta` | the fatal cut per (editor, cell line): 5th percentile of non-targeting control guides | FULL | `C:\Temp\ffff\curated\guide_lfc.csv` — **not re-read here**, so this is a **retelling** of the screen file, one step removed. If that percentile were recomputed differently, every label in this build moves with it |
| I5 | MobiDB records, 47 accessions | per-residue disorder predictions, curated disorder, PDB observed/missing, canonical sequence and length | FULL (machine-read JSON) | MobiDB 5.x; DisProt/IDEAL; the PDB |
| I6 | `features/baseline.py` `score_physics` | the predictor whose score the abstention channel gates | FULL (lines 88–131), **reimplemented** in `Q5-build_abstain.py` | I1, I2 |
| I7 | Tunyasuvunakool et al. 2021 | the pLDDT bands and the pLDDT-as-disorder-predictor result | FULL via PubMed Central PMC8387240 | — |
| I8 | Jumper et al. 2021 | what pLDDT is: an estimate of backbone lDDT-Cα | FULL via PMC8371605 | — |
| I9 | Necci et al. 2017 | what MobiDB-lite is | **ABSTRACT** | — |
| I10 | Chow 1970, the reject option | prior art for a three-valued output | **NOT-OPENED** (IEEE paywall) | — |

**The retelling, named as Lens 2 requires.** I4 is not an independent witness to the screen: it is
a summary statistic of the same guide table that produced I1's `lfc_mean`. The label and the
predictor's inputs therefore share an upstream file, and the fatal cut I use is the one
`features/baseline.py` chose. Two consequences. (1) My reproduction of the baseline at +0.0879
against the recorded +0.091 is **one estimate, not two** (D-034). (2) I did not sweep the control
percentile, so every number in `Q5-abstain.md` is conditional on 5.0 and would move with it.

**The second retelling, inherited.** `approx_secondary_structure` (used by `score_physics` for the
proline-introduced branch only, which fires on 0 missense rows here) is computed from phi and psi
by a two-box rule in `features/annotate.py` lines 160–175. It is phi and psi under another name,
per the Track 1 king's FULL read of that file. It is not used as a witness anywhere in Q5.

## `Q5-abstain.csv` — 19,578 rows, one per missense (gene, position, ref→alt, editor, cell line)

| column | source | read / status | what it cannot support |
|---|---|---|---|
| `gene`, `position`, `ref_aa`, `alt_aa`, `editor`, `cell_line` | I1 | FULL | `position` is in SCREEN numbering, not canonical. Never join on gene+position alone |
| `uniprot_accession` | I1 | FULL | the bare accession. For the four D-300 genes it is **not** the sequence the screen counts along |
| `screen_sequence_id` | I1 / I3 | FULL | this is the authoritative key |
| `canonical_position` | I1 | COMPUTED upstream, verified 3,545/3,545 (D-300) | empty for 96 PELP1 rows, which have no canonical counterpart |
| `screen_numbering_is_canonical` | I2 | FULL | a flag, not a check. It records a decision made upstream |
| `plddt` | I2, AlphaFold DB | **PREDICTED** | a **backbone** confidence. It says nothing reliable about side-chain placement, which is where packing and salt-bridge arguments live |
| `rsa` | I2, computed from the PREDICTED model | COMPUTED + PREDICTED | burial of a predicted monomer. Says nothing about burial in a complex |
| `phi_deg`, `psi_deg` | I2, from the PREDICTED model | PREDICTED | inside a disordered stretch these describe one frame of an ensemble, not a conformation. Carried for Q1's use, not gated on here |
| `structure_residue_matches_ref_aa` | I2 | COMPUTED | fires on **0 rows that have a model**. It cannot fire where there is no model, and a one-position shift onto the same residue type passes by chance |
| `annotation_usable` | I1 | COMPUTED upstream | identical row set to `no_structure_model` on this panel — one fact, not two |
| `mobidb_lite_disordered` | I5, `prediction-disorder-mobidb_lite.regions` | database FULL; method ABSTRACT | a **prediction** from sequence by 8 tools. Correlated with pLDDT at phi +0.666, so not an independent witness |
| `mobidb_lite_score` | I5, same field's per-residue `scores` | FULL where `len(scores) == length` | the fraction of the 8 predictors calling disorder, as MobiDB reports it. Not calibrated by us |
| `curated_disordered` | I5, `curated-disorder-priority` | FULL | **measured** disorder where it exists. Absence means "not curated", not "ordered" — a source with no entry for a residue is silent on it |
| `pdb_observed` | I5, `derived-observed-th_90` | FULL | observed in a deposited structure. Carried, not gated on |
| `pdb_missing` | I5, `derived-missing_residues-priority` | FULL | in the sequence but unobserved in deposited structures: evidence of flexibility, also of crystallisation choices. Carried, not gated on |
| `mobidb_lite_disordered_IF_UNSHIFTED` | I5 looked up by **screen** position | COMPUTED, **deliberately wrong** | exists only to measure the damage the accession assertion prevents: it differs for 384 of 2,634 rows of the four D-300 genes. Never use it as data |
| `n_guides` | I1 | FULL | carried for audit. **Not used in any gate**, on purpose — D-051 showed "fatal iff one guide" scores MCC +0.8662 with zero false positives, a fact about guide counts and no biology |
| `lfc_mean` | I1 | FULL | one-sided (D-045): a near-zero value is ambiguous between tolerated and never edited, at an editing-failure rate of roughly a third |
| `in_proto5_target_gene` | COMPUTED | — | True for BRCA1, HNRNPU, MED12. Rows with True are present in the file and **excluded from every score** |
| `abstain_reasons` | COMPUTED | — | a semicolon-joined list, so any operating point can be re-derived without re-running. Several reasons may name one fact; see the overlap matrix in `Q5-abstain_numbers.json` |
| `n_abstain_reasons` | COMPUTED | — | a count of reason strings, **not** a confidence. Three of the strings are the same 2,070 rows |
| `physics_score` | I6, reimplemented | COMPUTED | the measured +0.091 baseline's score, missense branch. Not a probability and not calibrated |
| `speak_default` | COMPUTED | — | the pLDDT-70 + disorder + rule-class setting. The **recommended** setting is different: drop the rule-class gate (`Q5-abstain.md`) |

## `Q5-disorder_mobidb.csv` — 19,801 rows, keyed (accession, CANONICAL position)

One row per residue that any witness marks. Residues no witness marks are absent, so an absent row
means "ordered and unobserved", which is the default and not a measurement.

| column | MobiDB field |
|---|---|
| `mobidb_lite_disordered` | `prediction-disorder-mobidb_lite` |
| `mobidb_lite_score` | the same field's per-residue `scores` |
| `curated_disordered` | `curated-disorder-priority` |
| `pdb_missing` | `derived-missing_residues-priority` |
| `pdb_observed` | `derived-observed-th_90` |

**Keyed on canonical position on purpose.** MobiDB holds one record per canonical accession. For
BRCA1, HNRNPU, NF1 and PELP1 the screen counts along a different isoform, so a lookup by screen
position is shifted by −21, +19, +21 and −50 residues respectively.

## `Q5-disorder_check.csv` — the authentication table, 47 rows

Compares, per gene: the screen sequence id and length, our recorded UniProt canonical length, and
the length of the MobiDB record actually fetched. **47 of 47 MobiDB lengths match our recorded
canonical length** (0 mismatches), which authenticates the mapping. The four non-canonical genes
are listed with their shift. **What this check does not cover:** equal lengths do not prove equal
sequences — an internal substitution leaves the length untouched — and it says nothing about
whether the AlphaFold model we hold is of the same isoform. NF1 is the live example: its model is
recorded as `AF-P21359-5-F1` while the screen counts along `P21359-2`.

## Numbers nobody should quote from here

- Any `*_subset_only_FLATTERING` column. It scores only the rows the skill speaks about, with the
  budget recomputed inside the subset, so it is not comparable with an all-rows score.
- `mean_mcc_all_defined_groups` on its own. Abstention silences 12 of 105 scorable groups, so the
  basket differs between variants. Use `mean_mcc_paired_basket` with
  `mean_mcc_baseline_SAME_paired_basket` beside it.
- The +0.441 ceiling as this subset's ceiling. It was measured panel-wide (D-030/D-307); per
  HIERARCHY.md rule 4 a ceiling is per box and this subset's own has not been measured.

## Reproducing this

```
python -P aiscientist/track1-firstprinciples/Q5-fetch_disorder.py C:\Temp\ffff-track1\mobidb
python -P aiscientist/track1-firstprinciples/Q5-build_abstain.py
python -P aiscientist/track1-firstprinciples/Q5-variants.py
```

The MobiDB records are re-fetched by
`aiscientist/track1-firstprinciples/Q5-fetch_mobidb.py <outdir> <accession list>`, with the
accession list at `C:\Temp\ffff-track1\accessions.txt`: 47 files, ~1.2 MB, written **outside** the
repository because D: has under 4 GB free. It skips any file already present, so an interrupted
fetch resumes. Downloads are untrusted input: the data
sit in their own directory, the scripts live in the repository, the path is passed as an argument,
and every run uses `python -P` so that nothing in the data directory can be imported.
