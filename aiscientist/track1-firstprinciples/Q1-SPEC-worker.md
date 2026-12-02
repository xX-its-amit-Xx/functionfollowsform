# Q1 → worker SPEC: the runtime layer Track 2 is allowed to build on

Written for someone who did not do the probing. Everything here is settled by measurement recorded
in `Q1-runnable.json` and `Q1-panel-runtime.csv`; the reasoning is in
`aiscientist/track2-evolutionary/RUNTIME-VERDICT.md`. Three modules, in dependency order. Build them
in order; each has an acceptance test that does not need the next one.

Repository root below is `D:\Users\ashenoy00000\.antigravity-ide\functionfollowsform`. All bulk data
goes to `C:\Temp\ffff-track2\` because D: has 3.8 GiB free; only small derived files enter the repo.
Check the resource guard
(`powershell -NoProfile -File D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1`)
before each module and stop on HALT.

---

## Module 1 — DO NOT BUILD IT. Queen 2 has already built it. Read this before writing any code.

While this probe was running, Queen 2 of this track built the alignment layer and authenticated it:
`aiscientist/track2-evolutionary/authenticate_msa.py`, `alignment_depth.csv`,
`alignment_sources.md`, `authentication_record.json`, plus
`aiscientist/track1-firstprinciples/Q2-fetch_compara.py` and `Q2-resolve_ensembl_ids.py`. Their
record resolves **47 of 47** genes, all PASS, and their authentication record reports **0 failures**.

**Use their files. Do not re-fetch Compara.** The specification below is kept only as the
*acceptance test* for what they built and as the record of one method correction this probe is the
source of. If a worker builds a second fetcher, the project ends up with two alignment layers built
the same way, which `HIERARCHY.md` and D-034 name as one estimate wearing two coats.

**The one thing this probe contributes to that module, and it is a correction to its own method:**
*query Ensembl Compara by Ensembl gene identifier, not by gene symbol.* The probe used
`/homology/symbol/human/{GENE}` for all 47 genes and SNRPD1 silently returned **SNRPD2, a
paralogous Sm protein** — HTTP 200, a plausible 118-residue human row, and a one-residue length
delta that looks like a trivial isoform difference. Q2 found the same thing and repaired it by
resolving the symbol to an Ensembl gene id first; their final table uses symbol for 44 genes and
Ensembl gene id for 3. A symbol lookup that returns the wrong gene with a 200 and no warning is the
worst class of failure in this project, because nothing downstream can detect it.

**Acceptance test for the existing module** (run it; do not rebuild it):

```
python aiscientist/track2-evolutionary/authenticate_msa.py
```

Expect `authentication_record.json` with `passed: true` and `n_failures: 0`. Then check that the
human row of every alignment, with gaps removed, equals
`features/reference_sequences.json[gene].sequence` exactly, and that the eight genes whose Compara
symbol lookup does **not** match (BRCA1 −21, FOXA2 +6, HNRNPU +19, KRAS −1, NF1 +21, PELP1 −50,
SNRPD1 −1, STEAP3 +10) are each either re-keyed or explicitly excluded, with the reason recorded per
gene. **If a different set of genes fails, something changed upstream: stop and report, do not adapt
the code to the new set.**

The rest of this section is the original specification, retained so the acceptance criteria are
explicit.

**Purpose.** Pull one orthologue alignment per panel gene, and refuse to hand on any alignment whose
human row does not correspond, residue for residue, to the sequence our screen's positions count
along.

**Inputs**
- `features/reference_sequences.json` — the authoritative per-gene sequence. Key `genes.<GENE>` with
  fields `sequence`, `length`, `sequence_id`, `is_canonical`.
- Ensembl REST, one GET per gene. **Resolve the symbol to an Ensembl gene id first** and then call
  `https://rest.ensembl.org/homology/id/human/{ENSG}?type=orthologues;sequence=protein;aligned=1;content-type=application/json`.
  The symbol endpoint `/homology/symbol/human/{GENE}` is what this probe used and it returned the
  wrong gene for SNRPD1 with an HTTP 200. Runtime measured with the symbol endpoint: 47 of 47
  answered HTTP 200, 279 s total with a 0.35 s delay between calls, 21.0 MB; the gene-id endpoint
  costs one extra lookup per gene and should be budgeted at the same order.
  Use a 0.35 s delay, a 180 s timeout, and three retries with backoff on 429, 500, 502, 503 and 504.

**Outputs**
- `C:\Temp\ffff-track2\msa\compara_{GENE}.json` — the raw payload, cached. Never refetch when present
  unless `--refresh`.
- `C:\Temp\ffff-track2\msa\compara_{GENE}.aln.tsv` — one row per sequence, columns
  `species`, `target_protein_id`, `aligned_sequence`. The **first** row is the human row.
- `aiscientist/skills/evo_align/align_manifest.csv` — one row per gene with, at minimum:
  `gene`, `n_rows`, `n_one_to_one`, `n_distinct_species`, `align_columns`, `human_row_gaps`,
  `human_row_ungapped_len`, `our_reference_length_aa`, `authenticated` (bool),
  `authentication_failure_reason`, `column_to_residue_map_path`.
- `C:\Temp\ffff-track2\msa\colmap_{GENE}.json` — `{"col_to_res": [...], "res_to_col": [...]}`,
  zero-based column index to one-based residue number of **our** reference, `null` where the human
  row has a gap.

**The rule, exactly.** For each gene, take `data[0].homologies[0].source.align_seq`, strip `-`, and
compare to `features/reference_sequences.json[gene].sequence` with `==`.
- Equal → `authenticated = True`. Build `col_to_res` by walking the human row: each non-gap column
  gets the next residue number starting at 1; each gap column gets `null`.
- Not equal → `authenticated = False`, with the reason recorded, **and the gene is excluded from
  every downstream statistic until a human resolves it.** Do not shift, do not trim, do not guess an
  offset. A constant offset means a different start or stop; a position-dependent offset means an
  internal insertion or deletion and no constant shift can repair it (D-300's method note).

**Expected result, so a deviation is visible.** With the **symbol** endpoint, 39 of 47 authenticate
and 8 do not (deltas above). With Q2's **gene-id** resolution, 47 of 47 resolve and their
authentication record reports 0 failures. 19 genes have gaps in the human row, so about 40% of the
panel genuinely needs the column map. Of the 8 symbol-endpoint failures, four are D-300's known
isoforms (BRCA1, HNRNPU, NF1, PELP1), three were found by Q2 as new relative to D-300 because
Ensembl's representative protein differs from UniProt's canonical (FOXA2, STEAP3, KRAS — KRAS
because Compara returns the KRAS4B splice form), and one, SNRPD1, is the wrong gene entirely.

**Failure modes to handle explicitly**
- `data` empty or `homologies` empty → `authenticated = False`, reason `no_homologies`. Never write
  an empty alignment file.
- HTTP 503 → retry with backoff; after three failures write `authenticated = False`, reason
  `http_503_after_retries`. **A service error is never recorded as a biological zero.**
- A gene symbol Ensembl does not resolve → reason `symbol_unresolved`. Do not substitute an
  accession-based lookup silently.
- `n_one_to_one` must be written as what it is: a row count. **Do not call it alignment depth** — 150
  vertebrate orthologues are not 150 independent observations, because closely related species are
  nearly one sequence repeated. The effective number of sequences after down-weighting is a separate
  quantity and this module does not compute it.

---

## Module 2 — `aiscientist/skills/evo_align/pfam_coverage.py`

**Purpose.** Record, per gene and per residue, whether a Pfam domain alignment exists at all, so that
the places where a family-based witness is silent are visible rather than imputed.

**Inputs**
- `features/reference_sequences.json`.
- InterPro API: `https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{ACC}?page_size=100`
  with `ACC` = `sequence_id.split("-")[0]`. **Skip and record** any gene whose `sequence_id` starts
  with `ENSP` (PELP1): this endpoint takes UniProt accessions only.
- Seed alignments only: `https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/{PFAM}/?annotation=alignment:seed&download`
  (gzipped Stockholm format).

**Outputs**
- `aiscientist/skills/evo_align/pfam_coverage.csv`: `gene`, `uniprot_acc_queried`, `http_status`,
  `n_pfam_entries`, `pfam_accessions` (semicolon-joined), `residues_in_a_domain`,
  `frac_in_a_domain`, `note`.
- `aiscientist/skills/evo_align/pfam_residue_mask.csv`: `gene`, `residue`, `in_pfam_domain` (0/1),
  `pfam_accession` (first covering entry, or empty).
- `C:\Temp\ffff-track2\msa\pfam_{PFAM}_seed.sto` — cached seed alignments.

**The rule.** `residues_in_a_domain` is the size of the **union** of all
`results[].proteins[].entry_protein_locations[].fragments[]` spans, inclusive of both endpoints, so
two overlapping domains are counted once. `frac_in_a_domain = residues_in_a_domain / length`.

**Hard constraint: never fetch a `full` alignment without checking its size first.** Measured:
PF00071 seed is 60 rows, 229 columns, 19,415 bytes, 0.51 s; PF00071 **full** is 286,391 rows and
660,056,377 bytes uncompressed; PF00001 full is 366,231 rows and 1,310,296,295 bytes. Full
alignments are unbounded and C: has 24.8 GiB free shared with other sessions. Use seed; if a full
alignment is ever needed, HEAD it, abort above 50 MB gzipped, and stream rather than hold it in
memory.

**Expected result.** 45 of 47 answer, median `frac_in_a_domain` 0.5365, 19 genes below 0.5, lowest
SF3B1 0.1503 and YAP1 0.1508, highest PMAIP1 1.0. PELP1 skipped; SNRPD1 returned 503 three times.
`note` must distinguish `skipped_no_uniprot_acc`, `http_error`, and a genuine `zero_domains`
(HTTP 204 with an empty result). **Writing 0.0 for a 503 is a bug, not a conservative default.**

---

## Module 3 — `aiscientist/skills/plm_witness/plm_abstention_witness.py`

**Purpose.** The **only** admitted use of a protein language model in this project: an independent
second witness on the **abstention** decision. It returns one bit per position and never a score
that enters a fit.

**Why it is restricted to that.** Adding an ESM-2 150M log-likelihood ratio as a feature to a fitted
rule has already been tried here and lost: hill-climbing went +0.341 to +0.321 Matthews correlation
coefficient (a change of −0.055, interval −0.080 to −0.030) and an interpolation grid +0.357 to
+0.361 against a v4 reference of +0.376, with leave-one-gene-out over 13 other scoreable genes
reproducing the loss and the diagnosis that the richer search "overfits the two training proteins and
loses on the third" (`DECISIONS.md` D-053, read FULL). The probe's finding that the model runs fast
does not touch that result. **A worker who adds a continuous PLM score to a fitted rule has
reproduced a known failure.**

**Inputs**
- `features/reference_sequences.json`.
- `facebook/esm2_t30_150M_UR50D` through `transformers`, with `HF_HOME=C:\Temp\ffff-track2\hf`
  (already populated: 568 MB). `torch.set_num_threads(2)`.
- `aiscientist/skills/evo_align/align_manifest.csv` and the column maps from Module 1, for the
  alignment side of the comparison.

**Constants, fixed before any label is seen, and swept with published values — never tuned on our
screen.** `WINDOW = 1022`, `OVERLAP = 256`, `assignment = nearest-window-centre`,
`PREDICTABILITY_QUANTILE = 0.5` (the model is a witness for "constrained" on the half of positions
whose wild-type log probability is above the per-protein median). Sweep each over at least
`WINDOW ∈ {512, 1022}`, `OVERLAP ∈ {128, 256, 512}`, `QUANTILE ∈ {0.33, 0.5, 0.66}` and publish the
table. If a conclusion changes across the sweep, the conclusion is the sweep, not one cell of it.

**The rule, exactly.**
1. For each gene, run ESM-2 150M over the sequence in `WINDOW`-residue windows stepping
   `WINDOW − OVERLAP`. For each position assign the value from the window whose centre is nearest.
2. Per position compute `wt_logprob` = the natural-log softmax probability of the wild-type residue
   at that position. **Record in the output that this is an unmasked single-pass value, not a masked
   marginal** — the model sees the residue it is scoring.
3. `plm_calls_constrained = wt_logprob >= quantile(wt_logprob, PREDICTABILITY_QUANTILE)` within that
   protein. One bit. **Nothing else from the model leaves this module.**
4. Join to the alignment's own depth per position. Emit the three-way agreement:
   `both_speak`, `alignment_only`, `plm_only`, `neither`.
5. The abstention rule Track 2 consumes: **abstain where the alignment is shallow AND the PLM does
   not call the position constrained.** Where they disagree, abstain and record which witness
   objected.

**Outputs**
- `aiscientist/skills/plm_witness/plm_bits.csv`: `gene`, `residue`, `wt_aa`,
  `plm_calls_constrained` (0/1), `window_used`, `n_windows`, `quantity` (constant string
  `unmasked_single_pass_wt_logprob`), `window_const`, `overlap_const`, `quantile_const`.
- `aiscientist/skills/plm_witness/plm_witness_sweep.csv`: one row per constant combination with the
  abstention fraction and the agreement counts.
- `aiscientist/skills/plm_witness/NOTES.md`: the D-053 restriction, restated, plus which box the
  module was developed on (`ffff-val`, never `ffff-proto5`).

**Budget, measured, so a slow run means a bug.** The whole 47-gene panel through ESM-2 150M windowed
is **76.7 s** and **62 forward passes**, peak **1,107 MiB**, at 2 threads. Per gene: BRCA2 3,418
residues in about 16.5 s full-length or 10.5 s windowed. A full sweep of 2 × 3 window/overlap
combinations is therefore about 8 minutes; the quantile sweep is free, because it is a threshold on
values already computed.

**Failure modes**
- A length above 1,022 run full-length instead of windowed is **not** an error the code will raise —
  rotary position embeddings let ESM-2 extrapolate silently. It is a correctness bug, and the probe
  measured its size: full-length against windowed agrees at Spearman 0.949 for MED12 (2,177
  residues), 0.925 for NF1 (2,818) and 0.852 for BRCA2 (3,418), with the top decile of
  most-improbable positions overlapping only 0.724 on BRCA2. **Assert `n_tokens <= 1024` on every
  forward pass.**
- Out of memory: cannot happen at these sizes (peak 1.28 GiB at 3,418 residues full-length), so an
  out-of-memory error means something else is wrong — check the guard and the thread count.
- **Do not treat the PLM and a UniRef-derived alignment as two independent witnesses.** ESM-2 was
  trained on UniRef; their agreement is largely one estimate wearing two coats (`HIERARCHY.md`;
  D-034). The independence that is real is PLM-against-our-screen. Compara orthologues are the
  better alignment side of the comparison for this reason.

---

## Explicitly NOT in scope for the worker, with the reason

- **No precomputed table is to be downloaded without a human deciding.** AlphaMissense is reachable
  and fits (1.124 GiB canonical, 2.29 GiB isoform) but its licence contradicts itself — the Zenodo
  metadata field says `cc-by-4.0` while the file's own header says, verbatim,
  `# Licensed under CC BY-NC-SA 4.0 license` — and at the measured 0.77 to 1.94 MiB/s each file is a
  10-to-50-minute fetch on a shared connection. Its canonical file is keyed by bare UniProt
  accession, so our four non-canonical genes are not addressable there; its isoform file is keyed by
  **Ensembl transcript id**, not UniProt isoform accession, so reaching them needs a mapping that
  does not exist yet.
- **No attempt on the ESM-1b published table or PrimateAI.** Both returned a login or authentication
  wall (HTTP 401; BaseSpace account). Stop at a wall; never work around one.
- **No CADD.** 81.47 GiB does not fit on either drive, and it is keyed by genomic coordinate.
- **No pseudolikelihood DCA above 800 residues.** Measured: L=800 ran at a 6.90 GiB peak, L=1,600 was
  killed at a 10 GiB cap, and the coupling tensor alone is 9.59 GiB at L=3,418 before gradients and
  optimiser state. A 35-gene subset is available but inherits a protein-length confound (D-038).
- **Mutual information with APC is available** (L=3,418 in 60.7 s at a 769 MiB peak) but **must be
  computed in column blocks** — the dense one-hot Gram matrix is 19.19 GiB at that length. Reuse
  `probe.py::mi_apc`, which already does this, rather than writing a dense version that works on
  HRAS and dies on BRCA2.
- **Nothing is tuned against `ffff-proto5`, and its `private/` is not read.** Every module records
  which box it was developed on.
