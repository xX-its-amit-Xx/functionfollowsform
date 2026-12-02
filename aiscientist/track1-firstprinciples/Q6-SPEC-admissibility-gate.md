# Q6 — SPEC: what a worker builds from this queen's research

Written 2026-12-02 by Track 2's Queen 6. A worker who did none of the research can implement this
file as written. Three deliverables: **S-A** an admissibility gate, **S-B** an isoform-safe join
guard, **S-C** the two custody tests I specified but could not run. S-B is the one with immediate
value to every track; build it first if only one gets built.

Everything here is deterministic and offline. No network call inside any skill. No read of
`starter/sandboxes/ffff-proto5/private/` — ever, by anyone.

---

## S-A — `aiscientist/skills/predictor_admissibility.py`

### Purpose
Stop a consuming agent from (a) validating a ClinVar-trained predictor against ClinVar, (b) shipping
a score whose licence forbids it, and (c) counting two scores that share an upstream input as two
independent witnesses. It answers questions about *provenance*; it computes no biology.

### Inputs
- `aiscientist/track1-firstprinciples/Q6-predictor_census.csv` — **copy it to
  `aiscientist/skills/data/predictor_census.csv` at build time** and load from there, so the skill
  is self-contained inside the box. Header, in order:
  `quote_id, name, version_examined, primary_record, record_id, read_method,
  training_set_locator, label_source_class, labels_from_clinvar_hgmd_uniprot,
  circular_against_clinvar, inherits_supervised_inputs, shares_upstream_input_with, availability,
  availability_evidence, licence_short, licence_source, licence_blocks_commercial, keyed_by,
  covers_our_4_noncanonical_isoforms, coverage_of_47_genes, admissible_for_our_validation,
  bar_reason`
  **17 data rows, 22 columns** (verified: no ragged row). Read it with `csv.DictReader`; do not add
  pandas for this.

### API
```python
call(predictor: str, benchmark: str = "base_editing_lfc", use: str = "research")
  -> dict
```
- `predictor` — matched case-insensitively against `name`, then against `quote_id`. Unknown name →
  see failure mode F1.
- `benchmark` — one of `"base_editing_lfc"` (ours), `"clinvar"`, `"hgmd"`, `"dms"`, `"unknown"`.
- `use` — `"research"` or `"deliverable"` (a deliverable is anything we ship or publish).

Returns exactly these keys:
```python
{
 "predictor":        str,   # the canonical name from the CSV
 "verdict":          str,   # one of: admissible | circular_for_this_benchmark |
                            # barred_by_licence | unavailable | not_established | wrong_grain
 "reason":           str,   # the CSV's bar_reason, verbatim
 "read_method":      str,   # how its training set was read — NEVER omit this from a report
 "training_set":     str,   # label_source_class, verbatim; "not_established_..." is a real answer
 "licence":          str,   # licence_short, verbatim
 "licence_blocks_commercial": str,   # yes | no | not_stated | contradictory | depends_on_record
 "shares_input_with": list[str],     # parsed from shares_upstream_input_with
 "isoform_safe":     str,   # covers_our_4_noncanonical_isoforms, verbatim
 "measure":          str,   # one sentence naming what the verdict is relative to
 "cannot_say":       list[str],
}
```

### The rule, in evaluation order
1. `read_method` contains `NOT-OPENED` **and** `label_source_class` starts with
   `not_established` → `verdict = "not_established"`. This outranks everything: an unknown training
   set is not a pass.
2. `benchmark in {"clinvar", "hgmd"}` and (`circular_against_clinvar == "YES"` or
   `inherits_supervised_inputs` is non-empty and not `"none"`) → `"circular_for_this_benchmark"`.
3. `benchmark == "base_editing_lfc"` and `circular_against_clinvar == "YES"` →
   **`"admissible"`**, with `measure` set to: *"circularity is relative to the benchmark; a
   ClinVar-trained score is not circular against a base-editing fitness screen, it is answering a
   different question (clinical pathogenicity over a lifetime, not cell death in A375/HAP1 over a
   screen)."* This branch is the one a careless implementation gets wrong by refusing every
   supervised tool everywhere.
4. `use == "deliverable"` and `licence_blocks_commercial in {"yes", "contradictory",
   "depends_on_record", "NOT ESTABLISHED"}` → `"barred_by_licence"`.
5. `availability` contains `login` or `unavailable`, or `availability_evidence` contains `401`,
   `403`, `429` or `does NOT fit` → `"unavailable"`.
6. `keyed_by` contains `GENE level` → `"wrong_grain"`, reason: *"a gene-level number is constant
   within a gene, so it adds nothing to a within-gene evaluation and adds gene reputation to a
   pooled one (D-013, D-038)."*
7. Otherwise `"admissible"`.

### The independence check (the part that is not a lookup)
```python
independent(a: str, b: str) -> dict
  -> {"independent": bool, "shared": list[str], "measure": str}
```
`independent` is `False` if the intersection of the two rows' `shares_upstream_input_with` sets is
non-empty, **or** if either name appears in the other's `inherits_supervised_inputs`. Hard-coded
families that must be caught (test these):
- `independent("REVEL", "SIFT") == False` (SIFT is a REVEL constituent)
- `independent("CADD", "PolyPhen-2 (HumDiv)") == False` (PolyPhen is a CADD feature)
- `independent("MTR", "gnomAD constraint (missense o/e and LOEUF)") == False` (same allele counts)
- `independent("EVE", "AlphaMissense") == False` (both from homologue alignments)
- `independent("EVE", "MTR") == True`

### Failure modes
- **F1 unknown predictor** → return `verdict = "not_established"`, `reason = "no census row"`, and a
  `cannot_say` entry naming the file to add a row to. **Never guess from the name.** A name that
  looks like a known tool (`REVEL2`, `CADD-SV`) is a different tool.
- **F2 a caller passes `benchmark="unknown"`** → return the strictest verdict any benchmark would
  give, and say so in `measure`.
- **F3 the CSV is missing or has a changed header** → raise, with the expected header printed. Do not
  fall back to defaults; a silent default here is the whole failure this skill exists to prevent.
- **F4 a caller asks for a numeric score** → raise `NotImplementedError`. This skill never returns a
  pathogenicity score; it has none.

### What it must say it cannot say (`cannot_say`, always populated)
- "Coverage of our 47 genes is NOT MEASURED for every row in this census."
- "AlphaMissense's, gMVP's, MPC's and MetaSVM's training labels were never established from a primary
  record; 5 of 17 rows have their decisive field blank."
- "Circularity verdicts are one hop deep except CADD (two). An input I never traced can still be
  supervised."
- "No score in this census has been joined to our data or evaluated. There is no MCC here."

---

## S-B — `aiscientist/skills/isoform_safe_join.py`  (build this one first)

### Purpose
Every external precomputed table is keyed to a canonical sequence. Four of our 47 genes are not
canonical, and a bare `(gene, position)` join against a canonical table **silently returns a
different residue's score** for 421 of 3,545 positions. A missing row is loud; a shifted row is
silent, and this skill makes it loud.

### Inputs
- `features/reference_sequences.json` — `genes[<GENE>]` gives `sequence`, `sequence_id`, `length`,
  `uniprot_canonical_length`, `is_canonical`.
- `features/position_map.json` — the screen → canonical position map.
- Copy both into `aiscientist/skills/data/` at build time.

### API
```python
to_canonical(gene: str, position: int, ref_aa: str) -> dict
  -> {"canonical_position": int | None,
      "shift": int,                 # canonical_position - position, 0 when identical
      "sequence_id": str,           # e.g. "P38398-7"
      "is_canonical": bool,
      "status": str,                # ok | shifted | no_canonical_counterpart | ref_mismatch
      "measure": str}

join_external(table_rows, keyed_by: str, assert_ref: bool = True) -> dict
```
`join_external` consumes an iterable of `(gene_or_accession, position, ref_aa, alt_aa, score)` from a
canonical-keyed table and returns the joined rows **plus a provenance block**:
`{"joined": n, "shifted_corrected": n, "dropped_no_counterpart": n, "dropped_ref_mismatch": n,
  "table_keyed_by": keyed_by, "measure": "..."}`.

### The rule
1. Look up `canonical_position` for `(gene, position)`. If absent → `status =
   "no_canonical_counterpart"`, return `None`, and **drop the row rather than shifting it**.
2. If `assert_ref`, check the external table's `ref_aa` against
   `reference_sequences[gene].sequence[position-1]`. A mismatch → `status = "ref_mismatch"`, drop.
   **This single assertion is what converts a silent error into a loud one.**
3. Never apply a constant offset per gene. NF1's offset is **position-dependent** (+21 only after
   the exon-23a insertion site): 128 of its 223 positions shift and 95 do not. A constant shift
   repairs a different end; it cannot repair a different middle.

### Acceptance test (exact numbers — the build fails if any differ)
Run over the 3,545 distinct `(gene, position, ref_aa)` triples of `features/residue_features.csv`
with `ref_aa != "*"`:

| assertion | expected |
|---|---|
| triples total | **3,545** |
| `status == "ok"` (position identical to canonical) | **3,110** |
| `status == "shifted"` | **421** (11.88%) |
| `status == "no_canonical_counterpart"` | **14** (0.39%) |
| shifted + absent | **435** (12.27%) |
| shifted positions in genes other than BRCA1, HNRNPU, NF1, PELP1 | **0** |
| BRCA1 shifted / total, offset | **42 / 140, −21** |
| HNRNPU shifted / total, offset | **47 / 87, +19** |
| NF1 shifted / total, offset | **128 / 223, +21** |
| PELP1 shifted / absent / total, offset | **204 / 14 / 218, −50** |
| missense rows affected | **2,489 shifted + 96 absent of 19,578** |

Per-gene table to check against: `aiscientist/track1-firstprinciples/Q6-isoform_join_risk.csv`.

### Failure modes
- **F5 a caller passes a UniProt accession instead of a gene symbol** → resolve through
  `reference_sequences[gene].uniprot_accession`, and **refuse** when the accession is the bare
  canonical for one of the four genes (`P38398` not `P38398-7`): that is the bug, not the input.
- **F6 PELP1 via UniProt at all** → PELP1's reference is Ensembl `ENSP00000301396`; UniProt carries
  no isoform for it. Return `status = "no_canonical_counterpart"` for its first 50 residues and say
  so.
- **F7 a genome-coordinate-keyed table** (CADD, PrimateAI, REVEL, MetaSVM, MPC, gMVP) → this skill
  cannot help; raise with the message that a transcript-level mapping is required first, and that
  the transcript choice reintroduces exactly this problem one level down.
- **F8 the caller asks for the fraction "missed"** → return the two numbers separately (18.83% of
  positions lie in a non-canonical gene; 12.27% would be mis-joined or absent) and never a single
  figure. The single figure is how 21.4% got into three of our documents with no computation behind
  it (`Q6-CHAIN-OF-CUSTODY.md` §2.3).

### Which external tables this unblocks, in priority order
1. **MTR** — keyed to Ensembl transcripts ("more than 85,000 distinct Ensembl transcripts"), so it is
   the one candidate that may key **PELP1** natively. **First probe:** does the MTR viewer return a
   row for the transcript of `ENSP00000301396`? Record the answer in `Q6-INPUTS.md` either way.
2. **ESM-1b** — the paper states all **42,336 human protein isoforms** were scored, so `P38398-7`,
   `Q00839-2` and `P21359-2` should be present by their isoform ids. Blocked at HTTP 401; do not
   work around the login wall, record it.
3. **AlphaMissense** — an isoforms file exists (`AlphaMissense_isoforms_aa_substitutions.tsv.gz`,
   2.292 GiB; the canonical file is 1.124 GiB). **Download only at resource-guard OK, only to
   `C:\Temp\ffff-track2\`, never to D: (3.9 GB free), and record the Zenodo record id and its
   `license.id` in the same row as the file.** Record 10813168 says `cc-by-4.0`; record 8208688 says
   `cc-by-nc-sa-4.0` for files of identical size.
4. **CADD** — 81.47 GiB, does not fit; and non-commercial. Do not attempt.

---

## S-C — `aiscientist/track1-firstprinciples/Q6-custody_tests.py`

Two tests this queen specified and could not run. Each writes a JSON beside itself and prints the
number with its measure.

### Test 1 — is pLDDT a property of alignment depth? (the king's prediction, untested)
- **Inputs:** `features/residue_features.csv` (`gene`, `position`, `plddt`, `rsa`,
  `protein_length`); Q2's per-position `n_eff` when it exists.
- **Compute:** Spearman(pLDDT, n_eff) pooled and **per gene with n printed per gene**; then the
  partial Spearman of RSA with pLDDT holding n_eff fixed.
- **Decision rule, written before the result:** pooled |ρ| > 0.4 **with a consistent sign in at
  least two-thirds of genes having n ≥ 50** → confirmed; conservation and pLDDT may never be reported
  as independent fields. Large pooled but near zero per gene → it is a between-gene effect, which
  given that 36.8% of pLDDT variance is between genes is the likelier outcome, and the practical
  consequence is the same.
- **Failure mode:** if Q2's `n_eff` does not exist, exit 2 with "not testable yet", and do **not**
  substitute alignment size, sequence count or any other proxy. A proxy here would make the test
  answer a different question while looking like the same one.

### Test 2 — within-gene version of the burial/confidence coupling
- Already measured pooled: **Spearman(RSA, pLDDT) = −0.723, n = 17,508**; buried fraction 3.5% below
  pLDDT 70 versus 50.5% at or above it.
- **Compute:** the same Spearman **within each gene**, with n per gene, plus the median of the
  per-gene values.
- **Why:** 36.8% of pLDDT variance is between genes, so the pooled −0.723 is partly gene composition.
  If the within-gene median is much weaker, §2.1 of `Q6-CHAIN-OF-CUSTODY.md` must be softened — in
  writing, in that file, by whoever runs this.
- **Report:** pooled and within-gene side by side, never pooled alone.

---

## Scoring and reporting rules that bind all three

1. Every number carries its measure and denominator, **above all a zero**.
2. Every score reported against the ceiling is labelled **pooled +0.441** (D-030), with the physics
   baseline's **+0.091** beside it, and with the per-gene fatal-call count beside any per-gene claim.
3. A pLDDT-gated result prints its **surviving row count per gene**. The gate removes 82% of BRCA1's
   rows and 64% of HNRNPU's — two of the three genes that pass every scoring gate.
4. When any check passes, state what it does **not** cover.
5. Tune on `ffff-val` only; one single reported number from `ffff-proto5`; its `private/` is never
   read.
6. Resource guard before anything heavy (a multi-GB download is heavy); stop on HALT; bulk files to
   `C:\Temp\ffff-track2\`.
