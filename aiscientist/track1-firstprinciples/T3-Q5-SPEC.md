# T3-Q5 SPEC — two things a worker builds, from this unit's curated data

Written for someone who did **not** do the research. Every input path, output path, rule and failure
mode is named. Read `T3-Q5-PERTURBSEQ.md` first for the finding; you do not need to re-derive it.

Background facts you may rely on without re-checking (all sourced in `T3-Q5-PROVENANCE.md`):
endogenous base editing with a single-cell transcriptome readout **exists** (GSE215253, GSE171452)
but in primary blood cells and K562, aimed mostly at non-coding variants; **no** dataset couples
endogenous single-amino-acid edits to a death-route readout in HAP1, MELJUSO, OVCAR8, HA1E or A375;
three datasets exist in our lines (GSE285461 HAP1 knockdown, GSE306429 A375+HA1E compound,
GSE223492 HA1E overexpressed RAS point mutants).

---

## Deliverable 1 — `death_route_oracle.py`: a skill that refuses to fabricate a death route

**Why this and not a predictor.** D-018 established that the log-fold-change table contains no
information about *which* death route was taken, so grading task 3 against it "would reward a
confident guess and measure nothing". This unit confirms no orthogonal oracle exists for our cells.
The correct harness contribution is therefore **not** a death-route predictor — it is a tool that
tells the agent, per cell line, that no oracle exists, names the nearest reference dataset, and states
what that dataset cannot say. It converts an invisible fabrication risk into an explicit refusal.
This is the same shape as the existing propagation skill shipping as a mechanism annotator and a veto
rather than as a predictor.

### Inputs

Positional / keyword arguments:

| name | type | required | meaning |
|---|---|---|---|
| `cell_line` | str | yes | one of `HAP1`, `MELJUSO`, `OVCAR8`, `HA1E`, `A375`; case-insensitive; accept the synonyms in the table below |
| `gene` | str | no | HGNC symbol, used only to echo back and to look up nothing — there is no per-gene oracle |
| `proposed_route` | str | no | free text, e.g. `intrinsic apoptosis via BAX/BAK` |

Data file, read at import, **the single source of truth**:
`aiscientist/track3-network/data/perturbseq_register.csv`
(identical copy at `aiscientist/track1-firstprinciples/T3-Q5-perturbseq_register.csv`)

Synonyms the parser must accept, because a cell line's name is written several ways and one typo
already defeated a keyword search in this unit (GSE306429 writes HA1E as "H1AE"):

```
HAP1    <- HAP1, HAP-1, HAP 1
MELJUSO <- MELJUSO, MEL-JUSO, MEL JUSO, MEL-JUSO-1, MeWo-adjacent? NO (reject, different line)
OVCAR8  <- OVCAR8, OVCAR-8, OVCAR 8, NIH:OVCAR-8
HA1E    <- HA1E, HA-1E, H1AE (known misspelling), HA1E-M
A375    <- A375, A-375, A 375
```

### Output

A single dictionary / JavaScript Object Notation object, printed as JSON when run as a
command-line tool:

```json
{
  "cell_line": "HAP1",
  "gene": "BRCA1",
  "death_route_oracle_exists": false,
  "scoreable": false,
  "verdict": "NO_ORACLE",
  "verdict_text": "No public dataset couples an endogenous single-amino-acid edit to a death-route readout in HAP1. A death-route claim for this cell line cannot be scored; it can only be reviewed by a person.",
  "nearest_reference": {
    "dataset_id": "GSE285461",
    "accession": "GEO GSE285461",
    "perturbation_type": "CRISPR interference + activation + knockout of cis-regulatory elements",
    "can_grade": "...verbatim from the register...",
    "cannot_grade": "...verbatim from the register..."
  },
  "what_it_cannot_say": [
    "A knockdown changes how much protein is made, not what the protein is; it cannot distinguish two substitutions in the same gene.",
    "Perturbations target non-coding regulatory elements, so there is no coding perturbation at all."
  ],
  "register_run_date": "2026-12-02",
  "staleness_days": 0
}
```

### The rule (there is no formula; it is a lookup and three predicates)

For the requested `cell_line`:

1. **`death_route_oracle_exists`** = `true` only if some register row satisfies **all four**:
   `our_line_overlap` contains the line, **and** `endogenous_single_aa_change` starts with `YES`,
   **and** `single_cell_readout` starts with `YES`, **and** `perturbation_type` contains
   `BASE EDITING`. On the 2026-12-02 register this is `false` for all five lines. Implement it as a
   predicate over the file, **not** as a hard-coded `false`, so the answer changes by itself when the
   register is refreshed.
2. **`nearest_reference`** = among rows whose `our_line_overlap` contains the line, pick the best by
   this priority, which encodes how close a dataset is to the thing we want:
   `endogenous_single_aa_change` starts with `YES` (4) >
   row names single-amino-acid variants but exogenous, i.e. `perturbation_type` contains
   `OVEREXPRESSION` (3) >
   genetic perturbation, i.e. `perturbation_type` contains `CRISPR` (2) >
   `COMPOUND` (1). Ties broken by the larger `n_perturbations` digit string.
   If no row matches the line, return `null` and set `verdict` to `NO_DATA_AT_ALL`
   (this is the correct answer for **MELJUSO** and **OVCAR8**).
3. **`verdict`** ∈ `{NO_ORACLE, NO_DATA_AT_ALL, ORACLE_EXISTS}`. `scoreable` mirrors
   `death_route_oracle_exists`.
4. **`what_it_cannot_say`** = the `cannot_grade` cell of the nearest reference, split on `. ` into
   sentences. Never paraphrase it; the wording is the deliverable.
5. **`staleness_days`** = today minus `register_run_date` (2026-12-02). If > 180, add a field
   `"warning": "register is over 6 months old; re-run T3-Q5-survey.py before trusting a negative"`.
   This exists because u6's negative went stale and this unit's will too.

### Failure modes the implementation must handle

| failure | required behaviour |
|---|---|
| unknown `cell_line` | raise `ValueError` naming the five accepted lines **and** their synonyms. **Never** default to a line and never return `scoreable: true` |
| register file missing or unreadable | raise, do not return a default. A silent `false` is indistinguishable from a real negative, which is the exact error class this unit exists to prevent |
| register present but no row matches the line | `verdict: NO_DATA_AT_ALL`, `nearest_reference: null` — **not** an exception. This is a real, correct answer for MELJUSO and OVCAR8 |
| a row's `our_line_overlap` says `UNKNOWN` (MIX-seq) | treat as **not** matching for `death_route_oracle_exists`, but surface it in an `unresolved_candidates` list with its `notes`. An unknown must not read as a no |
| caller passes `proposed_route` and expects a score | return `scoreable: false` and the verdict text. **Never** emit a numeric score for a death route. There is no ground truth; a number here would be fabricated |
| register refreshed and a row now qualifies | the predicate flips to `true` on its own; no code change. Add a test that asserts this by passing a synthetic qualifying row |

### Tests (write these; they are the point)

1. All five lines return `scoreable: false` on the committed register.
2. MELJUSO and OVCAR8 return `NO_DATA_AT_ALL`; HAP1, HA1E, A375 return `NO_ORACLE` with a non-null
   nearest reference.
3. HAP1's nearest reference is `GSE285461`; HA1E's is `GSE223492` (priority 3 beats GSE306429's 1);
   A375's is `GSE306429`.
4. `H1AE` resolves to HA1E; `MEL-JUSO` to MELJUSO; `A-375` to A375.
5. A synthetic row with `our_line_overlap=HAP1`, `endogenous_single_aa_change=YES`,
   `single_cell_readout=YES`, `perturbation_type=BASE EDITING` flips HAP1 to `ORACLE_EXISTS`.
6. Unknown line raises `ValueError`; missing file raises.

### Harness adapter

Expose as tool `death_route_oracle_availability(cell_line, gene=None, proposed_route=None)`.
Register it so the sandbox agent calls it **before** writing a death-route chain. Tool description,
verbatim, so the agent is not misled about what it provides:

> Says whether any public dataset could grade a death-route claim in this cell line. Returns the
> nearest reference dataset and what that dataset cannot establish. It never scores a death route:
> no ground truth exists for ours lines, so a score would be fabricated.

---

## Deliverable 2 — `T3-Q5-survey.py`: make the negative re-runnable, not re-derived

**Why.** The weakest property of this unit's result is that it is true on one date. u6's negative
went stale in under a year and cost this unit a full re-survey. A script makes staleness detectable
in minutes.

### Inputs

`aiscientist/track1-firstprinciples/T3-Q5-queries.csv` — all 47 query strings verbatim, with the
`database` column naming which endpoint each goes to.

### Behaviour

1. Re-send every row's `query_string_verbatim` to the endpoint named in `database`:
   - `PubMed` / `GEO DataSets (gds)` → NCBI E-utilities `esearch.fcgi`, `db=pubmed` or `db=gds`
   - `Europe PMC` / `Europe PMC preprints` → `https://www.ebi.ac.uk/europepmc/webservices/rest/search`
   - `ArrayExpress (BioStudies collection API)` → `https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search`
   - `NCBI elink pubmed->gds` → `elink.fcgi?dbfrom=pubmed&db=gds&id=<pmid>`
2. For the two base-editing × single-cell queries (`C1-be_singlecell`, `C2-be_editor_sc`), fetch
   **every** returned record with `esummary` and re-apply the cell-line and perturbation regexes from
   `verify.py`. These two are the queries that would catch a new qualifying dataset.
3. Write `T3-Q5-queries-<YYYY-MM-DD>.csv` **beside** the original — never overwrite it; the original
   is the dated record of what was true on 2026-12-02.
4. Emit a diff to stdout and to `T3-Q5-survey-diff-<date>.md`: every query whose count changed, and
   **every new accession** not present in the committed register.
5. Exit code **1** if any new accession appears in the base-editing × single-cell set, so the loop
   notices. Exit 0 otherwise.

### Rules the script must obey

- Rate limit: **≤ 3 requests per second** to NCBI without an application-programming-interface key
  (`time.sleep(0.45)` between calls was sufficient in this run, with one HTTP 429 observed on a long
  `esummary` batch run — so **retry with backoff**, 4 attempts, and never fail the whole run on one
  429).
- Send **no personal identifier**: no name, no email address in the `&email=` parameter, a generic
  `User-Agent` only. This was observed in this run and is a standing rule.
- Run as `python -P`, from a directory other than any data directory.
- Check the resource guard before the run and treat HALT as stop. The survey is network-bound and
  light, but the rule is unconditional.
- **Quote every multi-word phrase.** An unquoted BioStudies query is OR-ed and returned 886,238 hits.
- **Never report a raw count without its note.** Hyphenated phrases in `gds` are token-split:
  `"Perturb-seq"` returns ~2,622 records, most of which do not contain the term.

### Failure modes

| failure | required behaviour |
|---|---|
| endpoint returns HTTP 429 | retry with backoff up to 4 times, then record `ERROR` in that row and **continue**. A missing row must never be silently written as `0` |
| endpoint schema changed | record `ERROR` with the exception text; do not coerce to 0 |
| a count drops to 0 where it was non-zero | flag in the diff as `SUSPECT_MEASURE_CHANGE`, not as a finding — a count falling to zero is far more likely an endpoint change than a withdrawn dataset |
| network unavailable | exit non-zero with a clear message; do **not** write a results file, so no one mistakes an empty run for a fresh negative |

---

## What a worker must NOT do

1. **Do not tune anything against `ffff-proto5`, and do not read its `private/`.** This unit touched
   neither and neither deliverable requires either.
2. **Do not turn the register into a predictor.** It has 14 rows and is a census, not training data.
3. **Do not fill a blank by inference.** `licence_redistribution` is "not read" in 12 of 14 rows and
   must stay that way until someone opens the terms. `our_line_overlap: UNKNOWN` on MIX-seq must not
   be rounded to NO.
4. **Do not redistribute any dataset** on the strength of this register; only two licences were
   verified.
5. **Do not report `death_route_oracle_exists: false` as "no such data exists".** The register's own
   wording is "0 … by 47 queries over 6 databases on 2026-12-02". Carry the measure with the zero.
