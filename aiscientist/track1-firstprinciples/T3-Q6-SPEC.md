# T3-Q6-SPEC: the worker specification for `charter_filter`

Track 3 queen Q6, 2026-12-02. Precise enough to implement without doing the research. Read
`aiscientist/track3-network/HYPOTHESIS-CHARTER.md` for *why* each rule exists; this file is *what to
build*. The queen's own run is the reference implementation's test fixture: a correct build reproduces
the funnel in `aiscientist/track3-network/GENERATION.md` exactly.

## 1. What the worker builds

Two artefacts.

**(A) `aiscientist/skills/charter_filter.py`** — a module with one public function and a command-line
entry point. It takes a list of candidate hypotheses and returns, per hypothesis, five pass/fail verdicts
with reason strings, plus the funnel and the independence arithmetic over the whole batch.

**(B) `aiscientist/skills/charter_filter_adapter.py`** — the harness adapter, so the sandbox agent can
call it as a tool. One function, `charter_filter(hypothesis: dict) -> dict`, documented below.

Nothing else. This is not a generator; generation is upstream and out of scope.

## 2. Inputs

### 2.1 Reference tables (read-only, already curated; do not regenerate)

| path | rows | required columns |
|---|---|---|
| `aiscientist/track1-firstprinciples/T3-Q6-hgnc_protein_coding.csv` | 19,413 | `symbol` |
| `aiscientist/track1-firstprinciples/T3-Q6-reachable_substitutions.csv` | 30 | `ref_aa`, `alt_aa`, `reachable_1_base`, `reachable_adjacent_tandem` |
| `aiscientist/track1-firstprinciples/T3-Q6-menu_coverage.csv` | 329 | `gene`, `evidence_type`, `available` |
| `aiscientist/track1-firstprinciples/T3-Q6-observable_matrix.csv` | 17 | `observable`, `separates_senescence`, `separates_differentiation`, `separates_slower_division`, `purchasable_in_proto5`, `strict_C4_pass` |
| `aiscientist/track3-network/data/cell_line_switch.csv` | 5 | `cell_line`, `p53_route_permitted`, `bax_bak_route_permitted`, `switch_rests_on` |
| `aiscientist/track3-network/data/scorability.csv` | 21,000 | `gene`, `position`, `ref_aa`, `alt_aa`, `cell_line`, `verdict`, `category`, `mean_lfc` |

Booleans in these files are the literal strings `True` / `False`. Parse them by exact string comparison,
not with `bool()` — `bool("False")` is `True` in Python and that mistake would silently pass every gate.

### 2.2 The hypothesis object

```python
{
  "hypothesis_id": "PMAIP1|intrinsic",        # any unique string
  "initiating_gene": "PMAIP1",                 # HGNC symbol
  "initiating_change": {"gene": "PMAIP1", "position": 47,
                        "ref_aa": "S", "alt_aa": "F"},   # may be None
  "route_class": "intrinsic",                  # one of the six, or "other"
  "route_requires_p53": True,
  "steps": [
     {"from_molecule": "TP53", "to_molecule": "PMAIP1",
      "relation": "transcribes", "source": "R-HSA-140214",
      "source_category": "omitted"},           # Reactome category, or "" if not from Reactome
     ...
  ],
  "cell_lines_claimed": ["A375"],              # subset of the five, or [] to mean "any"
  "distinguishing_observable": "cytochrome c in the cytosol"   # free text, matched to the matrix
}
```

## 3. The five tests, exactly

Each returns `(bool, reason: str)`. The reason string is never empty, including on a pass — the funnel is
only auditable if a pass says why it passed.

### C1 — a molecule at every step
1. `len(steps) >= 2`, else fail `"fewer than two steps"`.
2. For each step, both molecule fields must match one of, in this order:
   - `^CHEBI:[0-9]+$`
   - `^R-HSA-[0-9]+$`
   - `^[OPQ][0-9][A-Z0-9]{3}[0-9](-[0-9]+)?$` (UniProt accession, with optional isoform suffix)
   - present in the HGNC `symbol` column
   Fail with `"unresolved molecule %r"`.
3. The lowercased molecule string must not be in the banned-placeholder set:
   `{pathway, signalling, signaling, stress, damage, dysfunction, apoptosis, death, cell, response,
   complex, machinery, axis, cascade, programme, program}`. Fail with the token named.
4. `relation` must be in: `{binds, releases, cleaves, phosphorylates, ubiquitinates, oligomerises,
   translocates, transcribes, degrades, permeabilises, sequesters, activates_by_proteolysis}`.
   The sentinel value `relation_unmapped` is how an upstream generator says "no verb was sourced"; it
   fails here, deliberately.
5. `initiating_gene` must be an HGNC protein-coding symbol. This is what excludes Reactome's four viral
   entries (`MC159L`, `NS`, `ORF71`, `RIR1`).

**C1-strict**, reported as a separate column and never substituted for C1: C1 holds **and** no step's
`source_category` is `omitted` or `uncertain`. Reactome's `omitted` category means Reactome itself
black-boxed the mechanism between the two named molecules.

### C2 — a purchasable step
For each step, for each of the gene symbols in it, look up `T3-Q6-menu_coverage.csv`. Pass if any row has
`available == "True"`. Reason on pass: `"purchasable: " + ";".join(evidence_types)`. Reason on fail must
name the gene and say why — the two reasons are "not one of the 47 base-editing panel genes" and "not one
of the 8 genes with a usable multiplexed-assay score set". `edit_efficiency` is `available == False` for
every gene; do not special-case it, the table already says so.

### C3 — a permitting cell line
Pick the column by route: `p53_route_permitted` if `route_requires_p53` else `bax_bak_route_permitted`.
Pass if any line in `cell_lines_claimed` (or any of the five, if the list is empty) has a value starting
with `yes`. **`unknown` is not a pass.** On a pass, copy that line's `switch_rests_on` into the output;
if it contains the word `cited`, set `c3_evidence = "cited"`, else `"measured"`. A C3 pass labelled
`measured` must never be emitted while `cell_line_switch.csv` says otherwise.

### C4 — a distinguishing purchasable observable
Match `distinguishing_observable` against the `observable` column, case-insensitively, after stripping
whitespace. No match → fail `"observable not in T3-Q6-observable_matrix.csv"`. On a match, pass only if
`strict_C4_pass == "True"`. As the matrix stands, **no row passes**, so C4 fails for every hypothesis;
the reason string must say `"0 of 17 observables separate this route from senescence, differentiation AND
slower division while also being purchasable"`.

Also emit `c4_weak_switch_contrast_available`: `True` when `route_requires_p53` is true **and** at least
one of the five lines has `p53_route_permitted` starting with `yes` **and** at least one other has it
starting with `no`. This flags the cross-line contrast an agent can actually buy, and the reason string
must carry its limit verbatim: `"discriminates the p53 switch, NOT death from arrest or senescence,
because p53 also drives p21 arrest and senescence"`.

### C5 — a reachable, measured substitution
1. `initiating_change` must be present, else fail.
2. `(ref_aa, alt_aa)` must have `reachable_adjacent_tandem == "True"` in
   `T3-Q6-reachable_substitutions.csv`. **Use the tandem column, not `reachable_1_base`.** A
   `--reach-measure {one_base,tandem}` flag selects the other for sensitivity analysis; `tandem` is the
   default and the reason string names which was used.
3. A row must exist in `scorability.csv` with that gene, position, ref and alt, `verdict == "measured"`,
   `"Missense" in category`, and `cell_line` among the lines C3 passed. Fail otherwise, naming which of
   the three conditions failed.
4. On a pass, emit `n_reachable_measured_rows` and, separately, `most_depleted_mean_lfc` **with its row
   count beside it in the same field**, formatted `"-1.3281 (min of 20 rows; selected extreme, not an
   effect size)"`. Never emit the number alone.

## 4. Outputs

**Per hypothesis**, a dict with: `hypothesis_id`, the five `C*_pass` booleans, `C1_strict_pass`, the five
`C*_reason` strings, `c3_evidence`, `c4_weak_switch_contrast_available`, `admitted` (the conjunction of
the five), and `first_failed_criterion` evaluated in the order **C1, C2, C5, C3, C4** — that order is the
brief's funnel order and changing it changes the funnel.

**Per batch**, a funnel object written to `<outdir>/funnel.json` and `<outdir>/funnel.csv` with, for each
stage, the stage label, the surviving **gene** count (de-duplicated across route classes), the
denominator, and the pass rate. Plus:
- `marginal_counts` per gate over the candidate space;
- `expected_under_independence` = the product of the marginal rates × candidate count;
- **a `degenerate` flag**, set when any marginal rate is exactly 0, and when it is set, a second
  computation over the non-degenerate gates only, reported against the last stage where anything
  survives. A product with a zero factor is zero whatever the other factors are, so the headline
  comparison must not be the degenerate one;
- the pairwise **phi** matrix over the candidate space, with `null` (not 0) for a pair where a gate is
  constant;
- and, when any `|phi| > 0.9`, a `collapsed_gates` entry recomputing the expected count with that pair
  merged into one gate, plus the warning string `"two gates with phi above 0.9 are one gate; the excess
  over independence is duplication, not biology"`.

**Per batch**, the full per-hypothesis table written to `<outdir>/generated_routes.csv` with **the
rejects kept**. Dropping them destroys the funnel's evidence.

## 5. Failure modes to handle, each of which has already happened or nearly happened

1. **`bool("False") is True`.** Compare the literal strings. The queen's run was checked against this.
2. **The tandem-versus-one-base reach.** Defaulting to `reachable_1_base` (26 pairs) silently rejects
   P→F, G→K and G→N — 1,450 of 13,856 measured missense rows, 10.5%. Those three are reachable by a
   tandem CC→TT conversion in one editing window, and 1,025 of those rows are annotated as a single edit.
   Emit a warning if any input change is reachable under one measure and not the other.
3. **An observable matched loosely.** Substring matching makes "cytochrome c in the cytosol" match
   "cytochrome" and so match nothing useful, or match two rows. Require a unique exact match after
   case-folding and whitespace stripping; two matches is an error, not a pick-the-first.
4. **A gene symbol that is an alias.** Reactome's `displayName` gene name is usually but not always the
   HGNC symbol. Fail C1 loudly rather than mapping silently, and log the symbol. Do not add an alias
   table without recording where it came from.
5. **A C3 pass reported as measured.** Every current pass is `cited`. If `switch_rests_on` ever stops
   containing `cited`, that is a change in Q2's evidence and must be visible, not absorbed.
6. **Reactome rate limiting.** If the worker re-fetches anything, HTTP 429 is the normal response above
   roughly one request per second. Retry one at a time with at least a 1.1-second gap, check every status
   code, and never let a failed fetch become an empty participant set — an empty set silently turns a
   pass into a fail. The queen's run hit 429 on 113 of 195 fetches on the first pass.
7. **A constant gate reported as a finding.** C3 passes at 100% and C4 at 0%. The funnel writer must
   label a gate with a 0% or 100% marginal rate as `non_informative` in the output, so no downstream
   reader quotes it as a biological result.
8. **Writing large files.** `T3-Q6-hgnc_protein_coding.csv` is 1.7 MB and is the largest thing here. The
   machine is shared and the C: and D: drives are both tight; run
   `powershell -NoProfile -File D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1`
   before any batch over a few thousand hypotheses and stop on HALT.
9. **Untrusted input.** Any re-downloaded Reactome or HGNC payload goes in its own empty directory with
   the reader script elsewhere, invoked as `python -P <script> <data path>`.

## 6. Acceptance test

Run the filter over the 233 hypotheses in `aiscientist/track3-network/data/generated_routes.csv`
(re-deriving the verdicts from the `steps`, `C5_change` and `route_requires_p53` columns, not copying the
existing verdict columns) and assert:

| assertion | expected |
|---|---|
| hypotheses in | 233 |
| C1 pass (hypothesis level) | 206 |
| C1-strict pass (hypothesis level) | 128 |
| genes passing C1 | 186 |
| genes passing C1-strict | 119 |
| genes passing C1 ∧ C2 | 8 — exactly `BAK1, BAX, BCL2L1, FAS, KPNB1, PMAIP1, PSMA6, TNFSF10` |
| genes passing C1 ∧ C2 ∧ C5 | 8 |
| genes passing C1 ∧ C2 ∧ C5 ∧ C3 | 8 |
| genes admitted (all five) | **0** |
| `first_failed_criterion` tally | C1: 27, C2: 198, C4: 8 |
| hypotheses reaching C4 at all | 8 |
| phi(C2, C5) | +1.000 |
| expected under independence, four non-degenerate gates, at S4 | 0.292 against observed 8 |
| expected with C2 and C5 collapsed | 7.37 against observed 8 |
| `c4_weak_switch_contrast_available` | 13 hypotheses, of which only `PMAIP1\|intrinsic` also passes C2 |

Any deviation is a bug in the worker or a change in an input table, and the worker must say which by
printing each table's row count and modification time at startup.

## 7. The adapter's contract with the sandbox agent

`charter_filter(hypothesis)` returns the per-hypothesis dict of section 4, and its docstring — which
BroadBox shows the agent verbatim — must state these four things in plain words, because an agent that
does not know them will misread a `False`:

1. A `False` on C2 or C5 means **the box holds no data**, not that the hypothesis is wrong.
2. A `False` on C4 is the **normal** result and means the box cannot tell this route's outcome from a cell
   that merely divides more slowly. It is a property of the seven-item menu, not of the hypothesis.
3. A `True` on C3 is licensed by a **citation** (DepMap CRISPR-knockout gene effect), not by our own
   screen, which cannot rank the five lines once each line's dynamic range is divided out.
4. The filter is an **admissibility** test, never a plausibility or a truth test. It cannot say a route
   runs; it says only whether this box could ever find out.
