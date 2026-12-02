# Q5-SPEC — `substitution_prior.py`: the family-derived prior over all 380 substitutions

Written for a worker who did not do the research. Everything needed to implement is here or in
a named file. Queen 5, Track 2, 2026-12-02.

**Note on directories.** The research files for this question are `aiscientist/track1-firstprinciples/Q5-*`
(the assignment put them there). The code deliverable belongs where the king's plan puts it:
`aiscientist/track2-evolutionary/substitution_prior.py`. Do not move the `Q5-*` files; read
them where they are.

---

## 0. What the thing does, in one paragraph

Given a gene, a residue position, the reference amino acid and any one of the other 19 amino
acids, return a number saying how much the protein's own evolutionary family avoids that amino
acid at that position — plus the evidence depth behind the number, plus an explicit statement of
whether the answer can be tested in this box at all. It must answer for **all 380** ordered
substitutions, including the 348 our cytosine base editors cannot make, because those are most
of the chemistry the task asks about. It must never pretend that an untestable answer was
tested.

---

## 1. Inputs

| input | path | produced by | shape |
|---|---|---|---|
| alignment column counts | `track2-evolutionary/alignment_counts.npz` (see §2.1 — if Q2 does not emit it, derive it from `C:\Temp\ffff-track2\msa\<gene>.A.fasta` / `.B.fasta`) | Q2 | per position, 20 reweighted counts + gaps |
| alignment depth | `track2-evolutionary/alignment_depth.csv` | Q2 | `gene, canonical_position, source, n_seqs, n_eff, gap_frac, n_clades, depth_ok, detection_floor` |
| exchangeability, ordered | `aiscientist/track1-firstprinciples/Q5-exchangeability_380.csv` | Q5 | 380 rows; use `lg_p_alt_given_ref` as the default pseudocount source |
| equilibrium frequencies | `aiscientist/track1-firstprinciples/Q5-exchangeability_meta.json`, `models.lg.pi` | Q5 | 20 floats, sum 1 |
| reachability and falsifiability | `aiscientist/track1-firstprinciples/Q5-falsifiability_classes.csv` | Q5 | 380 rows with `falsifiable_in_this_box` and `reason_code` |
| per-substitution denominators | `aiscientist/track1-firstprinciples/Q5-calibration_denominators.csv` | Q5 | 28 rows |
| index authority | `aiscientist/track1-firstprinciples/Q5-isoform_index_check.json` | Q5 | which sequence each index column keys to, per non-canonical gene |
| screen position list | `features/residue_annotation.csv` | project | `gene, position, canonical_position, ref_aa, screen_numbering_is_canonical` |

Nothing from `starter/sandboxes/ffff-proto5/private/` may be read. The prior is developed and
calibrated on `ffff-val` only.

---

## 2. Outputs

### 2.1 The compact lookup — and why it must be compact

A dense table of 31,202 screened positions by 380 substitutions is 11,856,760 rows. D: has
about 3.9 GB free and the project forbids large files. Store instead **one twenty-vector per
position** and compute any of the 380 on demand. Size: 31,202 x 20 = 624,040 numbers, about
1.2 MB as 16-bit floats.

```
track2-evolutionary/prior/
  prior_vectors.npy      float16, shape (N, 20), rows indexed by prior_index.csv,
                         columns in the fixed order "ACDEFGHIKLMNPQRSTVWY";
                         each row is p_pos, a probability vector summing to 1
  prior_index.csv        gene, position, canonical_position, index_column_used,
                         row_idx, n_eff, gap_frac, n_seqs, source, depth_ok
  prior_matrix.json      the pi vector and the 380 p_alt_given_ref values actually used,
                         copied from Q5-exchangeability_380.csv, with the model name
  prior_config.json      every constant's value and the swept grid it came from
  PRIOR-NOTES.md         which box it was built on, which box it was calibrated on
```

`prior_vectors.npy` holds probabilities, never scores: a score depends on the reference amino
acid and on swept constants, so storing scores would freeze a choice that must stay swept.

### 2.2 The answer object

`prior(gene, position, ref_aa, alt_aa) -> dict` with exactly these keys:

| key | type | meaning |
|---|---|---|
| `score` | float or `None` | the log-odds of §3. `None` when no alignment column exists |
| `score_kind` | str | `"log2_p_alt_over_background"` or `"log2_p_alt_over_p_ref"`, whichever the config selected |
| `n_eff` | float | effective sequence count in that column (Q2) |
| `detection_floor` | float | smallest departure from invariance this column could show (Q2) |
| `depth_ok` | bool | `n_eff` at or above the configured floor |
| `reachable_by_our_editors` | bool | one C-to-T or G-to-A change suffices — **26 of 380** |
| `reachable_by_our_editors_incl_bystander` | bool | cytosine chemistry at any edit count in one codon — **32 of 380** |
| `reachable_by_single_nucleotide` | bool | **150 of 380** |
| `needs_codon_saturation` | bool | **230 of 380** |
| `falsifiable_in_this_box` | bool | the panel contains at least one measured row of this substitution — **28 of 380** |
| `falsifiability_reason` | str | `FALSIFIABLE`, `REACHABLE_BUT_ABSENT_FROM_LIBRARY`, `UNREACHABLE_CHEMISTRY`, `POSITION_NOT_SCREENED`, or `NO_ALIGNMENT_COLUMN` |
| `panel_rows` | int | rows behind this substitution, 0 for 352 of 380 |
| `calibratable` | bool | this substitution has >= 11 distinct changes and >= 1 change with 2+ guides — **23 of 380** |
| `index_column_used` | str | `"position"` or `"canonical_position"` — see §4 |
| `measure` | str | one sentence naming the alignment source and the index, for the report |

`reachable_by_our_editors` keeps the single-edit definition so the number matches D-015
addendum. The bystander field is the one that matches the data. Both are returned; neither is
dropped.

---

## 3. The rule

### 3.1 Column probabilities with matrix-derived pseudocounts

For a position with reweighted observed counts `c[x]` over the 20 amino acids and effective
sequence count `n_eff`:

```
f[x]     = c[x] / sum(c)                                  observed frequency
g[x]     = sum over y of f[y] * P(x | y)                   matrix-derived expectation
p[x]     = (alpha * f[x] + beta * g[x]) / (alpha + beta)   the stored vector
alpha    = max(n_eff - 1, 0)
beta     = B                                               a swept constant, default 10
P(x | y) = column lg_p_alt_given_ref of Q5-exchangeability_380.csv, for y -> x
```

**Why the pseudocount and not raw frequencies.** A column with 4 effective sequences showing
only alanine would otherwise give every other amino acid probability exactly 0 and a score of
minus infinity: a confident claim built on four sequences. Mixing in `g[x]` — what the published
matrix expects given the amino acids actually seen — makes the claim fall back toward evolution
at large exactly in proportion to how little data the column holds. `alpha = n_eff - 1` and
`beta = 10` is the mixture PSI-BLAST uses; both are swept, not settled.

**The deliberate design choice:** `P(x | y)` is a *conditional* over one substitution event
(`s(y,x) * pi(x)` normalised over x), not a log-odds. Log-odds cannot be mixed into a
probability vector.

### 3.2 The score

Default (`score_kind = "log2_p_alt_over_background"`):

```
score = log2( p[alt] / pi[alt] )
```

Negative means the family uses the alternative amino acid at this position less often than its
overall abundance would predict. Swept alternative
(`score_kind = "log2_p_alt_over_p_ref"`):

```
score = log2( p[alt] / p[ref] )
```

which is naturally direction-dependent and goes strongly negative at an invariant position.
Compute both, publish both, name the default in `prior_config.json`.

### 3.3 Where the directional information actually comes from

Under any time-reversible model `log2(q(i to j) / q(j to i)) = log2(pi(j) / pi(i))` exactly.
The published matrices therefore order a substitution against its reverse **only** by the target
amino acid's overall rarity; median 0.695 bits under LG (`Q5-exchangeability_meta.json`). All
genuinely direction-specific signal comes from `f[x]`, the position's own column. Any document
describing this prior must say so, or it will be read as claiming more than it has.

### 3.4 The swept grid

Every constant is varied and the whole grid is published beside the number. The project's own
physics baseline moves across mean missense Matthews correlation coefficient 0.057 / 0.091 /
0.097 / 0.075 purely by changing the scoring gate (D-038, SECONDHAND), so a number from one grid
point is not a result.

| constant | default | grid |
|---|---|---|
| `B` (pseudocount weight) | 10 | 1, 3, 10, 30, 100 |
| matrix model | `lg` | `lg`, `wag`, `blosum62`-derived, `dayhoff_paml` |
| `score_kind` | `log2_p_alt_over_background` | both of §3.2 |
| `n_eff` floor for `depth_ok` | from Q2 | Q2's grid |
| alignment source | A (orthologues) | A, B (Pfam domains), A+B pooled |
| gap-fraction cut | from Q2 | Q2's grid |

The `dayhoff_paml` arm must be run **with** the blank-handling of §5, failure mode 3, or it will
silently score 68 of 380 substitutions as maximally lethal.

---

## 4. The index rule — the single highest-cost failure available here

A prior over 380 substitutions at the wrong residue number is 380 wrong answers at that
position. `Q5-isoform_index_check.json` settles it, measured over 6,616 screened residues:

- screen `position` keys to the **isoform** sequence: BRCA1 P38398-7, HNRNPU Q00839-2,
  NF1 P21359-2, PELP1 ENSP00000301396 — 1.0000 match at every screened residue;
- `canonical_position` keys to the **canonical** UniProt sequence (P38398, Q00839, P21359,
  Q8IZL8) — also 1.0000;
- every cross-pairing fails: 0.7916, 0.3325, 0.5138, 0.1168 for `position` against canonical.

So: **whichever sequence the alignment's human row is, use that sequence's index column.** For
the 43 other genes the two columns coincide (`screen_numbering_is_canonical == True`).

`substitution_prior.py` must assert this at load, not document it:

```
for every position it will answer at:
    assert reference_sequence_used[index - 1] == ref_aa_from_features
```

and exit non-zero on any failure, naming gene, index column and position. A warning is not
enough; this is the error class that produced nine retractions in this project.

---

## 5. Failure modes, each with the behaviour required

1. **No alignment column** (Pfam alignment absent outside domains; a gene Q2 could not fetch).
   Return `score = None`, `falsifiability_reason = "NO_ALIGNMENT_COLUMN"`. **Never** return 0.0:
   zero is a real score meaning "as expected by chance", and silently substituting it for
   missing data is the mistake this project made in label space.
2. **Shallow column.** `n_eff` below the floor: return the score with `depth_ok = False` and the
   `detection_floor`. Any report that prints the score must print `n_eff` beside it. "This
   position is not conserved" is never written without `n_eff`.
3. **A zero in the matrix.** 68 of 380 ordered pairs have an exactly zero Dayhoff rate — a zero
   *count* in a 1978 dataset, not an impossible substitution. The log-odds is undefined, not
   minus infinity. Treat a blank as missing and fall back to the configured default model,
   recording the fallback. WAG and LG have no zeros.
4. **Index mismatch.** §4. Exit non-zero.
5. **Position not in the screen.** The prior can still answer (the alignment covers the whole
   protein), but `falsifiability_reason = "POSITION_NOT_SCREENED"` and `panel_rows = 0`.
6. **Unfalsifiable substitution.** 352 of 380. Return the score, set
   `falsifiable_in_this_box = False` and the reason code. The harness adapter must refuse to
   include such an answer in any scored total; see §6.
7. **Stop-gain asked for.** `alt_aa == "*"` is out of scope: the prior covers missense only.
   Raise, do not guess.
8. **A file written larger than 5 MB.** Fail the build. The dense table is 11.9 million rows and
   must never be materialised.

---

## 6. Validation, and the declaration that is worth more than the number

**Calibrate only where measurement exists, and say so in the same breath.**

1. Compute the prior for every scorable change in **`ffff-val`** (never `ffff-proto5`).
2. Bin by prior score. In each bin report the observed fatal fraction, the number of distinct
   changes and the number resting on two or more guides. A calibration curve without the per-bin
   count is a drawing.
3. Report the score with `features/baseline.py`'s own `evaluate()`, `mcc()`, `confusion()` and
   `control_thresholds()`, never a reimplementation, so the number is commensurable with the
   physics baseline's missense Matthews correlation coefficient of +0.091 by construction
   (D-023, D-030). Report missense only, the gate used, the per gene-by-cell-line table with
   each pair's fatal count printed beside its score, and the pooled mean against the +0.441
   pooled ceiling, labelled pooled.
4. Report calibration **per substitution**, with the row count, using
   `Q5-calibration_denominators.csv` as the denominator column. Flag the five substitutions with
   no two-guide change (P to S, G to R, G to E, G to D, A to T) as one-sided, and A to T (2
   distinct changes) as below the 11-change floor.
5. Run the three confound checks before any headline: split by variant type; report with and
   without protein-length adjustment (length correlates +0.844 with fatal-pair count, D-038);
   and compute the prior's correlation with relative solvent accessibility plus its Matthews
   correlation coefficient *within* burial bands. **If the prior adds nothing within a burial
   band it has re-expressed Track 1's input and the two tracks are one witness** — say so.

**The declaration, to be printed by the adapter and copied into the submission verbatim.**

> This prior answers for all 380 ordered amino-acid substitutions. Calibration is measured on
> the **28** that appear in the screen at all, and a two-sided calibration is possible for only
> **23** (at least 11 distinct changes and at least one change resting on two or more guides).
> **The measured calibration does not transfer to the other 352.** Of those, 348 are
> chemically unreachable by a cytosine base editor even allowing bystander editing within one
> codon, and 4 are reachable but absent from this guide library. Six of the eight possible
> charge reversals and every introduction of proline fall in the unreachable set: proline is
> introduced in 0 of 19,578 missense rows because every proline codon begins with a cytosine and
> a cytosine-to-thymine editor cannot create a cytosine — a property of the instrument, not of
> biology. Where this prior and Track 1's physics disagree on an unreachable substitution, the
> disagreement is **permanently unresolved in this box**. Those substitutions are declared an
> **unfalsifiable region of the prediction space** and are excluded from every scored total
> rather than quietly scored.

The adapter must enforce that last sentence in code: an answer with
`falsifiable_in_this_box = False` is returned to the agent with its flag and is **not** counted
in any metric.

---

## 7. Acceptance tests the worker must make pass

| test | expected |
|---|---|
| `Q5-reachability.py` rerun | 26 / 52 / 150 / 230 and `reachable_cbe_bystander_same_codon == 32` |
| closure | every substitution observed in the panel is explained by cytosine chemistry; count of exceptions is 0 |
| proline | `proline_introduced_panel_rows == 0` of 19,578 |
| charge reversals | 8 possible, 1 reachable (E to K), 1 adenine-only (K to E), 6 codon-saturation |
| index assertion | all four non-canonical genes pass at 1.0000, and the deliberately crossed pairing fails — a passing test must be able to fail |
| falsifiability counts | 28 FALSIFIABLE, 4 REACHABLE_BUT_ABSENT_FROM_LIBRARY, 348 UNREACHABLE_CHEMISTRY, summing to 380 |
| probability vectors | every row of `prior_vectors.npy` sums to 1 within 1e-3, no NaN, no negative |
| vector consistency | with `B = 0` and a column of n_eff 1000 holding only alanine, `p[A] > 0.99` |
| pseudocount limit | with `n_eff = 1`, `p` equals the matrix expectation `g` to within 1e-6 |
| missing column | a position with no alignment returns `score is None`, not 0.0 |
| size | the whole `prior/` directory is under 5 MB |
| no peeking | a grep for `ffff-proto5` in the deliverable returns nothing |

---

## 8. What the deliverable will not be able to say

Repeated here so it reaches whoever implements it, not only whoever reads the research note.

- Nothing about **which cell line**. The family alignment never saw HAP1, MELJUSO, OVCAR8 or
  A375. A prior score cannot be a cell-line-specific prediction.
- Nothing **calibrated** about 352 of 380 substitutions, which is 92.6% of the prediction space.
- Nothing **directional** beyond target-amino-acid rarity from the matrices (median 0.695 bits);
  all other asymmetry comes from the alignment column and inherits that column's `n_eff`.
- Nothing about **mechanism**. A strongly negative prior says the family never uses this amino
  acid here. It does not say whether the protein would misfold, lose a partner or mislocalise.
- Nothing that survives a **burial** confound it has not been tested for. §6 step 5.
- Nothing about **catalytic loss**: 0 of 3,537 measured positions touch a UniProt active site
  (D-020), so that mechanism class is untestable here regardless of the prior.
