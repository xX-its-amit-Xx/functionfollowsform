# Q5 — SPEC for the worker: the abstention channel in `physics_verdict.py`

Track 1, queen 5, 2026-12-02. Written so that someone who did none of this research can implement
it. Read `Q5-abstain.md` for the measured result and `Q5-inputs.md` for provenance; this file is
the build order.

**The one thing to carry into the code review:** the measured gain is **+0.0133 mean missense MCC
at the 5-fatal/20-total gate on a 44-gene surrogate validation set, p = 0.34 by sign test, and
NEGATIVE on the size-weighted pooled measure.** So this is not a scoring feature. It is an
**auditability** feature whose score effect is, at this measurement count, unresolved. Implement it
for the reason it survives review — the skill stops producing confident output where it has nothing
to compute — and do not let anyone quote it as a gain.

---

## 1. What is being built

Three things, in this order.

1. **`aiscientist/skills/abstain.py`** — a module with two public functions and a hard
   authentication check that raises rather than returns.
2. **The abstention layer inside `aiscientist/skills/physics_verdict.py`** — the combiner that
   turns S1 + S2's scores into a three-valued verdict: `fatal_by_physics`,
   `tolerated_by_physics`, `physics_has_nothing_to_say`.
3. **`aiscientist/skills/abstain_eval.py`** — the scorer, so the number can be recomputed on any
   box by anyone, including `ffff-val` when it exists.

---

## 2. Inputs, by exact path

| path | what the code needs from it |
|---|---|
| `features/reference_sequences.json` | `genes[GENE].sequence_id`, `.is_canonical`, `.length`, `.uniprot_canonical_length` |
| `features/residue_features.csv` | per-row chemistry, `rsa`, `plddt`, `annotation_usable`, `alphafold_entry`, `canonical_position`, `ref_aa_matches_reference_sequence`, `lfc_mean`, `n_guides`, `is_stop_gain` |
| `features/residue_annotation.csv` | `structure_residue_matches_ref_aa`, `screen_numbering_is_canonical`, `phi_deg`, `psi_deg`, keyed `(gene, position)` in SCREEN numbering |
| `features/baseline_results.json` | `_meta.thresholds_per_editor_cell_line["<editor>/<cell_line>"].threshold_lfc` — the fatal cut |
| `aiscientist/track1-firstprinciples/Q5-disorder_mobidb.csv` | `mobidb_lite_disordered`, `mobidb_lite_score`, `curated_disordered`, `pdb_observed`, `pdb_missing`, keyed `(uniprot_accession, canonical_position)` in CANONICAL numbering |

Refresh the last one with
`python -P aiscientist/track1-firstprinciples/Q5-fetch_mobidb.py <outdir> C:\Temp\ffff-track1\accessions.txt`
then `python -P aiscientist/track1-firstprinciples/Q5-fetch_disorder.py <outdir>`. Never put the
downloads in the repository (D: has under 4 GB free) and never run an interpreter from inside the
download directory.

---

## 3. The authentication check — MANDATORY, and it raises

```python
REQUIRED_SEQUENCE_ID = {
    "BRCA1":  "P38398-7",        # 1884 aa; UniProt canonical P38398 is 1863  (shift -21)
    "HNRNPU": "Q00839-2",        #  806 aa; canonical Q00839 is  825          (shift +19)
    "NF1":    "P21359-2",        # 2818 aa; canonical P21359 is 2839          (shift +21)
    "PELP1":  "ENSP00000301396", # 1180 aa; canonical Q8IZL8 is 1130          (shift -50)
}
```

`assert_accessions(reference_sequences)` must:

1. For each of those four genes, read `genes[GENE].sequence_id` and **raise
   `AuthenticationError`** unless it equals the value above, and unless `is_canonical is False`.
2. For every other gene in the file, **raise** unless `is_canonical is True`. A fifth
   non-canonical gene appearing silently is the failure mode this clause exists for.
3. Be called **before any row is scored**, at module import of the skill and at the top of every
   batch entry point. A failure must exit non-zero with the gene, the expected id and the id
   found. It must not log a warning and continue.
4. Any lookup into an external per-residue resource (MobiDB, UniProt features, a fetched
   structure) must key on `canonical_position`, never on `position`. If `canonical_position` is
   empty, the row abstains with `no_canonical_position`; it does not fall back to `position`.

**Why, with the number:** looking the disorder call up by screen position instead of canonical
position changes the answer for **384 of 2,634 rows (14.6%)** of those four genes. The wrong answer
is confident and silent. A reviewer should be able to break the check and see it raise.

A test must exist that mutates `sequence_id` for BRCA1 in a copy of the JSON and asserts the raise.

---

## 4. The gates, in precedence order

`abstain_reasons(row) -> list[str]`, append in this order, do not stop at the first:

**Tier 1 — hard. No operating point may switch these off.**

| reason string | condition |
|---|---|
| `ref_aa_mismatch_vs_screen_sequence` | `ref_aa_matches_reference_sequence != "True"` |
| `no_canonical_position` | `canonical_position` empty |
| `no_structure_model` | `alphafold_entry` empty/blank |
| `structure_residue_identity_mismatch` | annotation row exists and `structure_residue_matches_ref_aa` is neither `"True"` nor `""` |
| `annotation_not_usable` | `annotation_usable != "True"` |
| `no_structural_measure` | `rsa` or `plddt` missing |

**Tier 2 — structural confidence.** `low_structure_confidence` when `plddt < PLDDT_FLOOR`.
`PLDDT_FLOOR` is a parameter, default **70.0**, and the sweep **{0, 50, 70, 90}** must be in the
test output. Provenance for 70: Tunyasuvunakool et al. 2021, *Nature* 596:590–596 — "A lower
cut-off of pLDDT > 70 corresponds to a generally correct backbone prediction" (read FULL).

**Tier 3 — disorder.** `mobidb_lite_disordered` when that column is `True`;
`curated_disorder_experimental` when `curated_disordered` is `True`. Both **on** by default. The
curated witness is a measurement; MobiDB-lite is a prediction, and an absent row in the disorder
table means "not annotated", never "ordered".

**Tier 4 — applicability.** `no_track1_rule_class` when no S1/S2 rule fires. Compute it, record it,
and **default it OFF as a gate**: switching it on drops the gain from +0.0133 to +0.0044 and
coverage from 0.460 to 0.328.

`speak(row, cfg) -> bool` is `not any(reason in cfg.active_gates for reason in reasons)`, with
Tier 1 always active. The per-row reason list is written to the output so an operating point can be
changed without re-running the gates.

---

## 5. The verdict

```
physics_has_nothing_to_say   if not speak(row)
fatal_by_physics             if speak(row) and score >= tau
tolerated_by_physics         if speak(row) and score <  tau
```

`tau` is set by the caller's budget, not fitted. The verdict object carries: `verdict`, `score`,
`abstain_reasons` (list), `plddt`, `rsa`, `structure_is_predicted=True`, `witnesses_used`, and a
`reason` string naming the geometry or chemistry when it speaks. **`n_guides` must not appear in
any gate or score** — D-051: "fatal iff one guide" scores MCC +0.8662 with zero false positives and
contains no biology. Carry it for audit only.

---

## 6. The scorer, and the three measures it must print together

`abstain_eval.py` reproduces `Q5-variants.py`. Grouping, labels and budget:

- group = `(gene, editor, cell_line)`.
- `truth = lfc_mean < threshold_lfc[editor/cell_line]` — the 5th percentile of that line's
  non-targeting control guides.
- **gate**: score a group only if `n_fatal >= 5 and n_total >= 20 and n_fatal < n_total` (D-038).
  Print the gate with every number, always.
- **fixed fatal budget**: `budget = n_fatal` for that group. Rank only the rows the skill speaks
  about, by score descending, and predict the top `budget` of them fatal. **Every row stays in the
  denominator**; abstained rows are predicted negative and cannot consume budget. When the spoken
  set is smaller than the budget, less than the budget is spent — report `budget_spent`.
- missense only, never pooled with stop-gains (D-023).

Print all three of these, and label the third:

1. `mean_mcc_paired_basket` with `mean_mcc_baseline_SAME_paired_basket` beside it — the honest
   headline. The basket is the groups where **both** MCCs are defined.
2. `pooled_mcc` — one confusion matrix summed over the same groups, so group size counts. **It
   disagreed in sign with (1) on the surrogate set** and must be printed, not chosen between.
3. `mean_mcc_subset_only_FLATTERING` — scoring only the spoken rows with the budget recomputed
   inside the subset. Not comparable to an all-rows score. Named this way so nobody quotes it.

Also print, every run: `coverage`, `n_groups_mcc_undefined`, `fatal_rate_overall`,
`fatal_rate_in_spoken`, `fatal_rate_in_abstained`, and the per-group table with each group's
**fatal-call count** beside its score (D-308). Print the `+0.441` pooled ceiling beside the
headline with the note that it was measured panel-wide and is not this box's own ceiling
(HIERARCHY.md rule 4).

---

## 7. Failure modes the implementation must handle, each with what goes wrong if it does not

| failure mode | what happens | required behaviour |
|---|---|---|
| a non-canonical gene keyed by `position` into an external resource | confident wrong answer; 14.6% of rows change call | `AuthenticationError`, exit non-zero |
| abstention makes a group's MCC **undefined** (nothing called fatal) | happens on 12 of 105 groups; dropping them silently inflates the gain from +0.0133 to +0.0240 | report `n_groups_mcc_undefined`; score the paired basket; also report undefined-as-zero |
| a gene with no AlphaFold model | BRCA2, 2,070 rows, fatal rate 0.2671 — twice the panel | abstain, and report the abstained rows' fatal rate so the forfeited signal is visible |
| a group fully abstained | NFE2L2, 6 groups, 282 rows, all curated-disordered, median pLDDT 40.03 | allowed and correct; the baseline was negative in all six. Must not crash the scorer |
| MobiDB row absent for a residue | means "not annotated" | treat as not-disordered, and say so; never treat absence as evidence of order |
| `len(scores) != length` in a MobiDB record | per-residue consensus score unusable | leave `mobidb_lite_score` empty; keep the region-based boolean |
| three reasons firing on one row set | `no_structure_model`, `annotation_not_usable`, `no_structural_measure` are the **same 2,070 rows** | `n_abstain_reasons` is never a confidence; print the overlap matrix |
| someone treats pLDDT and MobiDB-lite as independent | they agree at phi +0.666; pLDDT is itself a disorder predictor at AUC 0.897 on CAID | the skill's notes must say the usability call rests on ~1.5 witnesses, not 3 |
| tuning against `ffff-proto5` | voids the skill (HIERARCHY.md rule 3) | the scorer takes a `--exclude-genes` list, defaults to `BRCA1,HNRNPU,MED12`, and prints which box and which genes it scored |
| a constant score vector | tie-breaking by row order manufactured +0.21 once in this project | if `len(set(scores)) <= 1`, return MCC undefined, as `features/baseline.py` already does |

---

## 8. Acceptance tests

1. `assert_accessions` raises on a mutated BRCA1 `sequence_id`, and on a gene flipped to
   `is_canonical: null`.
2. Rebuilding `Q5-abstain.csv` reproduces 19,578 rows and the reason census exactly. Note the
   census counts the Tier 1, 3 and 4 reason **strings** only; the pLDDT floor is applied as a
   parameter and is not a string in that column, so **8,957 rows carry an empty reason list** and
   many of those still fail the floor. Counts: `no_track1_rule_class` 5,292;
   `mobidb_lite_disordered` 3,699; `curated_disorder_experimental` 2,346; `no_structure_model`,
   `annotation_not_usable`, `no_structural_measure` 2,070 each on **identical row sets**;
   `no_canonical_position` 96; `ref_aa_mismatch_vs_screen_sequence` 0;
   `structure_residue_identity_mismatch` 0.
3. The scorer reproduces, on the 44-gene surrogate set at the 5-fatal/20-total gate:
   baseline mean MCC **0.0879** over 105 groups; recommended gate coverage **0.460**, paired
   basket **0.1119** against **0.0985**, pooled **0.1202** against baseline pooled **0.1693**,
   12 groups undefined.
4. Every single-witness gate scores **below** the baseline on the paired basket: pLDDT-70 alone
   −0.0038, MobiDB alone −0.0007, curated alone −0.0018. If an implementation makes one of these
   positive, it has changed a gate.
5. The sweep `{0, 50, 70, 90}` appears in the output, and 90 is worse than 70.
6. `n_guides` appears in no gate and no score. Grep the module for it and assert it occurs only in
   the output record.

---

## 9. What to tell the harness, in the skill's own notes

> This skill abstains on about half the missense rows it is asked about and says why per row. On
> the 44-gene surrogate validation set, abstaining raised mean missense MCC at a fixed fatal budget
> from +0.0985 to +0.1119 (5-fatal/20-total gate, 93 paired groups, against a +0.441 pooled ceiling
> measured panel-wide, not on this subset), which a sign test cannot distinguish from zero
> (p = 0.34), and it **lowered** the size-weighted pooled MCC from +0.1693 to +0.1202. It was not
> tuned on, and has not been run against, `ffff-proto5`. It cannot say anything about rows it
> abstains on — including whether they are tolerated — and because the assay is one-sided (D-045) a
> near-zero readout on such a row is itself ambiguous between tolerated and never edited.
