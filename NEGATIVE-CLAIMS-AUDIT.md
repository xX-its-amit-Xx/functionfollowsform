# Negative-claims audit

Every claim this project makes that something is ABSENT, zero, impossible or not found. One row each:
the claim, the measure that produced it, **what that measure cannot represent**, the second measure, and
the status.

**Why a file and not a habit.** The rule has existed for weeks and was followed case by case. On
2026-12-03 the first claim ever audited systematically — one published to the team doc the tick before —
was **wrong**, and nothing had tested it. A list makes the untested rows visible; prose hides them.

**The operational test, from the standing rules:** before reporting an absence, ask what your measure
CANNOT REPRESENT, not just what it did not find, and pick the second measure to cover exactly that.
Two measures of the same kind are one measure run twice.

| # | claim | measure | what it cannot represent | second measure | status |
|---|---|---|---|---|---|
| 1 | Three classed changes is the maximum this box can produce (Finding 4, D-212) | three-way join: viability ∧ abundance ∧ activity, per gene | **a chain without abundance** — activity ∧ binding separates a lost contact from a broken enzyme on its own | BRCA1 viability ∧ activity ∧ binding: **18 changes, 6 depleting, 3 classed** | **REFUTED.** The maximum is 6, not 3. Finding 4 retracted, Finding 5 written (D-214) |
| 2 | Every gene other than ERBB2 has a complete chain for 0 changes | ERBB2-only join | genes whose assay rows use a different readout name | all-gene three-way intersection: BRCA1 0, HNRNPU 0, ERBB2 90, **total 90** | **HOLDS for this chain definition**, and the second measure adds the mechanism: BRCA1 has **no abundance at all**, HNRNPU **no activity**. Superseded in scope by row 1 |
| 3 | No run has ever submitted a stage-3 answer (D-211) | `grep '"mechanism"'` across `results/` | a submission stored under another key name, or outside `results/` — the word is not the artifact | searched for the real artifact name, **`submission.json`** (REFERENCE.md line 35), everywhere; and for `<run>/run-record/submission.json`, the path `judge_run.py:337` reads | **HOLDS (D-216).** 38 `submission.json` files exist and **every one is an `examples/` schema demonstration**; no run-record has one. But the claim's correct wording is **"no run submitted"**, not "no stage-3 answer exists anywhere" — example answers do exist, and one of them turned out to be defective (row 12) |
| 4 | Not one of ten skills beats chance on the validation box (D-200) | AUROC against a simulated chance band at n=50 | label-only skills, which produce no AUROC at all; and the MCC axis | wide set at n=125, all ten skills, both statistics (D-202) | **HOLDS**, and the instrument got sharper without changing the answer. Note the band is ±0.105 at best, so "beats chance" is undetectable below a true AUROC of ~0.605 |
| 5 | `backbone_geometry` answers only 9 of 125 changes | one entry point, via the scorer | other entry points; and whether the abstention is a defect or a measured refusal | direct `call_change` on all 36 graded NF1 changes, reading its own reason strings (D-199) | **HOLDS, and the cause is positive**: it abstains because it measured its own branch as anti-predictive (fatal rate 16.09% against a 8.77% base rate) |
| 6 | 0 of 18 routes in `route_bank` have a distinguishing observable purchasable from this box's 13-item menu | the skill's own `disclosure` field | **when the menu was counted** — a menu that grew after curation would leave the claim true-as-written and stale-as-read | `load_bank()` recomputed: **`n_route_files` 18, `n_routes_with_purchasable_observable` 0, `box_menu_at_curation` 13** — then the live enum, which is **17** | **HOLDS, WITH A STALENESS CAVEAT (D-215).** Both counts reproduce exactly. But the box now sells 17 items, not 13: `base_rate`, `silent_control`, `mechanism_prior` and `be_editor` were added after curation. **None of the four is a route-distinguishing observable** — they measure base rates, editing and priors, not caspase activity or cytochrome c — so the zero survives, now by measurement rather than inheritance |
| 7 | NF1 has no canonical AlphaFold model (D-193) | AlphaFold DB prediction API for P21359: three isoform entries, none matching the 2,839-residue canonical sequence | a model served under a different accession, or a multi-fragment model | the API's own `uniprotSequence` per entry, compared to the canonical sequence from UniProt | **HOLDS.** Canonical is above the single-fragment limit, which is why the longest isoform (1,598) is the best available |
| 8 | `evo_conservation` emits a degenerate single label (D-200) | the scorer's extracted verdicts | **a JSON-string return read as prose** — the extractor searched the whole blob for "FATAL" | parse the string first, then extract (D-203) | **REFUTED.** It makes 110 real calls at MCC +0.178, the best in the project |
| 9 | The adapter-selection rule picks most results rather than most calls (D-203) | reading the code while looking at something else | — | enumerate every entry point of all ten adapters under both rules | **REFUTED** (D-204). The selection is identical under both rules for all ten |

## What this audit has already cost and bought

Nine rows. **Three refuted** (1, 8, 9), all three of them claims we had published. **Two untested** and
labelled as such (3, 6). **Four hold**, and in three of those the second measure added the *reason*,
which the first measure could not see.

The pattern across the refutations: none was a measurement error. Each was a measure that **could not
represent** the thing that turned out to be true — a chain without abundance, a verdict inside a JSON
string, a rule read in passing. That is why "what it cannot represent" is a column and not a footnote.
| 10 | every route's evidence chain is fully sourced (`chain_fully_sourced: true` on the route inspected at tick 143) | one route, read by eye | **the other 17 routes** | `load_bank()` across the whole bank: **`n_steps` 62, `n_steps_unsourced` 2** | **PARTLY REFUTED.** 2 of 62 steps carry no source. The route I happened to read was clean; the bank is not. This matters for `evidence_grounding`, whose level 2 requires every claim to trace to a cited record |
| 11 | the route bank loads without complaint | calling `route_bank()` for one change, which returns routes and no warning field | **bank-level warnings, which the per-call return does not surface** | `load_bank()['warnings']` | **REFUTED.** One warning: `T3-Q3-R06-pyroptosis.json` has `cell_line_switch[HAP1].verdict = 'unknown_derivation_permits'`, which is **not in `T3-Q3-SCHEMA.md`'s vocabulary**. A per-call reader never sees it |
| 12 | — (found while testing row 3, not previously claimed) | — | — | compared each box's `examples/submission.json` mechanism block against what `mechanism_reasoning` declares it `reads` | **DEFECT.** `ffff-proto6`'s example carries `class_BRCA1/HNRNPU/MED12` **plus `mechanisms` and `alternatives`**; `ffff-val`'s carries only the three `class_*` fields. `mechanism_reasoning` reads **exactly** `mechanism.mechanisms` and `mechanism.alternatives`, so an agent following the validation box's own example produces an answer the judged result **cannot read**. Neither `sync.sh`'s drift guard (which checks evidence enums and private tables) nor `verify_example_submission.py` tests this |
