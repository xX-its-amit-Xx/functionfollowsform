# Pointer: Track 2 Queen 5's research lives in `track1-firstprinciples/`

The assignment for Track 2's question 5 (the family-derived prior over the substitutions our
assay can never make) instructed every file to be written into
`aiscientist/track1-firstprinciples/` with a `Q5-` prefix. That directory also holds **Track 1's
own queen question 5** (`Q5-abstain*`, `Q5-disorder*`, `Q5-build_abstain.py`, `Q5-variants.py`),
written by a different session on the same day. The two sets are unrelated; names were chosen to
avoid a clobber. **Someone should decide which set moves.**

Track 2 Queen 5's files, all in `aiscientist/track1-firstprinciples/`:

| file | what it is |
|---|---|
| `Q5-substitution-prior-SPEC.md` | the worker specification for `track2-evolutionary/substitution_prior.py` |
| `Q5-substitution-prior-DATA.md` | provenance, read methods, and what the data cannot support |
| `Q5-reachability.py` → `Q5-reachability_380.csv`, `Q5-reachability_summary.json` | all 380 ordered substitutions with their editor reachability |
| `Q5-isoform_index_check.py` → `Q5-isoform_index_check.csv`, `.json` | the 2x2 index authentication for BRCA1, HNRNPU, NF1, PELP1 |
| `Q5-exchangeability.py` → `Q5-exchangeability_380.csv`, `Q5-exchangeability_meta.json` | WAG, LG, Dayhoff, BLOSUM62, PAM250 as ordered 380-entry quantities |
| `Q5-calibration_denominators.py` → `Q5-calibration_denominators.csv`, `.json`, `Q5-falsifiability_classes.csv` | per-substitution denominators and the falsifiability classification |

The code deliverable itself belongs here: `track2-evolutionary/substitution_prior.py`, built to
`Q5-substitution-prior-SPEC.md`.
