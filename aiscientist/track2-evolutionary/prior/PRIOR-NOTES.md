# PRIOR-NOTES.md - what this prior was built on and tuned on

Written by `aiscientist/skills/evo_substitution_prior.py --build`. Do not edit by hand;
rerun the build.

## Which box

- **Built on**: nothing box-specific. The alignments are public orthologue and Pfam data and
  the matrix is published; no label is read by the build.
- **Tuned and scored on**: the **validation split** only - the 44 panel genes that are NOT
  ffff-proto5's three held-out targets (BRCA1, HNRNPU, MED12). Disjointness is asserted in code
  (`score_on_validation`), not promised.
- **Never read**: `sandboxes/ffff-proto5/private/`. No code path in the skill or its adapter
  opens a file under any sandbox; `--selftest` greps both deliverables for a line that names
  proto5 and opens anything, and requires the list to be empty.
- **The built `ffff-val` box is scored separately**, by the project's own
  `harness/score_skills_on_val.py`, which is the number to quote: area under the
  receiver operating characteristic curve **+0.483** over 50 labelled held-out missense
  changes in EEF2, FBXO42 and NF1, against a chance value of 0.500. The 44-gene split
  below is kept alongside it because 50 changes cannot support a per-protein comparison
  against the physics baseline. The two measure different things.
- **Neither box's own ceiling is measured.** The +0.441 pooled and +0.7578 A375-replicate
  ceilings were measured elsewhere, so a fraction-of-ceiling figure compares across boxes.

## What is in here

| file | what it is |
|---|---|
| `prior_vectors.npy` | float16 (31272, 20), the DEFAULT config's probability vectors, columns in the order `ACDEFGHIKLMNPQRSTVWY` |
| `prior_counts.npz` | the Henikoff-reweighted counts and per-position depth for sources A and B, so any grid point is recomputable without re-reading the alignments |
| `prior_index.csv` | one row per screened position: gene, both index columns, which one was used, and the depth per source |
| `prior_matrix.json` | the pi vector and the 380 `p_alt_given_ref` values actually used, per model |
| `prior_config.json` | every constant, the swept grid, the index check per gene per source, and the n_eff agreement with Q2 |
| `validation_score.json` | the validation-split score, written by the adapter's `--refresh-measured-value` |
| `sweep.json` | the whole constant grid, written by `--sweep` |

## Coverage, stated as numbers with their measure

- positions: **31272** screened residues over **47** genes.
- alignment A (Ensembl Compara one-to-one orthologues): **31182** of 31272 positions have a column, 99.71%.
- alignment B (Pfam domain family, per family): **13603** of 31272, 43.50% - a Pfam alignment exists only inside a domain, so this is a property of where domains are, not of the data's quality.
- the dense 380-per-position table this replaces would be **11,883,360** rows; it is never materialised.

## Two conventions copied from Q2 rather than chosen here

1. The alignment's own human row is **excluded** from the counts. Including the query sequence
   biases every column toward the residue the prior is being asked about.
2. Source B is computed **within each Pfam family**, and each column credited to the family with
   the most residues in it. A gene's B file packs several families side by side, so pooling
   them reports an occupied domain column as mostly gaps.

The build **asserts** that these reproduce Q2's published per-position `n_eff` in
`alignment_depth.csv` to within 1e-3, and exits non-zero otherwise, so a second quantity
called `n_eff` cannot start circulating in the project. Measured agreement this build:
source A max|diff| 5e-05 over 31182 positions; source B max|diff| 4.8e-05 over 13603. That agreement
confirms the IMPLEMENTATION and nothing else - it is the same method on the same file, so it
is one estimate and not two agreeing ones (D-034).
