# Track 2, Q3 (the conservation statistic): the files live in `track1-firstprinciples/`

Written 2026-12-02. This is a pointer, not a copy: a second copy would drift from
the first and the project has no way to tell which had been corrected.

**Why they are in the other track's directory.** The instruction that launched
this queen named `aiscientist/track1-firstprinciples/` as the output directory and
required every filename to begin `Q3-`, while naming Track 2 as the track and
`track2-evolutionary/conservation.py` and friends as the deliverables. The explicit
path-and-prefix instruction was followed. That directory therefore holds **two
unrelated Q3 question sets** — Track 1's is about beta-branched residues in
helices (`Q3-branch_rule.md`, `Q3-SPEC.md`, `Q3-propensity_*`), written by a
sibling session. Nothing was overwritten; every generated report carries a header
saying which track it belongs to.

| the king's plan called it | the actual file |
|---|---|
| `track2-evolutionary/conservation.py` | `aiscientist/track1-firstprinciples/Q3-conservation.py` |
| `track2-evolutionary/conservation_score.csv` | `aiscientist/track1-firstprinciples/Q3-conservation_score.csv` |
| `track2-evolutionary/sweep.md` | `aiscientist/track1-firstprinciples/Q3-sweep.md` (full grid: `Q3-sweep_grid.csv`, 1,280 rows) |
| `track2-evolutionary/scoring.md` | `aiscientist/track1-firstprinciples/Q3-scoring.md` (raw results: `Q3-scoring.json`) |
| (the alignments Q2 owes) | `aiscientist/track1-firstprinciples/Q3-fetch_orthologs.py` -> `C:\Temp\ffff-track2\msa\<gene>.A.tsv` |
| provenance and read methods | `aiscientist/track1-firstprinciples/Q3-sources.md` |
| the worker's spec | `aiscientist/track1-firstprinciples/Q3-SPEC-worker.md` |

**The result in one line.** All three conservation estimators lose to the physics
baseline on the same 105 gene-by-cell-line pairs, missense only, at the
5-fatal/20-total gate: Jensen-Shannon divergence from background +0.0643,
reweighted entropy +0.0559, position-specific substitution log-odds +0.0458,
against physics **+0.0994** on those same pairs and a **pooled** ceiling of
**+0.441**. Across 1,280 grid points conservation beats physics on the same pairs
at 1 of 1,280. Full reasoning, the three confound checks and what none of it
covers are in `Q3-scoring.md`.

**Two things Q2, Q4 and Q5 must read before building on this.**

1. **Q2's alignments already exist, for 47 of 47 genes**, as one-to-one Ensembl
   Compara orthologue sets projected onto the screen's own residue numbering and
   authenticated character-for-character against `features/reference_sequences.json`.
   Q2 should treat them as alignment A and spend its effort on alignment B (the
   Pfam family alignment), which is the second witness this track does not yet
   have. Also in `Q3-sources.md` §1b: the `/homology/symbol/human/` endpoint
   returned **FASN for FAS** and **SF3B2 for SF3B1**, silently, and only the
   human-row authentication caught it.
2. **Do not use the reweighted `n_eff` as a depth gate.** Measured over the 47
   genes, median Neff correlates **+0.8852** with an independent measure of
   conservation and only +0.1519 with protein length, so a Neff floor deletes the
   most conserved proteins (KRAS, NRAS, SF3B1, RPS20, SNRPD1) from scoring. Use
   `n_species_in_column >= 20` instead: rho **-0.1701** with the same measure.
   `Q3-sweep.md` §3 has the mechanism. This is D-038's protein-length confound
   reappearing in a new quantity.
