# Stream: protein feature mapping — residue-level features for the 47 genes

You own `features/`. Read `sessions/README.md` first (collision and house rules), then `STATE.md` and
`DECISIONS.md` (especially **D-014**, **D-015** and its addendum, **D-016**, **D-017**).
Your reserved decision IDs are **D-300 to D-399**.

## Why this stream exists
Amit's words: "protein feature mapping, so we leverage G2P's residue-level features". The box asks an agent
to say which amino-acid changes are fatal. Whether a change is damaging depends on the residue's structural
and functional context and on the chemistry of the substitution, so we need a per-residue, per-substitution
feature table. It feeds two things: a hard-to-beat baseline (if an agent cannot beat physics rules computed
in a few lines, it is adding nothing) and the only computable part of task 3's mechanism answer.

## FIRST, ASK AMIT WHAT G2P MEANS HERE — do not guess
He is in this chat; ask him in your first message. "G2P" could be any of:
- **EBI Gene2Phenotype** (g2p.ebi.ac.uk): curated gene-disease panels with allelic requirement and mutation
  consequence. Real and useful, but **gene-level**, not residue-level, so it may not be what he means.
- **EBI ProtVar** or a genomic-to-proteomic mapping service that annotates a variant's residue with
  structural and functional features.
- An internal Broad or lab tool called G2P, which no public search will find.
- Something else entirely.
Do not build on a guess. If he is away, start on the parts below that do not depend on it and say so.

## The feature table to build: `features/residue_features.csv` plus a script that regenerates it
One row per (gene, position) and, where the feature is substitution-dependent, per (gene, position, alt_aa).
Columns, each with its source and version recorded in `features/SOURCES.md`:
- **Sequence context**: UniProt accession (do not guess; map gene symbols properly and report failures),
  reference amino acid, protein length. **Our screen positions are NOT verified against UniProt numbering**
  (flagged in `research/u12-curation.json`) — checking that is part of this job and blocks everything else.
- **Functional annotation**: active site, binding site, metal binding, modified residue, domain, region
  (UniProt features); InterPro/Pfam domain membership.
- **Structure**: relative solvent accessibility (buried vs exposed) and secondary structure from the
  AlphaFold model, with the AlphaFold version and the model's per-residue confidence (pLDDT) recorded. A
  predicted structure is labelled predicted, every time.
- **Substitution chemistry** (D-014): charge change, side-chain volume change in cubic angstrom,
  hydrophobicity change. Cite the volume and hydrophobicity scales you use; do not use remembered numbers.
- **Interface proximity**: whether the residue sits at a known protein-protein interface (STRING gives
  partners but not residues; a structure of a complex or a proximity annotation is needed for residues —
  say plainly if this cannot be filled).

## What is already computed, so you do not repeat it
`analysis/codon_reach.py` (run it) establishes from the genetic code that of 380 ordered amino-acid
substitutions our cytosine base editors reach only 26 (7%), any single-nucleotide change reaches 150 (39%),
and 230 (61%) need codon-level saturation. Of the 8 possible charge flips only E->K is present in our data.
Measured counts in the data are in **D-015**. Do not re-derive these; build on them.

## Then: the baseline that must be beaten
Build `features/baseline.py`: score each change from the features alone (no literature, no model) and
evaluate it the way the box does — per protein, Matthews correlation coefficient against the binary fatal
label, with the label threshold set at the 5th percentile of the non-targeting control guides (see D-017;
about -0.855 on our screens, but recompute it). Report per-feature enrichment among fatal changes with n
and the measure stated. Also report the **all-zeros** and **all-ones** scores, so the gaming floor is visible.
Screen table (read-only for you): `C:\Temp\ffff\curated\guide_lfc.csv`.

## Cell lines matter (D-016)
Our screens are HAP1, MELJUSO, OVCAR8 (BE3 editor) and A375 (BE4). Essentiality depends on the line, so any
feature-to-outcome relationship must state which line's LFC it was fitted against. Do not pool lines
silently.

## How to report
Message the orchestrator session **functionfollowsform-3f** with `SendMessage`: verdict sentence first, then
at most ~120 words, then your file path. Flag immediately if the UniProt position check fails, because the
whole box's keying depends on it.
