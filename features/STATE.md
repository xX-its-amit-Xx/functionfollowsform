# STATE — protein feature mapping stream (2026-12-01)

Stream brief: `sessions/features.md`. Decisions: `DECISIONS.md` D-300..D-303. I own `features/` only.

## What exists

| File | What it is |
|---|---|
| `reference_sequences.json` | **Authoritative.** The protein sequence each gene's screen positions count along. Everything keys off this, never off a bare gene symbol + position. |
| `position_map.json` | Screen position → UniProt canonical position, per gene. `null` = no canonical counterpart. |
| `position_check.md` | The numbering verification report (D-300). |
| `residue_annotation.csv` | 31,272 rows, one per residue of all 47 genes: AlphaFold solvent accessibility and pLDDT, approximate secondary structure, UniProt features. |
| `residue_features.csv` | **The feature table the brief asked for.** 21,900 rows = 3,658 distinct (gene, position, ref_aa, alt_aa) changes × 6 (editor, cell line), joined to burial, annotation and substitution chemistry. |
| `baseline_results.md` / `.json` | The bar an agent must beat, plus the label-noise diagnosis. |
| `priority_windows.md` | The four residue windows ffff-cases asked for, answered. |
| `interface_residues.csv` / `.json` | Interface residues from **experimental complexes** (PDBe), per residue, with the partner named. The brief's one "may be unfillable" column — it was fillable. |
| `interfaces.md` | The interface report plus the enrichment test. |
| `baseline_drivers.md` | What actually drives the baseline's score. Read this before quoting any baseline number. |
| `SOURCES.md` | Every source with endpoint, read tag and date; the three numeric scales and their UNVERIFIED status. |

Scripts, in dependency order: `map_uniprot.py` → `check_positions.py` → `resolve_isoforms.py` →
`build_reference.py` → `position_map.py` → `annotate.py ALL` → `build_features.py` → `baseline.py` →
`noise_ceiling.py`. `chemistry.py --selftest` checks the scales against D-014's own figures.
`annotate.py` caches per gene in `features/cache/`, so an interrupted run resumes.

## The four things that matter most

1. **Numbering is verified: 3,545/3,545 pairs exact** (D-300). Four genes are NOT UniProt canonical —
   BRCA1 `P38398-7` (1884 aa), HNRNPU `Q00839-2` (806), NF1 `P21359-2` (2818), PELP1 `ENSP00000301396`
   (1180, Ensembl only). Each is a single internal indel. Only PELP1 loses measured changes (14).
2. **The bar is physics MCC +0.091, on missense only — do NOT quote the all-changes +0.120** (D-303,
   corrected by D-304). The all-changes number is largely a stop-gain detector: its score is driven by the
   stop-gain fraction of the fatal set (rho +0.567) and not at all by structural quality (rho −0.041),
   which is gene essentiality leaking back in — the D-013 failure returning. Removing stop-gains collapses
   that association to −0.067, which is what makes the missense number trustworthy. Physics still beats
   curated annotation ~3× on missense, supporting D-014 — but the reverse holds at disordered motifs.
3. **The noise ceiling is MEASURED (D-307), and it corrects my earlier claim.** Single-guide reliability is
   **0.636** (split-half on 4,266 changes with genuinely distinct guides), and **task 1's ceiling MCC is
   0.441** — measured by using one guide's fatal call to predict another's, which no predictor can beat.
   The physics baseline reaches **20.6% of that**, so there is ~5× headroom and the features, not the
   labels, are the binding constraint. My D-303 statement that the box's power is limited by the screen
   was wrong as written. **But the ceiling is 0.441, not 1.0, so every task 1 score must be reported
   against it** — an agent at 0.30 is reaching 68% of achievable. Two guides still disagree on the binary
   label 11.5% of the time, so task 2 (continuous LFC, Spearman) remains the better headline.
4. **Structure is missing or untrustworthy where it is most needed.** Only 51.1% of rows have pLDDT ≥ 70.
   BRCA2 has no AlphaFold model at all. The genes richest in disease annotation are large disordered
   scaffolds, which is exactly where structure prediction fails.

## Open, and what I would do next

- **Interface column is DONE** (D-305), from PDBe's aggregation of experimentally observed contacts — 406 of
  3,552 measured positions (11.4%) at a biological interface, partner named per residue. Six genes have no
  PDB partner data: HNRNPU, PAX8, PEX10, PEX6, SLC25A28, SOX10.
- **RESOLVED (D-306): destabilisation is the dominant lethality route; lost interfaces are a minority one.**
  In the same rows with the same noisy labels, destabilisation probes reach **2.29x** (buried polar group,
  z=+8.20) and **2.15x** (buried bulk ≥60 Å³, z=+10.14) while the interface probe sits at 1.15x. So the
  weakness is specific to interfaces, not general to the data — my power argument was wrong for this, and
  ffff-cases's composition argument was right. It independently reproduces their 12:1 MaveDB ratio by a
  different route. The monomer argument is weakened on its own best test: interface-and-exposed residues
  score 1.04x (z=+0.45), nothing.
- **Separately, the structural-quality puzzle IS power** — a different question I had been conflating with
  the above. On ≥2-guide labels, structural quality vs MCC goes rho +0.075 (n=123) → **+0.874 (n=7)**.
  Fragile at n=7; do not quote as established.
- **InterPro/Pfam not pulled.** UniProt `Domain` is being used, which is a narrower set.
- **The three numeric scales are UNVERIFIED** against their papers (`SOURCES.md`). Fine for relative
  comparison; must be checked before any absolute figure is published.
- **Genomics 2 Proteins portal and ProtVar** (D-301, Amit's G2P answer) — access route and licence not yet
  established; nothing built on them yet.
- No DSSP binary on this machine, so secondary structure is phi/psi-approximated and prefixed `approx_`.

## Things another stream needs from here

- Key features through `reference_sequences.json` / `position_map.json`, never gene + position alone.
- Every structural number is from a **predicted** model; carry its pLDDT and refuse it below 70.
- D-016's cell-line list is incomplete: five lines (A375, HA1E, HAP1, MELJUSO, OVCAR8), and A375 is
  screened with **both** editors. HA1E is missing from D-016.
- "Catalytic loss" cannot be a task-3 mechanism class for this panel: 0 of 3,537 measured positions fall
  in a UniProt `Active site` annotation (D-302).
