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
3. **80.5% of labels rest on one guide, and that is the binding constraint**, not the features: ≥2 guides
   raises physics to +0.298 on identical features. The box's power to separate agents is limited by the
   screen. Recommendation to Amit: headline task 2 (continuous LFC, Spearman), always print per-protein
   fatal counts and variance.
4. **Structure is missing or untrustworthy where it is most needed.** Only 51.1% of rows have pLDDT ≥ 70.
   BRCA2 has no AlphaFold model at all. The genes richest in disease annotation are large disordered
   scaffolds, which is exactly where structure prediction fails.

## Open, and what I would do next

- **Interface column is DONE** (D-305), from PDBe's aggregation of experimentally observed contacts — 406 of
  3,552 measured positions (11.4%) at a biological interface, partner named per residue. Six genes have no
  PDB partner data: HNRNPU, PAX8, PEX10, PEX6, SLC25A28, SOX10. **But it does not rescue the baseline**:
  enrichment among fatal missense is only 1.15x (z=+2.15) and missense MCC moves +0.0906 → +0.0921. So
  D-304's monomer-blindness argument stays a *mechanism-level* explanation, not a measured one — do not
  cite it as validated. ffff-cases's rival explanation (80.5% single-guide noise swamps any effect) gained
  ground. Their cheap next test, not yet run: restrict to multi-guide labels and see whether structural
  quality starts to predict anything; if it stays flat where labels are cleaner, power is less of an
  explanation and the monomer argument gains.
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
