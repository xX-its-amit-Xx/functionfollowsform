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

4. **Only 13 of 44 genes can support task 1 at all, and 5 pass every gate (D-309).** My D-308 per-gene table
   was inflated **6×** — I collected one replicate pair per (change, editor, cell line), so one change with
   two guides contributed six pairs from the *same two sgRNAs*. Median gene has **13** distinct changes, not
   hundreds. Corrected, with Fisher-z intervals:
   - **Zero genes are confidently below the 0.2 reliability floor.** D-308's exclusion of CD81/PEX10/STEAP3/
     TNFSF10 is **withdrawn**. The criterion is **asymmetric**: it may INCLUDE a gene whose interval sits
     above the floor, never EXCLUDE one whose point estimate falls below it.
   - **Task-1-capable (≥5 fatal replicate pairs in some line), 13 genes:** BRCA1 12, BRCA2 10, MED12 10,
     SF3B1 10, EEF2 9, KPNB1 7, HNRNPU 6, PELP1 6, PIK3CA 6, ERBB2 5, NFE2L2 5, PEX6 5, TFRC 5.
   - **Passing both gates: ERBB2, HNRNPU, MED12, NFE2L2, PIK3CA.**
   - **CUL3 and POLR1C retracted** as best picks (5 and 7 changes; one fatal replicate pair each). ffff-cases
     and I recommended them from the same inflated counts — shared error, so agreement was not corroboration.
   - My **YAP1/HA1E +0.586 stays withdrawn** (2 fatal replicate pairs).
   - Per-gene-×-line *ceilings* remain NOT estimable; never quote the 63% or 95% figures.
   - D-307's **pooled** numbers are unaffected: per-line n is 711 distinct changes computed separately, so
     reliability 0.57–0.67 per line and the 0.441 ceiling stand.

5. **The quality axes are NOT anti-correlated (D-310) — my repeated claim is withdrawn.** Full intersection
   of five gates: observed 2 (ERBB2, PIK3CA) against **1.47 expected if independent**, ratio 1.36 — slightly
   *more* than independence, not less. Mean pairwise φ = **−0.041**. The near-empty intersection is
   arithmetic: two gates pass at only 27.7%. One real anti-correlation survives (structure × reliability
   φ = −0.429) and it is **protein length acting through measurement count**: structure-ok genes have median
   length 326 and 7 multi-guide changes, structure-not-ok 753 and 22.5. Short proteins are modelled well and
   offer few residues to target. **The honest headline is "most per-gene properties cannot be established at
   this measurement count", not "the panel's good properties are mutually exclusive"** — the first is fixable
   with more guides per change, the second would not be.

## What stands on the firmest ground

The **pooled** results are unaffected by the per-gene problems in D-308/309/310, because they rest on
thousands of rows rather than per-gene estimates:
- **D-306**: destabilisation dominates — buried polar group 2.29× (z=+8.20), buried bulk ≥60 Å³ 2.15×
  (z=+10.14), against biological interface 1.15×. On 2,181 fatal / 11,878 non-fatal missense rows.
  Independently reproduced by ffff-cases from MaveDB abundance assays (~12:1).
- **D-307**: pooled label reliability 0.636, task-1 ceiling MCC 0.441 (per-line n=711, computed separately).
- **D-300**: the numbering verification, 3,545/3,545 exact.
The **per-gene** layer is where this project's measurement runs out.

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
