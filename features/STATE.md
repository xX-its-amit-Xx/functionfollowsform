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
| **`measurement_adequacy.md` / `.csv`** | **THE DELIVERABLE.** Per gene: replicated changes, how many fatal in ≥1 line, P(zero), capability label, reliability verdict + interval, and what that permits. Replaces every gene list and exclusion list. |
| `zero_power.md`, `constant_sweep.md`, `scale_sensitivity.md`, `confound_check.md` | The four robustness checks. Read `constant_sweep.md` and `confound_check.md` before any per-gene claim. |
| `SOURCES.md` | Every source with endpoint, read tag and date; the three numeric scales and their UNVERIFIED status. |

Scripts, in dependency order: `map_uniprot.py` → `check_positions.py` → `resolve_isoforms.py` →
`build_reference.py` → `position_map.py` → `annotate.py ALL` → `build_features.py` → `baseline.py` →
`noise_ceiling.py`. `chemistry.py --selftest` checks the scales against D-014's own figures.
`annotate.py` caches per gene in `features/cache/`, so an interrupted run resumes.

## The six things that matter most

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

5. **NO gene exclusion survives — not one, from either stream (D-314 → D-317).** The deliverable is
   `features/measurement_adequacy.md`, **missense scope, all guides**: **37 shown capable** (every one on a
   fatal replicated *missense* change — checked, none is capable only via stop-gains), **6 not yet measured
   enough** (BAK1, CD81, HPRT1, HRAS, NRAS, PEX10), **4 NEVER MEASURED for missense** (KRAS, PMAIP1, RPS20,
   SNRPD1; three for *any* change — PMAIP1's only replicate is the stop-gain Q11Ter), **0 borderline,
   0 excluded.** The empty exclusion list is the result, not an omission.
   **Stating the scope dissolved the one borderline case.** PEX10's P(zero) is 0.0441–0.0509 under the
   all-changes scope — a knife-edge that flipped deterministically on the two-guide choice — but **0.0758
   under the missense scope**, comfortably not significant. Including stop-gains raises panel p (0.2889 vs
   0.2492) and so lowers the n a zero needs, which was the whole of the edge. Missense is the scope that
   matters, by D-304.
   **Method warning that touches every per-gene number either stream produced:** `960 of 4,534 strata
   (21.2%)` have three or more guides, so "take the first two" silently discarded a fifth of the replicate
   data — and for PEX10 it moved the conclusion. Pooled p shifts only 0.2576 → 0.2682, so nothing pooled is
   affected. `measurement_adequacy.py` uses all guides; `reliability_ci.md` still samples two.

   **The sharpest single fact in the map:** KRAS carries the panel's richest mechanism evidence (43 MaveDB
   score sets — abundance, activity, five named partners with ΔΔG) and is **never measured** for lethality
   here. The gene we can say most about mechanistically is the one we can say nothing about on the task the
   box scores. That is why task 3 needs a different oracle from tasks 1 and 2 (D-018) — a fact, not an
   argument. Every exclusion list in this
   project's history is withdrawn, including my own 13-gene task-1 list.
   - **A zero needs power.** Panel per-pair fatal rate is **0.173**, so a zero needs **n ≥ 16** replicate
     pairs to be significant at 0.05. Seven genes have zero fatal pairs in every line and none has enough
     pairs: PEX10's best line has 9 (P(zero) = 0.181), CD81 5, HRAS 3, BAK1 2, HPRT1/NRAS/PMAIP1 1 each.
     "Measured, no signal" and "not measured" are different, and all of ours are the second.
   - **Asking the right question gives 37 of 44 genes, not 13.** Is there ANY fatal signal in ANY cell line?
     My restrictive list was my ≥5 gate, not the data. The gate itself is a **protein-length gate**
     (fatal-pair count correlates **+0.844** with length).
   - **Aggregation error worth avoiding:** do not take a gene's best-*sampled* line. A gene essential in one
     line is tolerated in another (D-016), so the line with most measurements is not where lethality shows.
     MED12 has 52 pairs / 3 fatal in its best-sampled line and 10 fatal in another.
   - **Publish a measurement-adequacy map, not a gene list**: per gene × line, replicated changes, fatal
     calls, and whether that is enough to conclude anything. Genes are *capable*, *undetermined*, or
     (currently empty) *excludable*.
   - **Declare the bias:** a held-out set chosen by any of these gates is chosen largely by protein length
     and over-represents long multi-domain genes. Draw within length strata if balance matters, and state
     that short genes cannot currently be assessed.
   - Also still standing from earlier: zero genes are confidently below the 0.2 reliability floor; my
     YAP1/HA1E +0.586 is withdrawn; my D-308 per-gene table was inflated 6×; CUL3/POLR1C are retracted as
     "best picks" but are **undetermined, not excluded**.

6. **The quality axes are NOT anti-correlated (D-310) — my repeated claim is withdrawn.** Full intersection
   of five gates: observed 2 (ERBB2, PIK3CA) against **1.47 expected if independent**, ratio 1.36 — slightly
   *more* than independence, not less. Mean pairwise φ = **−0.041**. The near-empty intersection is
   arithmetic: two gates pass at only 27.7%. One real anti-correlation survives (structure × reliability
   φ = −0.429) and it is **protein length acting through measurement count**: structure-ok genes have median
   length 326 and 7 multi-guide changes, structure-not-ok 753 and 22.5. Short proteins are modelled well and
   offer few residues to target. **The honest headline is "most per-gene properties cannot be established at
   this measurement count", not "the panel's good properties are mutually exclusive"** — the first is fixable
   with more guides per change, the second would not be.

## The single most important thing a successor should know

**Every per-gene criterion this project built is downstream of protein length.** Length → targetable
residues → replicated changes → *whether label reliability can be established*, *how many fatal replicate
pairs exist*, AlphaFold confidence (via disorder), and ClinVar richness (via accumulation). Five apparently
independent axes, one upstream cause. Nine confident wrong answers were produced across two streams today
and **every withdrawal was a per-gene claim — nothing pooled has fallen.**

**But not every disagreement is an error.** Of ~a dozen discrepancies the two streams resolved, exactly two
were *scope* differences where both numbers were right and the fix was to state the scope: PMAIP1's
never-measured status (any change vs missense) and the CUL3/POLR1C fatal-pair counts (1 vs 2). A round was
spent on each assuming someone was wrong. **Check for a definitional difference before assuming an error.**

Three guards, all cheap, that would have caught almost all of them:
1. **Control for protein length** before reporting any per-gene comparison (below).
2. **State the scope on every count** — missense vs all changes, which cell line, which unit. Two of the
   day's disagreements were scope, not error, and one of them (missense scope) dissolved a borderline case.
3. **Sweep every constant you chose.** Perturbing an input is the only check for a structural artefact that
   needs no second reader — and the only one that would have caught the shared-keying failure, which two
   readers could not. See `features/constant_sweep.md` and `features/scale_sensitivity.md`.

## Before reporting ANY per-gene comparison

Control for **protein length** (D-311). `residue_features.csv` carries `protein_length` and
`n_distinct_changes_in_gene` on every row; `features/confound_check.py` computes the partial correlation.
Length predicts measured changes **+0.920**, replicated changes **+0.854** and confident structure
**−0.433**, so it manufactures apparent trade-offs. Two of our withdrawn claims were pure length
artefacts: structure × reliability raw −0.132 → partial **−0.038**, and replicated-changes × reliability
raw +0.204 → partial **+0.018**. That second one measures a distinction worth keeping: more replicated
changes do not make reliability *higher*, only *establishable*.

Cheaper than controlling afterwards: **normalise per-gene quantities by length**. A ClinVar *count*
correlates +0.905 with length; an annotation *fraction* correlates +0.109.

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
- **The three numeric scales are still UNVERIFIED** against their papers (`SOURCES.md`) and must be checked
  before any absolute figure reaches a spec or the dashboard. But this is **no longer load-bearing**
  (D-312): D-306's destabilisation result survives jittering every volume by ±10% (median 1.99x at the 60
  cut-off), replacing the scale with a side-chain heavy-atom count that needs no citation (1.72–2.17x),
  discarding magnitudes for rank order (1.47–2.19x), and sweeping the threshold from 10 to 100 Å³
  (1.41–2.15x). All 9 formulations exceed the interface probe's 1.15x.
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
