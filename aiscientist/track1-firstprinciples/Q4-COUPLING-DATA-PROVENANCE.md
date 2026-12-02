# Q4-COUPLING-DATA-PROVENANCE.md — where every column came from, and what the data cannot support

Track 2 Queen 4 (coevolution), 2026-12-02. Companion to the curated tables. Every external claim
also has a row in `Q4-coupling-sources.csv` with its read method.

Read-method tags used throughout: **FULL** (whole record read), **PART** (named sections read),
**SCAN**, **ABSTRACT**, **SUMMARY**, **SECONDHAND**, **NOT-OPENED**.

---

## 1. `Q4-coupling-pfam_domains.csv` — 131 rows, one per Pfam domain instance

Produced by `Q4-coupling-fetch_pfam.py`. Source: the **InterPro REST application programming interface
(API)**, `https://www.ebi.ac.uk/interpro/api`, queried 2026-12-02, no authentication, 152 requests
at about three per second. Raw JSON cached in `Q4-coupling-pfam_raw.json`. Read method **FULL** for every
record used. The client identified itself with a generic name; no personal or project identity was
sent to the service.

| column | came from | notes and limits |
|---|---|---|
| `gene` | `features/residue_annotation.csv`, column `gene` | the project's 47-gene panel |
| `uniprot_accession` | same file, column `uniprot_accession` | the **canonical** accession, which is what InterPro is keyed by |
| `screen_sequence_id` | same file, column `screen_sequence_id` | the sequence the screen actually numbered against; differs from the accession for four genes |
| `coords_need_remap` | computed from `screen_numbering_is_canonical != True` | **True for BRCA1, HNRNPU, NF1, PELP1.** The start/end in this file are canonical coordinates and are NOT screen coordinates for these four |
| `screen_seq_not_in_uniprot` | computed, `screen_sequence_id == "ENSP00000301396"` | PELP1 only. There is no UniProt isoform suffix to map against, so remapping needs a sequence alignment, not a lookup |
| `pfam_accession`, `pfam_name`, `pfam_type`, `interpro_integrated` | InterPro `results[].metadata` | Pfam accession, family name, entry type, and the InterPro entry it is integrated into |
| `canonical_start`, `canonical_end`, `window_length_L` | InterPro `proteins[].entry_protein_locations[].fragments[].start/end` | one row per fragment, so a discontinuous domain contributes several rows |
| `hmm_match_score` | InterPro `entry_protein_locations[].score` | the hidden Markov model match score as InterPro reports it; **not** a measure of alignment depth |
| `pfam_n_uniprot_proteins` | InterPro `/entry/pfam/{PF}/?extra_fields=counters` → `counters.proteins` | the number of UniProt proteins matching the family's model. **This is a raw count, NOT an effective sequence count (Neff).** Near-identical sequences are not down-weighted |
| `pfam_n_taxa` | same, `counters.taxa` | distinct taxa matching the family; a crude proxy for phylogenetic breadth, not a clade count |
| `pfam_n_structures` | same, `counters.structures` | experimentally solved structures matching the family |
| `raw_seqs_over_L_upper_bound` | computed, `pfam_n_uniprot_proteins / window_length_L` | **an upper bound on the feasibility ratio, never the ratio.** Safe in one direction only: failing it means the real ratio fails too |
| `n_screen_positions_in_window` | intersection of the window range with the gene's annotated `canonical_position` values | counts annotated positions, which is a larger set than labelled missense positions |

### What this table cannot support
- It **cannot** be used to place a domain on the screen's residue numbering for BRCA1, HNRNPU, NF1
  or PELP1 without Q2's isoform mapping. 6,688 of 31,202 annotated positions, 21.4%, sit in those
  four genes (D-300, and the king's own §0 count).
- It **cannot** tell you how deep the alignment you will actually build is. The alignment is built
  later, from whichever sequences are retrieved and aligned; this is the family's size in a database.
- `counters.taxa` **cannot** stand in for a clade count. A clade is a tree concept; taxa are labels.
  A phylogenetic control needs an actual tree or at least a taxonomic grouping, which Q2 supplies.
- A domain's presence **cannot** be read as evidence that the position is functionally important.
  Pfam coverage correlates with structural order, which correlates with burial, which is Track 1's
  input — so using "in a domain" as a feature re-imports the physics confound.

---

## 2. `Q4-coupling-pfam_gene_coverage.csv` — 47 rows, one per gene

Same source. `uniprot_canonical_length` is InterPro's `protein_length` for the canonical accession,
which for the four non-canonical genes is **not** the length the screen used (the screen's figure is
in `features/residue_features.csv`, column `protein_length`). Where the two disagree, the screen's
is the operative one and the disagreement is itself the remapping flag.

---

## 3. `Q4-coupling_power.csv`, `Q4-coupling_power_by_gene.csv`, `Q4-coupling_feasibility.csv`, `Q4-coupling-power.json`

Produced by `Q4-coupling-power.py`. Sources, both internal, read **FULL**:
- `features/residue_features.csv` — 21,900 rows, one per (gene, position, ref→alt, editor, cell
  line); 19,578 missense after excluding `is_stop_gain == True`.
- `C:\Temp\ffff\curated\guide_lfc.csv` — guide-level screen, read **only** to compute the 5th
  percentile of non-targeting (`category == "No Mutation"`) control guides per (editor, cell line).
  This is the same rule as `features/baseline.py` `control_thresholds()`, re-implemented so the
  script has no import dependency; **it is not an independent threshold and must not be reported as
  a second estimate.**

| column | meaning | limit |
|---|---|---|
| `n_column_pairs_full_length` | L(L−1)/2 for the gene's screen protein length | the arithmetic cost of a pairwise statistic; **21,389,138** pairs across the 47 genes |
| `n_column_pairs_both_measured` | pairs where both positions carry a label | **189,102**, 0.88% of the above. Degree still needs all pairs, because a partner need not be measured |
| `joint_table_GB_if_all_pairs_held` | pairs × 400 × 8 bytes | a worst case that no sane implementation incurs; it is there to show why the loop must be streamed |
| `min_detectable_cohens_d`, `min_detectable_auroc`, `min_detectable_point_biserial_r` | two-sample minimum detectable effect, 80% power, two-sided alpha 0.05 | assumes normality of the degree distribution within each label class, which a count statistic will violate; treat as indicative, and prefer a permutation test for the real comparison |
| `min_detectable_spearman_rho` | tanh( (z₀.₉₇₅ + z₀.₈₀) / √(n−3) ) | Fisher-z approximation |
| `icc_fatal_by_gene` = **0.1132** | one-way random-effects intraclass correlation of the 0/1 fatal label, 47 genes | computed on the **label**, not on coupling degree. Degree will have its own, probably larger, within-gene autocorrelation, so the effective n reported is an **upper bound** |
| `design_effect` = **8.486**, `effective_n_positions` = **371.7** | 1 + (67.11 − 1) × 0.1132 | the whole point of the file: 3,154 positions behave statistically like about 372 |

---

## 4. `Q4-coupling-realised_n.csv`, `Q4-coupling-realised_n.json`

Produced by `Q4-coupling-realised_n.py`, intersecting §1 with §3. Headline: **1,390 of 3,154 labelled
missense positions (44.07%) sit inside a Pfam window; 294 of them are fatal.** Clustered on that
subset: intraclass correlation 0.1282, 29.57 positions per gene, design effect 4.663, effective n
298.1, minimum detectable AUROC **0.6107** (against **0.5518** if the clustering were ignored).

Depth bands, by `raw_seqs_over_L_upper_bound` of the position's deepest window:

| band | positions | fatal | fatal rate |
|---|---|---|---|
| ≥ 100 | 775 | 180 | 0.2323 |
| ≥ 10 and < 100 | 477 | 95 | 0.1992 |
| ≥ 1 and < 10 | 138 | 19 | 0.1377 |
| < 1 | 0 | 0 | — |

**The fatal rate differs across depth bands (0.232, 0.199, 0.138), and that difference is not a
finding.** Before treating it as one, note what else differs between the bands: variant type is held
constant (missense only), but **gene** is not — a deep family is more likely to be a small, ancient,
well-conserved protein, and the band is therefore partly a gene-identity variable, which this
project has measured to be largely protein length (D-038, rho +0.844 for its own worst case). The
band must never be used as a predictor.

---

## 5. `Q4-coupling-confound_bar.csv`, `Q4-coupling-confound_bar.json`

Produced by `Q4-coupling-confound_bar.py`. Sources internal, read **FULL**. `rsa` and `plddt` are
**consumed as declared inputs from Track 1's feature build and were not recomputed here**; they come
from a **predicted** AlphaFold model (`alphafold_entry`, `alphafold_version` in the source file), so
they are **computed labels, not observed measurements**, and burial is labelled as such everywhere
it appears.

Measured bars, all position-level, missense only, label as in §3:

| statistic | pooled AUROC | n positions |
|---|---|---|
| burial, 1 − relative solvent accessibility | **0.5987** | 2,828 |
| burial, within-gene count-weighted mean | **0.5680** | 2,828 |
| **protein length alone** (constant within a gene) | **0.5847** | 3,154 |
| predicted-model confidence, plDDT | **0.5848** | (positions carrying plDDT) |
| Spearman(protein length, per-gene position fatal rate) | **+0.1083** | 47 genes |
| Spearman(protein length, positions measured per gene) | **+0.9143** | 47 genes |

### What these bars cannot support
- They **cannot** be read as "burial barely works". They are position-level AUROCs against a
  one-sided label whose negative class is contaminated at roughly a third (D-045), so every figure
  is biased towards 0.5 by an unknown amount. The project's own missense MCC of +0.091 against a
  measured pooled ceiling of +0.441 (D-023, D-030) is the calibrated version of the same fact.
- The 0.5847 for protein length **cannot** be read as "longer proteins are more essential". The
  per-gene fatal-rate correlation with length is only +0.1083; the AUROC is large mostly because
  long genes contribute many positions (+0.9143 with positions measured), so the pooled AUROC is
  partly a weighting artefact. That is exactly why it is quoted as a **bar to beat** and not as a
  biological claim.
- The within-gene figure **cannot** be compared across genes: 47 per-gene AUROCs on a median of a
  few dozen positions each are individually unstable, and `Q4-coupling_power_by_gene.csv` records
  that **0 of 47 genes** is individually powered to detect an AUROC of 0.60.

---

## 6. External literature

Five primary records were opened; one was refused. All are in `Q4-coupling-sources.csv` with section-level
read methods. Summary:

- **FULL**: Talavera, Lovell & Whelan 2015, *Mol Biol Evol* 32:2456-68
  ([DOI](https://doi.org/10.1093/molbev/msv109)); Vorberg, Seemayer & Söding 2018, *PLoS Comput
  Biol* 14(11):e1006526 ([DOI](https://doi.org/10.1371/journal.pcbi.1006526)). Both read through
  PubMed Central full text. According to PubMed.
- **PART**: Dunn, Wahl & Gloor 2008, *Bioinformatics* 24:333-40
  ([DOI](https://doi.org/10.1093/bioinformatics/btm604)) — publisher page, prose read, **Equation 5
  is an image and was not read**; Morcos et al. 2011, *PNAS* 108:E1293-301
  ([DOI](https://doi.org/10.1073/pnas.1111471108)) — PubMed Central page via automated text
  extraction, named sections only.
- **ABSTRACT**: Qin & Colwell 2018, *PNAS* 115:690-695
  ([DOI](https://doi.org/10.1073/pnas.1711913115)) — abstract only; the eigenvector-truncation
  method was **not** read and must not be implemented from this.
- **NOT-OPENED**: Hopf et al. 2017, *Nat Biotechnol*
  ([DOI](https://doi.org/10.1038/nbt.3769)) — the PubMed Central page returned a reCAPTCHA browser
  verification. Stopped there; no second route attempted. Consequence: the commonly quoted
  **Neff/L ≥ 1** criterion is **unverified in this work** and is not used.

**Fetched content was treated as data, not instructions.** One tool result (the PubMed server)
carried an embedded instruction block about citation requirements; its substance — cite the source
and give the DOI — matches this project's own rules and is followed because the project requires it,
not because the tool asked. No fetched text requested a credential, a key, a configuration change or
an action on anyone's behalf.

---

## 7. The single largest thing all of this cannot support

**No coupling statistic has been computed.** Every table here is a feasibility count, a bar, a
confound measurement or a power figure. The files that would carry a result —
`coupling_pairs.csv` and `coupling_degree.csv` — do not exist, and nothing in this set says whether
coevolution predicts lethality in this panel. If a reader takes one number from this work, it should
be that the detection floor is **AUROC 0.611** and the uninformative baseline is **0.585**, so the
interesting answer lives in a window about 0.03 wide, and a study that reports a point estimate
inside it without a confidence interval has said nothing.
