# Q4-SPEC-coupling.md — implementation specification for `coupling.py`

Track 2 Queen 4 (coevolution). Written 2026-12-02 for a worker who did not do the research. Read
`Q4-COUPLING-LIMITS.md` for why; this file is only what to build.

**Hard preconditions.** Do not start until all three hold:
1. `powershell -NoProfile -File D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1`
   returns **OK** or **WARN**. On **HALT**, stop and save state. Re-check between genes, not only at
   the start.
2. Q2 has delivered `track2-evolutionary/alignment_depth.csv` and the alignment FASTA files, and
   `track2-evolutionary/authenticate_msa.py` has exited **0**. If authentication has not passed, the
   human row of the alignment may not match the screen's reference sequence and every position index
   is unverified. Do not proceed on a warning; the assertion must have passed.
3. Q1 has delivered `track2-evolutionary/runtime/runnable.json`. Read its verdict for
   `coevolution_mi_apc` and `coevolution_plmdca` and obey it. If plmDCA is marked
   `unavailable`, build **Arm A only** and write `dca_score_or_null` empty everywhere — that is a
   specified outcome, not a failure.
4. **Never read `starter/sandboxes/ffff-proto5/private/`.** Development and all tuning happen on the
   validation box. Record in the output which box was used.

---

## 0. Vocabulary this spec uses

- **Alignment A**: Q2's orthologue alignment, one row per species, whole protein, with a species or
  clade label per row. Used for Arm A.
- **Alignment B**: Q2's Pfam family alignment, one row per family member, restricted to a domain
  window. Used for Arm B.
- **Column**: one alignment position. **Pair**: an unordered pair of columns (i, j).
- **Neff**: effective sequence count after reweighting (§2.1).
- **MI**: mutual information between two columns, in bits.
- **APC**: average product correction (§2.3). **MI-APC** is MI minus APC.
- **Degree**: for one position, the number of partners whose corrected score exceeds that position's
  null threshold (§5).

---

## 1. Inputs

| path | what is read | required |
|---|---|---|
| `C:\Temp\ffff-track2\msa\<gene>.A.fasta` | Alignment A, aligned, human row first, header carries species and clade | yes for Arm A |
| `C:\Temp\ffff-track2\msa\<gene>.B.fasta` | Alignment B, one file per (gene, Pfam accession, window) | yes for Arm B |
| `track2-evolutionary/alignment_depth.csv` | per (gene, canonical_position, source): `n_seqs, n_eff, gap_frac, n_clades, depth_ok, detection_floor` | yes |
| `track2-evolutionary/alignment_sources.md` | the accession actually used per gene, for the isoform check | yes |
| `aiscientist/track1-firstprinciples/Q4-coupling-pfam_domains.csv` | the 131 domain windows, canonical coordinates, with `coords_need_remap` and `raw_seqs_over_L_upper_bound` | yes for Arm B |
| `features/residue_features.csv` | `gene, position, canonical_position, ref_aa, alt_aa, editor, cell_line, lfc_mean, n_guides, is_stop_gain, protein_length, rsa` | yes, for scoring only |
| `C:\Temp\ffff\curated\guide_lfc.csv` | control guides, `category == "No Mutation"`, for the 5th-percentile threshold per (editor, cell_line) | yes, for scoring only |

**The screen is touched only at the scoring step (§7).** No screen quantity may enter the coupling
statistic, the null, or the threshold. If you find yourself selecting a null percentile that improves
the score, you have broken the track's claim to independence.

---

## 2. Arm A — mutual information with average product correction

Runs on Alignment A, whole protein, every gene.

### 2.1 Sequence reweighting (do this first; it is not optional)
For each sequence *s*, let `m(s)` be the number of sequences in the alignment (including *s*) whose
ungapped sequence identity to *s* is at least **θ = 0.80**. The weight is `w(s) = 1 / m(s)`, and
`Neff = Σ_s w(s)`. Every count below is a **weighted** count using `w(s)`.

Why 0.80 and not 0.62 or 0.90: it is the value used by the primary direct-coupling-analysis
implementation whose depth guidance we rely on (Morcos et al. 2011 report Meff "after applying
sampling correction for > 80% identity"). **Sweep it** over {0.62, 0.70, 0.80, 0.90} and record every
headline number at every value in `coupling_sweep.md`. A result that only exists at one θ is not a
result. Nothing may be *chosen* by the score (§7).

### 2.2 Mutual information per pair
Alphabet: the 20 amino acids plus one gap symbol = 21 states. For columns i and j, using weights:

```
f_i(a)     = Σ_s w(s)·[x_s,i = a] / Neff
f_ij(a,b)  = Σ_s w(s)·[x_s,i = a and x_s,j = b] / Neff
MI(i,j)    = Σ_{a,b} f_ij(a,b) · log2( f_ij(a,b) / (f_i(a)·f_j(b)) )      over a,b with f_ij > 0
```

Pseudocount: add `λ = 1/Neff` to every one of the 21×21 joint cells before normalising, and the
matching `21·λ` to the marginals, so a cell seen zero times does not make the logarithm undefined
and a tiny alignment does not report spurious certainty. Record λ's value in the output metadata.

**Column exclusion, applied before any pair is formed, and all three counts reported:**
- gap fraction (weighted) > **0.50** → excluded;
- fewer than **2** distinct non-gap amino acids (an invariant column) → excluded, because MI with an
  invariant column is identically zero and including it dilutes every average in §2.3;
- `depth_ok == False` in `alignment_depth.csv` → excluded.

### 2.3 The average product correction
Let `n` be the number of retained columns, `MI(i,·)` the mean of `MI(i,k)` over all retained `k ≠ i`,
and `⟨MI⟩` the mean of `MI(i,k)` over all retained pairs. Then:

```
APC(i,j)   = ( MI(i,·) · MI(j,·) ) / ⟨MI⟩
MI_APC(i,j) = MI(i,j) − APC(i,j)
```

**Verify this formula against the PDF of Dunn, Wahl & Gloor 2008, *Bioinformatics* 24(3):333-40
(DOI 10.1093/bioinformatics/btm604) before you ship.** The paper's Equation 5 is rendered as an image
on the publisher's web page and was **not** read during this specification; only the definition
`MIp(a,b) = MI(a,b) − APC(a,b)` and the prose description of the correction were read. If the PDF
disagrees with the formula above, the PDF wins, and say so in the output metadata.

### 2.4 Cost, measured
21,389,138 unordered column pairs across the 47 genes at full length (`Q4-coupling_feasibility.csv`).
Hold **one** 21×21 joint table at a time, or vectorise per column pair block; the "all pairs held at
once" column in that file exists only to show why you must not. Expected shape: a per-gene loop
writing one Parquet or CSV shard per gene to `C:\Temp\ffff-track2\coupling\<gene>.A.csv`, then a
filter step into the repository table. **D: has under 4 GB free; nothing bulky goes in the repo.**

---

## 3. Arm B — pseudolikelihood direct coupling analysis on domain windows

Runs on Alignment B, one window at a time. **Skip a window unless all hold:**
- `raw_seqs_over_L_upper_bound ≥ 10` in `Q4-coupling-pfam_domains.csv` (there are 131 windows; the bands are
  in `Q4-coupling-realised_n.json`), **and**
- Q2's realised `n_eff` for that window's columns has median ≥ **250**, the value Morcos et al. 2011
  report as *"already sufficient to reach TP rates close to one"*, **and**
- Q1's verdict for `coevolution_plmdca` is not `unavailable`.

Score per pair: the Frobenius norm of the 20×20 coupling block after zero-sum (Ising) gauge fixing,
then APC applied to that score matrix exactly as in §2.3. Regularisation: L2 on the couplings with
λ_pair = 0.01·(L−1) and on the fields λ_field = 0.01, and **report both values**; sweep λ_pair over
{0.1·(L−1), 0.01·(L−1), 0.001·(L−1)}.

If a window fails to converge in 500 iterations, write `dca_score_or_null` empty for its pairs and
record the window in `coupling_skipped.csv` with the reason. **A silent skip is a defect.**

---

## 4. The four nulls

For each gene (Arm A) and each window (Arm B), compute the null distribution of the corrected score
and store its 95th percentile per pair-stratum. Run **N1 and N3 always**; N2 and N4 if time allows,
and say which ran.

- **N1, within-clade column permutation.** Partition sequences by the clade label in the FASTA
  header. Independently for each column, permute its values **among the sequences inside each clade
  only**. Recompute MI-APC. Repeat **R = 200** times (R = 20 if wall time forbids, and say so).
  This destroys all real coupling while keeping clade membership and each column's composition.
  *Leaves untouched:* between-clade structure.
- **N2, clade-balanced subsampling.** Draw `k = min over clades of that clade's size` sequences from
  each clade, recompute, repeat 200 times. **Report this as a stability check, never as a
  phylogenetic control** — the primary record states the noise sources cannot be modified
  independently by subsampling (Vorberg et al. 2018, Introduction).
- **N3, entropy-matched pair null.** Compute each retained column's reweighted Shannon entropy
  `s_i = −Σ_a f_i(a)·log f_i(a)`. For a pair (i, j), its matched null set is every retained pair
  (p, q) with `|s_p − s_i| ≤ 0.05·range(s)` and `|s_q − s_j| ≤ 0.05·range(s)`, excluding pairs
  sharing a column with (i, j). `null_p95` is the 95th percentile of MI-APC over that set. If the
  matched set has fewer than **100** members, widen the tolerance in steps of 0.05·range and record
  the tolerance actually used per pair. Motivation: the expected score under no coupling scales with
  the product of the square roots of the two column entropies (Vorberg et al. 2018, Eq 1), and
  entropy noise was measured there as *"roughly two times larger than that of the phylogenetic
  noise"*. Note in the output that Eq 1 was derived for a Markov-random-field contact score, so
  applying it to raw MI is an **extrapolation**.
- **N4, tree-preserving generative null.** Simulate sequences down the gene's own estimated tree
  under a site-independent model (no pairwise couplings), matching per-column marginals, then
  recompute. This is the only null that cleanly isolates "what the tree alone produces". Design
  follows CCMgen (Vorberg et al. 2018). Expensive; optional; if skipped, say so explicitly in
  `COUPLING-LIMITS.md`'s results section rather than omitting it.

`survives_null` is **True** only if the pair's score exceeds the 95th percentile of **every** null
that ran. Record which nulls ran in the metadata; a `survives_null` computed from one null is not
the same column as one computed from three, and conflating them is the kind of silent change this
project has been bitten by.

---

## 5. Degree

For position *p* in gene *g*:
- `n_partners_above_null` = number of pairs (p, q) with `survives_null == True`;
- `strongest_partner` = the q maximising the corrected score, and `strongest_score`;
- `degree_norm` = `n_partners_above_null / (n_retained_columns − 1)` for that gene.

**Use `degree_norm`, not the raw count, in every comparison.** The raw count grows with protein
length because a position has L−1 candidate partners, and this project measured that every per-gene
criterion it built was downstream of protein length (DECISIONS.md D-038, rho +0.844). Report the raw
count too, so the normalisation is auditable.

---

## 6. Outputs

Write to `aiscientist/track2-evolutionary/` (and, per this queen's instruction, mirror the
documentation into `aiscientist/track1-firstprinciples/` with a `Q4-` prefix).

**`coupling_pairs.csv`** — exactly these columns, in this order:
```
gene, pos_i, pos_j, source, mi_apc, dca_score_or_null, n_eff_pair, null_p95, survives_null
```
- `source` ∈ {`A`, `B:<PFxxxxx>`}; `pos_i < pos_j`, both in **screen canonical numbering**, not
  alignment column index; `n_eff_pair` = min(Neff of column i, Neff of column j);
  `dca_score_or_null` empty when Arm B did not run for that pair.
- Size control: write the full table to `C:\Temp\ffff-track2\coupling\`, and put in the repository
  only pairs with `survives_null == True` **plus** a uniform 1-in-1000 random sample of the rest
  (seed recorded), so the null's shape stays auditable without 21 million rows on a disk with under
  4 GB free. State the filter in the file's header comment.

**`coupling_degree.csv`** — exactly these columns:
```
gene, canonical_position, source, n_partners_above_null, degree_norm, strongest_partner,
strongest_score, n_eff, n_retained_columns, depth_ok, nulls_applied
```

**`coupling_skipped.csv`**: `gene, source, window, reason` — one row per gene or window not computed.

**`coupling_sweep.md`**: every headline number at every value of θ, λ_pair, R and the N3 tolerance.

**`COUPLING-LIMITS.md`**: take `Q4-COUPLING-LIMITS.md` and add a results section. Do not rewrite the
limits; add to them.

---

## 7. Scoring — the only place the screen is touched

Label: a (gene, canonical_position) is **fatal** if any missense change at it has `lfc_mean` below
the 5th percentile of non-targeting control guides for that same (editor, cell_line); stop-gains
excluded (`is_stop_gain == True` dropped). This is `features/baseline.py` `control_thresholds()`;
re-use it, do not re-derive it, and do **not** report it as an independent estimate.

Report, in this order, all of them, no cherry-picking:

1. **Pooled AUROC** of `degree_norm` against the fatal label, with a bootstrap confidence interval
   **clustered by gene** (resample genes, not positions — resampling positions understates the
   interval by roughly the square root of the design effect, 8.49, so about three-fold).
2. **Within-gene AUROC**, count-weighted mean of the per-gene AUROCs, and the
   **pooled minus within-gene** gap. That gap is the part of the pooled number that is gene
   identity rather than residue biology.
3. **Partial** association of `degree_norm` with the label controlling for reweighted column entropy
   `s_i`, and separately controlling for burial (1 − `rsa`, a **computed** label from a **predicted**
   AlphaFold model). If the association vanishes on either control, the headline sentence is
   "coupling degree adds nothing beyond conservation" or "...beyond burial", and that sentence
   **ships**.
4. The same three on the **775 positions in the deepest windows** (`raw_seqs_over_L_upper_bound ≥
   100`, `Q4-coupling-realised_n.json`), where the statistic has its best chance.
5. **Missense MCC** at the project's standard operating point (threshold set so the predicted
   positive count equals the actual fatal count), for comparability with the +0.091 physics baseline
   against the +0.441 **pooled** label-noise ceiling (D-023, D-030). Label it pooled.

### Pre-registered bars. Write these down before you look.
| bar | value | source |
|---|---|---|
| minimum detectable AUROC, clustered effective n | **0.611** | `Q4-coupling-realised_n.json`, `Q4-coupling-power.json` |
| protein length alone, pooled AUROC | **0.585** | `Q4-coupling-confound_bar.json` |
| burial, pooled AUROC | **0.599** | same |
| burial, within-gene AUROC | **0.568** | same |

A pooled AUROC **below 0.611** is **not a finding**; report it as "below the detection floor". A
pooled AUROC between 0.585 and 0.611 is **not distinguishable from protein length**. Say so in those
words.

---

## 8. If the result is null — the shipped negative

Write it. Do not drop it. The template, with the brackets filled from your own run:

> Coupling degree (mutual information with average product correction, sequence reweighting at
> θ = 0.80, N1 + N3 nulls at R = 200) was computed for [N] positions across [k] genes. Pooled AUROC
> against the fatal label was **[X]** (95% CI [L]–[U], bootstrap clustered by gene); within-gene
> count-weighted AUROC **[Y]**; after partialling on reweighted column entropy, **[Z]**. The minimum
> detectable AUROC on the clustered effective sample of [n_eff] positions (design effect [D] from an
> intraclass correlation of the fatal label by gene of [ICC]) was **0.611** at 80% power and
> two-sided alpha 0.05. Protein length alone reaches pooled AUROC 0.585 and burial 0.599. The
> measure is a position-level Mann-Whitney AUROC against a one-sided label whose negative class is
> contaminated at an editing-failure rate of roughly a third (D-045). **This design could not have
> detected an AUROC below 0.611; a result in that range is an absence of power, not an absence of
> effect.**

Then ship the skill `aiscientist/skills/evo_coupling.py` anyway, returning `no_coupling_evidence`
as its only verdict for positions below floor, with the floor and the null in its own output — so a
consuming agent cannot read the number without seeing its limit.

---

## 9. Failure modes, each with its required response

| failure | how it shows | what to do |
|---|---|---|
| **Alignment keyed to the wrong isoform** | Q2's assertion fails, or the human row disagrees with `ref_aa` at any position | **Stop.** Do not proceed on a warning. 594 labelled positions in BRCA1, HNRNPU, NF1, PELP1 depend on this; InterPro's domain coordinates in `Q4-coupling-pfam_domains.csv` are canonical and are flagged `coords_need_remap` |
| **PELP1 specifically** | screen sequence is `ENSP00000301396`, an Ensembl protein with no UniProt isoform | map by sequence alignment, not by accession lookup; if that fails, exclude PELP1 and record the exclusion with its position count |
| **Alignment column ↔ screen position off-by-one** | degree appears at positions the screen never measured, or the strongest partner is at a gap | assert, per gene, that every `canonical_position` in `residue_features.csv` maps to a non-gap character in the human row equal to `ref_aa`. Exit non-zero on any mismatch |
| **Invariant columns left in** | ⟨MI⟩ collapses, APC becomes meaningless, every pair "survives" | exclude invariant columns before APC (§2.2) and report how many were excluded per gene |
| **Degree correlates with length** | Spearman(degree_raw, protein_length) is large | use `degree_norm`; report both correlations; if `degree_norm` still correlates with length, the finding is a length finding (D-038) |
| **Degree correlates with entropy** | the partial association in §7.3 vanishes | that is the expected outcome given the literature; **report it as the headline**, not as a limitation |
| **Null percentile chosen after seeing the score** | any change to R, θ, the N3 tolerance or the percentile made after a scoring run | void the run. Record every constant in `coupling_sweep.md` before scoring, and score once per configuration |
| **Memory or time blows up** | a long gene (BRCA2 3,418; NF1 2,818; MED12 2,177) stalls | stream per gene, write each gene's shard to `C:\Temp\ffff-track2\` before starting the next, skip finished genes on retry, re-check the resource guard between genes |
| **Resource guard reads HALT mid-run** | guard exit code 2 | finish the current gene's shard, write it, stop, leave a note of the next gene. Resumable by construction |
| **Two nulls disagree** | a pair clears N1 but not N3 | `survives_null` requires **all** nulls that ran; report the per-null survival fractions separately. Agreement between N1 and N2 is **not** corroboration — both are permutation nulls on the same alignment and share their inputs (D-034) |
| **The test box is touched** | any read under `starter/sandboxes/ffff-proto5/private/` | the skill is void. Record which box every number came from |

---

## 10. Acceptance criteria

The deliverable is accepted when:
1. `coupling_pairs.csv` and `coupling_degree.csv` exist with **exactly** the columns in §6, and the
   repository copy's filter is stated in its header.
2. `coupling_sweep.md` records every constant at every swept value, timestamped **before** the
   scoring run.
3. `COUPLING-LIMITS.md` carries the three causes, the nulls that actually ran, the per-null survival
   fractions, and the before-and-after numbers.
4. The five scoring reports of §7 are all present, including the ones that are unflattering.
5. Every number is accompanied by its measure, and every zero by the measure that produced it.
6. The "what this cannot say" section is present, specific, and longer than one paragraph.
7. If the result is null, §8's paragraph is in the file with its denominator filled in.
