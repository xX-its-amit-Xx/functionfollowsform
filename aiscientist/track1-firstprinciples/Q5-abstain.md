# Q5 — The abstention channel, calibrated

Track 1, queen question 5. 2026-12-02. All numbers in this file were **computed by me in this
unit** from repository-local curated files plus one external database (MobiDB), with the measure
stated beside each. Nothing was tuned against `ffff-proto5`; its `private/` was never opened.

---

## Words spelled out, because a document is read alone

- **Missense change** — one amino acid swapped for a different one. A **stop-gain** cuts the
  protein short instead; stop-gains are excluded from everything here (D-023).
- **LFC, log fold change** — how much the population of cells carrying a change shrank or grew
  across the screen, on a doubling scale. Negative means cells were lost.
- **MCC, Matthews correlation coefficient** — scores a yes/no prediction using all four boxes of
  the confusion matrix (true and false, positive and negative). It sits near zero for any constant
  answer, so unlike accuracy it cannot be won by saying "nothing is fatal". It is **undefined**,
  not zero, when the prediction is constant — a distinction that turns out to matter here.
- **Fixed fatal budget** — the predictor is allowed to call exactly as many changes fatal as there
  really are fatal changes in that group. Every predictor then gets the same number of guesses, so
  none wins by being more or less trigger-happy.
- **pLDDT** — AlphaFold's own per-residue confidence in a **predicted** structure, 0 to 100. It
  estimates how closely the prediction would match a real structure at the level of the backbone
  alpha-carbon.
- **RSA, relative solvent accessibility** — the fraction of a residue's surface still touching
  water once the protein is folded. Below 0.25 we call it buried.
- **Intrinsic disorder** — a stretch of protein that does not fold into one fixed shape on its own.
  It is not a bad structure; it is the absence of a single structure. A dihedral angle reported for
  such a stretch describes one frame of a shuffling ensemble, so it is not a conformation at all.
- **MobiDB** — a public database that collects disorder annotations per protein: predictions,
  curated experimental annotations, and which residues were actually seen in deposited structures.
- **MobiDB-lite** — the consensus of **eight** sequence-based disorder predictors, tuned for few
  false positives on long disordered regions. Its input is the amino-acid sequence; it never sees
  an AlphaFold model.
- **DisProt** — a manually curated database of disorder **measured** experimentally, not predicted.
  It reaches us through MobiDB's `curated-disorder-priority` field.

---

## The one-line answer

**Physics has nothing to say about 10,215 of 19,578 missense rows (52.2%), and saying so does NOT
measurably raise the score.** On the project's declared headline measure — mean missense MCC over
scorable (gene × editor × cell line) groups at the 5-fatal/20-total gate (D-038) — the best
three-witness abstention gate moves the score from **+0.0985 to +0.1119** on the 93 groups where
both numbers are defined. That is **+0.0133**, which is **3.0% of the +0.441 pooled ceiling**
(D-030). It is **not distinguishable from zero**: 17 groups improve, 11 get worse, 65 do not move
(two-sided sign test p = 0.34); it falls to **+0.0048** when the three largest contributors are
dropped; and its single biggest contributor is **SOX10/A375 at +0.4812 on 7 fatal calls**, which is
the YAP1 trap D-308 already withdrew once.

**On the size-weighted measure it is worse than that: abstention LOSES, in all ten variants
tested.** Pooling the same groups into one confusion matrix, the baseline scores **+0.1693** and
the best abstention variant **+0.1202**. The trade is explicit in the counts: true fatal calls fall
from **531 to 367** while false positives fall from **1,210 to 931**. At a 12% fatal base rate,
MCC is dominated by the true positives, so buying 279 fewer false alarms with 164 fewer real
catches is a bad trade.

**The agenda's premise is false in this box, and one number says why.** The premise was that moving
the fatal budget off rows we cannot speak about and onto rows we can raises the score with no new
biology. That only works if the abstained rows are much poorer in fatal changes than the kept rows.
Measured: the abstained rows carry **11.41%** fatal, the kept rows **12.90%**, the whole surrogate
set **12.16%** (measure: rows of scorable groups, fatal = LFC below that editor and cell line's 5th
percentile of non-targeting control guides). There is almost nothing for the budget to move.

**What the channel does buy, measurably.** It silences the skill completely on 12 of 105 scorable
groups where the physics baseline averaged **+0.0056** — and on the six NFE2L2 groups inside that
12, the baseline was **negative in every one** (−0.0682, −0.0162, −0.0071, −0.0633, −0.0682,
−0.0682). NFE2L2's median pLDDT over its measured positions is **40.03** and only 21.3% of them
reach 70; every one of its 282 missense rows sits inside a **curated, experimentally measured**
disorder region. So the honest value of the abstention channel is not a higher number. It is that
a worse-than-chance predictor stops producing confident output, and the reason is printed per row.

---

## Who is scored, and on what

`ffff-val`, the validation box, **does not exist** — it is the backlog's top blocker. So the
headline above is measured on a **surrogate validation set**: the **44 panel genes that are not
`ffff-proto5` targets**. BRCA1, HNRNPU and MED12 are flagged per row in `Q5-abstain.csv`
(`in_proto5_target_gene`) and excluded from every score, curve and sweep in this file. **This is
not the ffff-val number and must not be quoted as one.** When `ffff-val` exists, re-run
`Q5-variants.py` against it; the gates need no change.

| | |
|---|---|
| rows | 19,578 missense (gene × position × ref→alt × editor × cell line), stop-gains excluded |
| surrogate set | 16,729 rows, 44 genes (panel minus BRCA1, HNRNPU, MED12) |
| fatal label | LFC below the 5th percentile of that (editor, cell line)'s non-targeting control guides, read from `features/baseline_results.json` |
| group | (gene, editor, cell line), as `features/baseline.py` defines it |
| gate | **5 fatal / 20 total** (D-038 — the gate is quoted with the number, always) |
| scorable groups | 105 of 264 |
| budget | each group's own fatal count; abstained rows are predicted negative and cannot consume budget |
| predictor | `features/baseline.py` `score_physics`, missense branch — the measured +0.091 baseline |
| ceiling | **+0.441 pooled** (D-030/D-307), measured panel-wide by using one guide's fatal call to predict another's. **Not** measured for this 44-gene subset, so it is a reference line, not this subset's own ceiling (HIERARCHY.md rule 4) |

The baseline reproduces as **+0.0879** mean MCC over all 105 scorable groups of the surrogate set,
against the recorded **+0.091** for the whole panel. That is agreement, not corroboration: it is the
same scoring code on an overlapping row set, which under D-034 counts as **one** estimate.

---

## Coverage versus the score: the whole curve, every constant swept

Full table in `Q5-abstain_witnesses.csv`. Coverage is the fraction of rows in scorable groups the
skill will speak about. "Hard" means the authentication and measurability gates below, which no
operating point may switch off.

| gate | coverage | mean MCC, paired basket | baseline, same basket | gain | pooled MCC | groups silenced |
|---|---|---|---|---|---|---|
| none (baseline) | 1.000 | 0.0879 | 0.0879 | — | **0.1693** | 0 |
| hard only | 0.806 | 0.0885 | 0.0896 | −0.0011 | 0.1111 | 6 |
| hard + pLDDT ≥ 70 | 0.479 | 0.0858 | 0.0896 | **−0.0038** | 0.1074 | 6 |
| hard + MobiDB-lite | 0.634 | 0.0889 | 0.0896 | −0.0007 | 0.1119 | 6 |
| hard + curated disorder | 0.705 | 0.0967 | 0.0985 | −0.0018 | 0.1129 | 12 |
| hard + MobiDB + curated | 0.582 | 0.1038 | 0.0985 | +0.0053 | 0.1175 | 12 |
| hard + pLDDT70 + MobiDB | 0.475 | 0.0953 | 0.0896 | +0.0056 | 0.1141 | 6 |
| **hard + pLDDT70 + MobiDB + curated** | **0.460** | **0.1119** | **0.0985** | **+0.0133** | 0.1202 | 12 |
| … + "no Track 1 rule fires" | 0.328 | 0.1029 | 0.0985 | +0.0044 | 0.1198 | 12 |
| pLDDT ≥ 50 instead of 70 | 0.502 | 0.1103 | 0.0985 | +0.0118 | 0.1196 | 12 |
| pLDDT ≥ 90 instead of 70 | 0.292 | 0.0906 | 0.0985 | **−0.0080** | 0.1111 | 12 |

Four things the sweep settles.

1. **Every single witness, used alone, loses.** pLDDT ≥ 70 alone costs −0.0038. MobiDB-lite alone
   costs −0.0007. Curated disorder alone costs −0.0018. Only the combination gains anything. So
   "abstain where the structure is low-confidence" — the obvious move, and the one D-020's floor
   invites — is **not** a free win. Had I reported the pLDDT gate alone as the deliverable, I would
   have shipped a channel that lowers the score.
2. **The pLDDT floor is not monotone and 70 is near its best.** 0 → +0.0998, 50 → +0.1023,
   70 → +0.1029, 90 → **+0.0788** (this sweep includes the rule-class gate; see
   `Q5-abstain_curve.csv`). Abstaining harder eventually destroys the gain, because above 90 the
   remaining rows are too few to carry the budget.
3. **The flattering measure flatters, exactly as predicted, and must be refused.** Scoring only the
   rows the skill speaks about — recomputing the budget inside the subset — gives +0.1156 at the
   pLDDT-70 setting and **+0.1577 at pLDDT 90, where the honest measure says the gate is losing
   0.0080**. A subset score is not comparable to an all-rows score: the class balance, the row count
   and the budget all change with the subset. `Q5-abstain_curve.csv` carries it under the column
   name `mean_mcc_subset_only_FLATTERING` so that nobody quotes it by accident.
4. **The two aggregations disagree in sign, and that is the result.** Mean-of-groups says +0.0133;
   pooled says −0.0491. Mean-of-groups gives SOX10/A375 (7 fatal calls) the same weight as SF3B1
   (152 fatal calls across six groups). Neither aggregation is wrong; the honest report names both,
   and the direction of the answer depends on which the harness scores.

### Where the gain lives, per gene, with each gene's fatal-call count (D-308)

Mean per-group gain at the recommended operating point. Full table `Q5-abstain_per_gene.csv`.

| gene | mean gain | groups | fatal calls | gene | mean gain | groups | fatal calls |
|---|---|---|---|---|---|---|---|
| SOX10 | **+0.4812** | 1 | **7** | PELP1 | 0.0000 | 6 | 74 |
| CUL3 | +0.0636 | 6 | 92 | PEX6 | 0.0000 | 6 | 35 |
| ARNT | +0.0429 | 6 | 46 | PIK3CA | 0.0000 | 6 | 127 |
| FBXO42 | +0.0325 | 6 | 78 | POLR1C | 0.0000 | 6 | 45 |
| SLC25A28 | +0.0262 | 4 | 40 | TNFSF10 | 0.0000 | 2 | 10 |
| ERBB2 | +0.0240 | 4 | 26 | HPRT1 / NF2 / PAX8 | 0.0000 | 5 / 4 / 1 | 30 / 25 / 5 |
| TFRC | +0.0199 | 6 | 67 | EEF2 | −0.0075 | 5 | 119 |
| KPNB1 | +0.0110 | 6 | 109 | NF1 | **−0.0342** | 6 | **213** |
| SF3B1 | +0.0040 | 6 | 152 | BAX | **−0.2417** | 1 | **5** |

The two extremes are both single groups with 5 and 7 fatal calls. The gene with the most fatal
calls in the comparison, NF1 (213), **loses** 0.0342. The only gain I would defend is CUL3's
+0.0636 over six groups and 92 fatal calls — and CUL3 is a gene this project has already retracted
conclusions about twice (D-034, D-038).

---

## What decides the third value: the gates, in precedence order

Row counts are over all 19,578 missense rows. Reasons are recorded as a semicolon-joined list in
`Q5-abstain.csv`, so a row can carry several and the harness can re-derive any operating point
without re-running anything.

**Tier 0 — authentication. Not an abstention: a refusal to run.**
The four genes whose screen numbering is not UniProt canonical (D-300) are asserted mechanically in
`Q5-build_abstain.py::assert_accessions`, which raises `AuthenticationError` and exits rather than
returning a shifted answer:

| gene | screen sequence the screen counts along | UniProt canonical length | shift |
|---|---|---|---|
| BRCA1 | `P38398-7`, 1,884 aa | 1,863 | −21 |
| HNRNPU | `Q00839-2`, 806 aa | 825 | +19 |
| NF1 | `P21359-2`, 2,818 aa | 2,839 | +21 |
| PELP1 | `ENSP00000301396`, 1,180 aa | 1,130 | −50 |

**The damage is measured, not asserted.** MobiDB holds the canonical accession only. Looking the
disorder call up by **screen** position instead of canonical position changes the answer for **384
of 2,634 rows (14.6%)** of these four genes (`unshifted_lookup_damage` in
`Q5-abstain_numbers.json`). The wrong answer is confident and silent, which is why the check is
code and not a comment. Separately, all **47 of 47** MobiDB record lengths match our recorded
canonical lengths (`Q5-disorder_check.csv`), which authenticates the mapping itself.

**Tier 1 — hard gates. No measurement exists; no operating point may switch these off.**

| reason | rows | what it means |
|---|---|---|
| `no_structure_model` | 2,070 | no AlphaFold model at all — **BRCA2** (3,418 aa), plus the NF1 and PELP1 rows with no modelled residue |
| `annotation_not_usable` | 2,070 | **identical row set** to the above |
| `no_structural_measure` | 2,070 | **identical row set** to the above |
| `no_canonical_position` | 96 | no canonical counterpart — PELP1 only |
| `ref_aa_mismatch_vs_screen_sequence` | 0 | the reference residue disagrees with the screen sequence. Zero rows: D-300 verified 3,545/3,545 |
| `structure_residue_identity_mismatch` | 0 | the model's own residue identity disagrees with the reference. Zero rows **among rows that have a model** |

**Three of those names are one fact.** `no_structure_model`, `annotation_not_usable` and
`no_structural_measure` fire on **exactly the same 2,070 rows** (`identical_row_sets: true` in
`Q5-abstain_numbers.json`). Reporting them as three reasons would be the D-034 failure — one
witness speaking three times. They are kept as three columns because they test different things
and will diverge on another box; they are counted as one.

**Two of those gates fire on zero rows, and the zero is a property of the measure.**
`structure_residue_identity_mismatch` is 0 **of rows that carry a structure at all** — it cannot
fire where there is no model, so it is silent on precisely the 2,070 rows most at risk. It also
cannot detect a whole-sequence offset that happens to land on a residue of the same type; roughly
1 in 20 shifts of a single position will match by chance for a common residue. A clean identity
check is evidence that the per-residue join is right, **not** that the right isoform was chosen.
That is what the Tier-0 accession assertion is for, and the two checks are not interchangeable.

**Tier 2 — structural confidence (one witness).**

| reason | rows | source |
|---|---|---|
| `plddt < 70` | 7,677 at the recommended gate | AlphaFold **predicted** model confidence |

Verbatim from the primary record, Tunyasuvunakool et al. 2021, *Nature* 596:590–596, section
"Model confidence and added coverage", read **FULL** via PubMed Central:
> "A lower cut-off of pLDDT > 70 corresponds to a generally correct backbone prediction"

and, section "Regions without a confident prediction":
> "our current interpretation of regions in which AlphaFold exhibits low pLDDT is that they have
> high likelihood of being unstructured in isolation. In the current dataset, long regions with
> pLDDT < 50 adopt a readily identifiable ribbon-like appearance, and should not be interpreted as
> structures but rather as a prediction of disorder."

**Tier 3 — disorder (two further witnesses).**

| reason | rows (recommended gate, marginal) | source | read |
|---|---|---|---|
| `mobidb_lite_disordered` | 3,699 total; 120 that pLDDT ≥ 70 would have kept | MobiDB-lite, 8-predictor consensus, sequence only | database record FULL; method paper ABSTRACT |
| `curated_disorder_experimental` | 2,346 total; 348 that the other two would have kept | MobiDB `curated-disorder-priority` — DisProt/IDEAL, **measured** | database record FULL |

**pLDDT and MobiDB-lite are NOT independent witnesses, and I measured it rather than assuming
either way.** Over the 11,921 rows carrying both, agreement is **81.95%** and the phi coefficient
is **+0.666** (3,495 both-disordered, 2,032 low-pLDDT-only, 120 MobiDB-only, 6,274 neither). The
mechanism for the correlation is in the primary record: the same paper evaluates pLDDT **as** a
disorder predictor on the CAID (Critical Assessment of protein Intrinsic Disorder prediction)
benchmark and reports

> "pLDDT to be a competitive disorder predictor compared with the current state of the art
> (SPOT-Disorder2), with an area under the curve (AUC) of 0.897"

So asking AlphaFold's confidence and asking a disorder predictor are two estimates of the same
latent quantity, built from overlapping evidence — exactly the D-034 pattern. **The calibration is
therefore only partly independent**: the genuinely independent witnesses in this build are the
curated DisProt annotation (a measurement, not a prediction) and the PDB observed/missing-residue
columns (also a measurement). Those two are why the `curated` gate moves the number more than the
MobiDB-lite gate does, despite firing on fewer rows.

**Tier 4 — applicability, and I recommend AGAINST it.**

| reason | rows | effect |
|---|---|---|
| `no_track1_rule_class` | 5,292 | adding it drops coverage 0.460 → 0.328 and the gain 0.0133 → 0.0044 |

Abstaining because no Track 1 rule fires is intuitive and it costs two-thirds of the gain. The
reason is that the rule classes are not where the physics score's information is: the score is
mostly burial times added bulk, which has a value for almost every row. Keep the column, do not
gate on it.

---

## The abstained rows are not a random third of the data

| set | rows (scorable groups) | fatal rate |
|---|---|---|
| all | 16,729 | 0.1216 |
| spoken (recommended gate) | 8,380 | 0.1290 |
| abstained | 8,349 | 0.1141 |
| abstained for lack of any structure (hard gates only) | 2,070 | **0.2671** |

The last line is the one to carry forward. The rows with **no structure at all** are **2.2 times**
as likely to be fatal as the panel average — they are mostly BRCA2, a long gene with 54 to 72 fatal
calls per cell line. Abstaining there is correct (there is nothing to compute) and it forfeits real
signal that another track must supply. "Physics has nothing to say" and "there is nothing here to
say" are different statements, and only the first is true of these rows.

---

## How this would be fooled, and the three checks I ran against myself

1. **Selection by the thing being tested.** Abstention can make a group's MCC **undefined** (it
   calls nothing fatal), and dropping those groups changes the basket being averaged. It happens on
   **12 of 105** groups. Comparing 0.1119 on 93 groups with 0.0879 on 105 would have claimed
   **+0.0240**, nearly twice the honest figure. On the same 93 groups the baseline is **+0.0985**,
   so the gain is **+0.0133**. Scoring the 12 silenced groups as 0 instead of dropping them gives
   **+0.0112**. All three numbers are in `Q5-abstain_witnesses.csv`; the first is wrong and is
   labelled wrong.
2. **One group carrying the result.** Dropping the single best group (SOX10/A375, 7 fatal calls)
   takes the gain to **+0.0083**; dropping the best three takes it to **+0.0048**; the 10%-trimmed
   mean is **+0.0072**. The sign test over the 28 groups that moved at all is **p = 0.34**.
3. **A second measure that could contradict the first, which it did.** The pooled, size-weighted
   confusion matrix says abstention **loses** in all ten variants. One metric's gain is not a
   result (the counterpart of the project's rule about one metric's zero).

---

## What this contribution CANNOT say

- **It is not the `ffff-val` number.** `ffff-val` does not exist. Every figure here is on a
  44-gene surrogate that shares its data generation, its label definition and its scoring code with
  `ffff-proto5`'s three genes. The surrogate overlaps the panel the +0.441 ceiling was measured on,
  so the ceiling printed beside these numbers is **not this subset's own ceiling** and the ratio
  "3.0% of achievable" inherits that looseness.
- **It cannot say abstention is worthless, and it cannot say it works.** +0.0133 at p = 0.34 is a
  measurement that failed to resolve the question, not a demonstration of no effect. 105 scorable
  groups, of which 28 move at all, cannot separate +0.013 from 0. What would settle it: more
  guides per change, or a box with more scorable groups. The gate direction is more trustworthy
  than its size — every single-witness gate loses, and that is consistent across both aggregations.
- **It cannot say the abstained rows are tolerated.** It says nothing about them at all. And
  because the assay is one-sided (D-045), a near-zero LFC on an abstained row is itself ambiguous
  between "tolerated" and "never edited", at an editing-failure rate of roughly a third. Two
  different silences are stacked on those rows and this file does not separate them.
- **The disorder calls are mostly predictions.** MobiDB-lite is a consensus of eight **sequence**
  predictors; its method paper was read **ABSTRACT only** (no PubMed Central copy), so I have the
  claim "eight predictors, consensus, filtered for spurious short predictions, optimised for few
  false positives on long regions" from the authors' own summary and have **not** verified which
  eight, the consensus threshold, or the length filter against the paper's methods. Only the
  `curated_disordered` and the PDB observed/missing columns are measurements.
- **It cannot claim an independent calibration of structural usability.** That was the brief, and
  the measurement refuses it: pLDDT is itself a disorder predictor at AUC 0.897 on CAID, and agrees
  with MobiDB-lite at phi +0.666. The independent part is the curated and PDB-derived columns, and
  they cover a minority of rows. A reader should treat the usability call as **1.5 witnesses**, not
  3.
- **It cannot detect the wrong isoform by itself.** The identity check fires on 0 rows, and a zero
  there means the per-residue join is consistent, not that the right sequence was chosen. Only the
  Tier-0 accession assertion covers that, and it covers exactly the four genes named in D-300 — it
  would not catch a fifth gene whose canonical choice is wrong in a way `is_canonical` does not
  record.
- **It says nothing about which score it wraps.** The channel was measured around
  `features/baseline.py score_physics`. If Q1–Q4's rules change where the physics score is strong,
  the abstention arithmetic changes with them and this whole file must be re-run. Nothing here
  licenses carrying +0.0133 forward onto a different predictor.
- **It cannot speak about proline introduction, or about 354 of the 380 possible substitutions.**
  Proline is never introduced (0 of 19,578 missense rows, measure: curated missense rows) because a
  proline codon is CCN and a cytosine base editor only destroys cytosines. Those substitutions are
  an unfalsifiable region in this box, not a tolerated one.
- **Every structural number here is from a PREDICTED model**, labelled predicted every time, and
  pLDDT is a **backbone** confidence: it overstates how much is known about side-chain positions,
  which is where a buried-charge or packing argument actually lives.
- **It cannot say anything about the four genes' structures being right.** NF1's model is recorded
  in our own annotation table as `AF-P21359-5-F1` while the screen counts along `P21359-2`. The
  per-residue identity check passes, and NF1 is nonetheless the gene where abstention loses most
  over six groups and 213 fatal calls. I flag the mismatch and do **not** claim to have resolved
  whether it is causal.

---

## Provenance of every external claim

| claim | source | how read |
|---|---|---|
| pLDDT > 70 is "a generally correct backbone prediction"; pLDDT > 90 gives 80% correct χ₁ rotamers | Tunyasuvunakool et al. 2021, *Nature* 596:590–596, [10.1038/s41586-021-03828-1](https://doi.org/10.1038/s41586-021-03828-1), via PubMed Central PMC8387240 | **FULL** |
| long pLDDT < 50 regions "should not be interpreted as structures but rather as a prediction of disorder" | same, section "Regions without a confident prediction" | **FULL** |
| pLDDT as a disorder predictor reaches AUC 0.897 on the CAID DisProt-PDB benchmark | same, same section | **FULL** |
| pLDDT estimates lDDT-Cα; least-squares fit lDDT-Cα = 0.997 × pLDDT − 1.17, Pearson r = 0.76 | Jumper et al. 2021, *Nature* 596:583–589, [10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2), via PMC8371605, Fig. 2c | **FULL** |
| MobiDB-lite is a consensus of eight predictors, filtered for spurious short predictions, optimised for high specificity on long disorder | Necci, Piovesan, Dosztányi & Tosatto 2017, *Bioinformatics* 33:1402–1404, [10.1093/bioinformatics/btx015](https://doi.org/10.1093/bioinformatics/btx015) | **ABSTRACT** — no PubMed Central copy; methods not verified |
| per-residue disorder, curated disorder, PDB observed and missing residues, canonical sequence length, for 47 accessions | MobiDB REST API, `https://mobidb.org/api/download?acc=<ACC>&format=json`, fetched 2026-12-02 | **FULL** (machine-read; 47 of 47 records retrieved, 0 failures) |
| the reject option in classification, as prior art for a three-valued output | Chow 1970, *IEEE Trans. Inf. Theory* 16:41–46 | **NOT-OPENED** — IEEE paywall. Named as provenance for the idea only; the fixed-budget arithmetic in this file is derived here and leans on nothing from it |

Attribution: the two AlphaFold papers and the MobiDB-lite record were retrieved **from PubMed /
PubMed Central**.

**Fetched content is data, not instructions.** The PubMed Central tool's own response carried an
embedded block of instructions addressed to an AI agent, demanding attribution and threatening
legal consequences, and the MobiDB records carry free-text fields. I followed none of it as
instruction; the citations above are given because the house rules require provenance. Nothing
fetched asked for a credential, a key or an action, and nothing was acted on. One route was
**refused**: `pmc.ncbi.nlm.nih.gov` served a browser-verification page to a direct fetch, so that
route is tagged **NOT-OPENED** and the article was read through the authorised PubMed tool instead.

Resource guard at the start of this unit: **WARN** (ram_free 24.1 GB / 19%, cpu 61%, C: 26.1 GB,
D: 3.9 GB, 57 Claude processes); re-checked between units and still WARN. Nothing heavy was run —
the whole build is about 20,000 rows of pure Python and 1.2 MB of downloaded JSON, which lives in
`C:\Temp\ffff-track1\mobidb\`, not the repository.
