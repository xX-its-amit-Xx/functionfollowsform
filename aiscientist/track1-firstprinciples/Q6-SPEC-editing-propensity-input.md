# Q6 SPEC — `deaminase_prior`: the chemistry input to Track 3's editing-propensity model

For a worker who did not do the research. Everything needed to write the code is here. Date 2026-12-02.
Source of every constant: `Q6-deaminase_preference.csv`, rows cited by `claim_id`.
Read `Q6-deaminase_chemistry.md` §6 before changing any default.

---

## 0. What this module is and is not

It is a **small, declared, fixed prior** that turns one DNA letter — the base immediately 5′ of an edited
cytosine — into an ordinal class and a weight. It is **not** a model, it is **not** fitted on our
lethality labels, and it does **not** predict whether an edit happened.

**The one rule that must not be broken: the weight is never fitted against the lethality label.** There is
no editing-efficiency readout in our source dataset, so the only thing available to fit against is the log
fold change, and fitting propensity to the log fold change is the leakage that Track 3's own prespecified
test exists to catch. The weight is set by the caller, defaults to the conservative value below, and may
be tuned **only** on the validation box `ffff-val`, **never** on `ffff-proto5`.

---

## 1. Inputs

### 1.1 Required input per row
One record per annotated edit, supplied by the caller (Track 3 owns the guide and coding-sequence join;
Track 1 must not do it):

| field | type | meaning |
|---|---|---|
| `row_id` | string | caller's key, passed through unchanged |
| `editor` | string | `be3` or `be4`. **Required.** Any other value → see failure mode F4. |
| `nt_minus1` | char | the DNA base immediately 5′ of the target cytosine, **on the strand the deaminase acts on**, uppercase, one of `A C G T N`. See §1.3. |
| `target_nt` | char | must be `C`. See failure mode F2. |

### 1.2 Reference table (ship as a file, do not inline)
`aiscientist/track1-firstprinciples/Q6-deaminase_preference.csv` — read-only. The module must load it at
import and **assert** that rows `P01`, `P02`, `P03`, `P05`, `P07`, `P10`, `P23` are present. If any is
missing, raise; do not fall back to hard-coded values. This is deliberate: the constants below must stay
traceable to the curated file.

### 1.3 Strand convention — the most likely source of a silent wrong answer
The deaminase acts on the **protospacer strand** (the strand displaced when the guide RNA pairs with its
complement). An annotated `C→T` edit means that strand's cytosine. An annotated `G→A` edit is the **same
chemical event read on the opposite strand**: there the deaminated cytosine is on the other strand, and the
base 5′ of it is the **reverse complement of the base 3′ of the annotated guanine**.

The caller supplies `nt_minus1` already resolved onto the deaminase's strand. The module does **not**
resolve strands; it cannot, because it never sees coordinates. **It must, however, require the caller to
declare that it did**: a boolean `strand_resolved=True` argument with no default. Calling without it is
failure mode F5. Rationale: `DECISIONS.md` D-300 records four genes that are not UniProt-canonical
(BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396); a strand or frame error there
would produce a plausible-looking wrong letter, and nothing downstream would notice.

---

## 2. The rule

### 2.1 Ordinal class from the 5′ base
From `P01` (rAPOBEC1 tethered in a base editor, in vitro, order `TC ≥ CC ≥ AC > GC`) and `P02`
(only 5′-G lowers efficiency; otherwise context-independent):

| `nt_minus1` | `motif_class` | `motif_rank` |
|---|---|---|
| `T` | `favourable` | 0 |
| `C` | `favourable` | 0 |
| `A` | `neutral` | 1 |
| `G` | `disfavoured` | 2 |
| `N` or anything else | `unknown` | `None` |

**T and C share rank 0 on purpose.** `P01` reports `TC ≥ CC`, with a greater-than-or-equal sign: the two
were not separated. A worker who splits them is inventing a distinction the source does not make.

### 2.2 The prior value
```
deaminase_prior(nt_minus1, editor, w=W_DEFAULT) ->
    1.0            if motif_class == 'favourable'
    1.0 - 0.5*w    if motif_class == 'neutral'
    1.0 - 1.0*w    if motif_class == 'disfavoured'
    1.0            if motif_class == 'unknown'      # see §2.4
```
`w` is a single scalar in `[0, 1]`. `w = 0` disables the prior entirely (the required ablation, §4).
`w = 1` makes a 5′-G edit propensity zero, which is **forbidden** — see §2.3.

`W_DEFAULT = 0.25`.

**Where 0.25 comes from, and the fact that it is a choice, not a measurement.** No primary record states a
rate ratio (`Q6-deaminase_chemistry.md` §6 item 1), so there is no number to copy. 0.25 is chosen so the
5′-G penalty is a modest down-weighting rather than a filter, consistent with three measured constraints:
the 5′-G deficit holds for "some but not all" targets (`P03`); rAPOBEC1's discrimination inside a base
editor is weak enough that an entire engineering programme existed to improve it (`P09`); and sequence
motifs explain only 15–32% of editing-efficiency variance on held-out sequences (`P10`). **The worker must
write `W_DEFAULT` into the module's docstring as "a declared prior, not a fitted or sourced value".**

### 2.3 Hard constraints
- `deaminase_prior` must never return 0 for any real base. A 5′-G cytosine **is** edited, just less often
  (`P03`). Assert `0.2 <= returned_value <= 1.0` and raise on violation. A propensity of zero would become
  a hard veto downstream, which `P03` forbids.
- The prior must not use `nt_minus2`, `nt_plus1`, or any wider context. `P05`: rAPOBEC1's preference is
  independent of bases more than one nucleotide from the target cytosine. Adding further positions is
  unsourced for this enzyme. (Shi 2017 reports −2 and +1 effects for **A3A**, a different enzyme — `P16`
  scope column. Do not import them.)
- The prior must not be applied to adenine base editors. There are none in our data, but assert it.

### 2.4 Unknown bases
`motif_class == 'unknown'` returns `1.0`, i.e. **no penalty**, and sets `prior_is_default=True` in the
output. Reason: an unknown 5′ base is missing information, and the house rule is that a source with no
field for a fact is silent on it. Penalising a row for our own missing annotation would make coverage look
like chemistry. Count these rows and report the count (§3).

### 2.5 Per-editor handling
`be3` and `be4` share rAPOBEC1, so the **motif rule is identical for both** (`P23`). But they differ in
window width and in positional bias within the window, measurably: lengthening the deaminase-to-Cas9
linker from 16 to 32 amino acids reduced preferential editing of protospacer position 6 over position 4
from 2.6 ± 0.2-fold to 1.8 ± 0.1-fold (`P23`). Therefore:
- the module returns the same value for both editors, and
- **every downstream aggregate, score or report must be computed per editor and never pooled.** The
  module enforces this by returning `editor` in its output and by refusing to accept a mixed-editor
  frame in any summarising helper (failure mode F6).

---

## 3. Outputs

### 3.1 Per-row
A frame with one row per input row, written to
`aiscientist/track3-network/data/deaminase_prior.csv` (Track 3's directory, because Track 3 owns the
join; Q6 ships only the module and the reference table):

| column | type | meaning |
|---|---|---|
| `row_id` | string | passed through |
| `editor` | string | `be3` or `be4` |
| `nt_minus1` | char | as supplied |
| `motif_class` | string | `favourable` / `neutral` / `disfavoured` / `unknown` |
| `motif_rank` | int or null | 0 / 1 / 2 / null |
| `deaminase_prior` | float | the value from §2.2, **labelled computed, never observed** |
| `prior_weight_used` | float | the `w` actually used, written into every row so a later reader cannot mistake the default for a measurement |
| `prior_is_default` | bool | true when `motif_class == 'unknown'` |
| `source_claims` | string | literally `P01;P02;P03;P05` |
| `read_methods` | string | literally `FULL;FULL;FULL;FULL` |

### 3.2 Sidecar report
`aiscientist/track3-network/data/deaminase_prior.md`, generated by the module, containing:
1. The counts: rows per `motif_class`, **per editor, separately**, with the denominator stated.
2. `w` used, and the sentence "this is a declared prior, not a fitted or sourced value".
3. The one-line statement of what the prior cannot say, copied verbatim from §5 of this spec.
4. **The declared-input warning:** "Track 3's editing-propensity model takes this file from Track 1.
   Any later agreement between Track 1 and Track 3 on these rows is one witness speaking twice (D-034)."
5. The three sentences on what the check does not cover (§6).

---

## 4. Mandatory ablation, and the kill criterion

The module is not accepted until this has been run and reported **on `ffff-val` only**:

- **A** `w = 0` (prior off).
- **B** `w = 0.25` (default).
- **C** `w = 0.5`.

Report, per editor separately, missense-only, with the measure named and the pooled ceiling of
MCC +0.441 (D-030) printed beside it: whatever metric Track 3's model reports, at all three settings.

**Kill criterion, prespecified.** If B does not beat A by more than the run-to-run spread of the
evaluator's own seeds, **write "the 5′-base prior does not help" in `deaminase_prior.md` and set
`W_DEFAULT = 0.0`.** That is a valid and useful outcome, and given `P10`'s ceiling of 15–32% of
editing-efficiency variance — applied to a quantity our box does not even measure — it is a likely one.

**Leakage check, also prespecified** (Track 3's own rule, restated here because this module feeds it): if
`motif_class` alone predicts the lethality label at a level comparable to the full model, that is leakage
or confounding, not chemistry. The first confounder to check is **guide count**, per `DECISIONS.md` D-051
("fatal if and only if one guide" scores MCC +0.8662 with zero false positives). Also check, in order:
variant type, then gene, then cell line.

---

## 5. What the prior cannot say — put this verbatim in the sidecar

> This prior encodes the direction of one chemical preference and nothing else. It carries no sourced
> magnitude, because no primary record states one in text. It cannot say whether any particular edit
> occurred. Its mechanism is borrowed from APOBEC3A and APOBEC3B crystal structures, since no structure of
> APOBEC1 bound to DNA exists in any species. It may overstate the preference, because tethering a
> deaminase to Cas9 has been measured to abolish an intrinsic motif preference entirely. And it cannot be
> validated inside this box, because the source dataset contains no editing-efficiency readout.

---

## 6. Failure modes

| id | condition | required behaviour |
|---|---|---|
| F1 | reference CSV missing, unreadable, or missing any asserted `claim_id` | **raise**. Never fall back to inline constants. |
| F2 | `target_nt != 'C'` | raise. A cytosine base editor acts on cytosines; a non-C target means the caller's strand resolution is wrong. |
| F3 | `nt_minus1` not in `ACGTN` after uppercasing | treat as `N` → `unknown`, and **count it**. Raise if such rows exceed 1% of input: that is a join bug, not missing data. |
| F4 | `editor` not in `{be3, be4}` | raise. Do not guess. Our data has exactly these two (191,875 and 38,281 rows). |
| F5 | `strand_resolved` not passed as `True` | raise with the message naming the four non-canonical accessions from D-300. |
| F6 | a summarising helper receives rows from both editors | raise. `P23`: different window shapes; pooling them hides a measured difference. |
| F7 | `w` outside `[0, 1]`, or a returned prior outside `[0.2, 1.0]` | raise. |
| F8 | the module is called with a file path under `sandboxes/ffff-proto5/` | raise. Tuning against the test box voids the skill (HIERARCHY.md rule 3). |
| F9 | the caller requests a fit of `w` against any lethality label | raise. There is no editing-efficiency readout to fit against; see §0. |

---

## 7. What a check of this module does NOT cover

Stated because the house rule requires it whenever a check is reported as passing.

1. The assertions verify that the constants trace to the curated file and that the arithmetic is in range.
   **They do not verify that the constants are right**, because no primary record supplies a number.
2. The strand assertion verifies that the caller *claims* to have resolved strand. **It does not verify the
   resolution.** A systematic reverse-complement error would pass every check in this module and produce a
   confidently wrong `motif_class` on every row.
3. The ablation measures whether the prior helps **on `ffff-val`, with our labels, in missense rows only**.
   It does not measure whether the prior is chemically correct, and it cannot, because the quantity the
   prior is about — whether the edit happened — is not measured anywhere in this box.
