# Q1-SPEC — what a worker implements, without re-doing the research

Queen of Track 1, 2026-12-02. Target: the Ramachandran layer of
`aiscientist/skills/backbone_geometry.py` (skill S1 of `KING-PLAN.md`), plus its harness adapter.

Read `Q1-rama_rule.md` §7 and "What this contribution CANNOT say" **before writing code**. Two things
in it will otherwise cost you a day: the positive-phi cut-off does nothing, and the contour table
gives two distinct verdicts, not sixteen.

---

## 0. One-paragraph statement of the thing being built

A function that takes one amino-acid substitution at one position in one of our 47 proteins and
returns one of three words — `FATAL_BY_GEOMETRY`, `TOLERATED_BY_GEOMETRY`, `ABSTAIN` — plus the
numbers it used and a sentence naming the geometry. It decides by looking up the position's
**predicted** backbone angles in the Richardson laboratory's experimental Ramachandran density for
the plot the **new** residue belongs on, and comparing that to the density for the plot the **old**
residue belonged on. It uses no perturbation data, no conservation, no pathway, and no cell line.

---

## 1. Inputs

### 1a. Files that must exist

| path | required | what it is |
|---|---|---|
| `C:\Temp\ffff-track1\rama\rama8000-*.data` (6 files) | yes | contour tables. Create with `python aiscientist/track1-firstprinciples/Q1-fetch_contours.py C:\Temp\ffff-track1\rama`, which checksum-verifies them and exits non-zero on a mismatch. **Not in the repo** (3.6 MB downloaded data; D: has under 4 GB free) |
| `features/residue_annotation.csv` | yes | per (gene, position): `phi_deg`, `psi_deg`, `plddt`, `rsa`, `structure_is_predicted`, `annotation_usable`, `uniprot_feature_types` |
| `features/reference_sequences.json` | yes | `genes.<GENE>.sequence`, the string screen positions count along. Used **only** to read the amino acid at *i*+1 |
| `aiscientist/track1-firstprinciples/Q1-rama_table.csv` | optional | precomputed verdicts, 2,535 rows, for the positions we already measured. A fast path and a regression fixture, not a substitute for the lookup |
| `features/residue_features.csv` | only for evaluation | the 19,578 missense rows |

### 1b. Call signature

```python
geometry_call(gene: str, position: int, ref_aa: str, alt_aa: str,
              plddt_floor: float = 70.0) -> dict
```

`position` is the **screen** position (the one `features/*` uses), not a canonical UniProt position.
`ref_aa` and `alt_aa` are single uppercase letters. Nothing else is accepted: no cell line, no
guide, no log fold change. If a caller passes one, raise.

### 1c. Reusable module

`Q1-rama_contours.py` already implements, and is tested by its own `--selftest` path:
`load_contours(dir)`, `bin_centre(angle)`, `rama_category(res_aa, next_aa, cis_peptide)`,
`call(contours, category, phi, psi) -> (verdict_letter, density)`. **Import it; do not reimplement
the thresholds or the precedence.** Both were read FULL from `cctbx` and getting either subtly wrong
produces a table that looks right and is wrong (see §6 failure modes F3, F4).

---

## 2. The rule, exactly

### Step 1 — resolve the position
Look up `(gene, position)` in `features/residue_annotation.csv`. Assert
`row["ref_aa"] == ref_aa`; if not, **raise** — a silent mismatch is a residue-numbering shift, which
is the failure D-300 exists to prevent.

Take `phi = float(phi_deg)`, `psi = float(psi_deg)`, `plddt`, `rsa`.
If `phi_deg` or `psi_deg` is empty → return `ABSTAIN`, reason `"no predicted backbone angles"`.
(2,088 of 19,578 missense rows, 10.7%.)

### Step 2 — the next residue
`seq = reference_sequences["genes"][gene]["sequence"]`.
Assert `seq[position-1] == ref_aa` (this passes for all 19,578 rows today; it is the second,
independent numbering check).
`next_aa = seq[position] if position < len(seq) else ""`.

### Step 3 — pick a plot for each residue, in this precedence and no other
For a residue `X` with next residue `N`:

1. `X == "G"` → `glycine`
2. `X == "P"` → `trans-proline` (we have **no omega angle**, so cis can never be detected; set
   `pro_cis_unknown = True` whenever this branch is taken)
3. `N == "P"` → `pre-proline`
4. `X in ("I", "V")` → `isoleucine or valine`
5. otherwise → `general`

Apply it to `ref_aa` → `ref_category`, and to `alt_aa` → `alt_category`. **The next residue is not
changed by the edit**, so both use the same `next_aa`.

### Step 4 — look up two densities at the same bin
`phi_bin = bin_centre(phi)`, `psi_bin = bin_centre(psi)` (2° bins, centres at odd integers, wrapping).
`ref_density = contours[ref_category].get((phi_bin, psi_bin), 0.0)`
`alt_density = contours[alt_category].get((phi_bin, psi_bin), 0.0)`
**A bin absent from a file is density 0.0, i.e. an outlier.** The files are sparse — the general
table carries 27,151 of 32,400 bins — and a `KeyError` or a `None` here is a bug, not a missing value.

### Step 5 — threshold each density
`favoured` if `density >= 0.02`, else `allowed` if `density >= allowed_cut[category]`, else `outlier`,
where `allowed_cut` is `0.0005` for `general`, `0.0020` for `cis-proline`, and `0.0010` for the other
four. These are `cctbx`'s own numbers.

### Step 6 — the three-valued verdict

```
if plddt is None or plddt < plddt_floor:
    ABSTAIN   reason "predicted structure below pLDDT floor (%.1f < %.0f)"
elif ref_call == "F" and alt_call == "O":
    FATAL_BY_GEOMETRY        confidence "high"
elif ref_call in ("F","A") and alt_call == "O":
    FATAL_BY_GEOMETRY        confidence "medium"
elif ref_call == "F" and alt_call == "A":
    STRAINED_BY_GEOMETRY     # a fourth value; see note
elif alt_density >= ref_density:
    TOLERATED_BY_GEOMETRY    reason "the replacement is at least as comfortable here as the residue it replaces"
else:
    TOLERATED_BY_GEOMETRY    confidence "low"
```

**Note on the fourth value.** `KING-PLAN.md` asks for three values. I am handing you four, because
`ref F → alt A` is 300 rows at pLDDT ≥ 70 and is physically a different statement from either
extreme: the replacement is possible but rare. Collapse it into `FATAL_BY_GEOMETRY` or
`ABSTAIN` at the combiner (S3), whichever Q5's coverage-versus-precision curve prefers — **do not
collapse it here**, because then the choice is invisible and unsweepable.

### Step 7 — return

```python
{
  "verdict": "FATAL_BY_GEOMETRY" | "STRAINED_BY_GEOMETRY" | "TOLERATED_BY_GEOMETRY" | "ABSTAIN",
  "reason": "<one sentence naming the geometry>",
  "ref_category": ..., "ref_call": "F"|"A"|"O", "ref_density": float,
  "alt_category": ..., "alt_call": "F"|"A"|"O", "alt_density": float,
  "phi": float, "psi": float, "phi_bin": float, "psi_bin": float,
  "plddt": float, "rsa": float,
  "structure_is_predicted": True,          # always; assert it
  "pro_cis_unknown": bool,
  "next_aa": str, "next_is_pro": bool,
  "residue_specific": False,               # see below -- always False for this source
  "source": "rama8000 Top8000 contours, Richardson Lab; doi:10.1002/pro.3330"
}
```

`residue_specific` is hard-coded `False` and that is not laziness. Fifteen of our sixteen
installable residues share the `general` plot, so the verdict is identical for them at any given
position. **The adapter must not let a caller believe otherwise**; see §5.

### Reason strings — write these, not "outlier"
A reason has to name the physical situation, because a reason string is what the sandbox's agent
reads back. Minimum set:

| condition | reason |
|---|---|
| `ref_aa == "G"`, `phi > 45`, `abs(psi) > 150`, alt is outlier | "glycine-only backbone: phi +%.0f with extended psi %.0f is reachable only without a beta carbon; %s would drive its Cβ into the backbone" |
| `ref_aa == "G"`, `phi > 45`, alt is favoured | "left-handed region, but %s is favoured here too — positive phi alone is not a glycine-only signal" |
| `ref_aa == "G"`, alt_density >= ref_density | "glycine is the less comfortable residue at this conformation; %s is geometrically an improvement" |
| `next_is_pro` | "...; scored on the pre-proline plot because residue %d is a proline" |
| `ref_call == "O"` | "the predicted backbone is itself a Ramachandran outlier here (density %.2g), so the comparison is unreliable even above the pLDDT floor" |

---

## 3. Outputs the worker must produce

1. `aiscientist/skills/backbone_geometry.py` — the module above, importable, no side effects on
   import, no network access at call time.
2. A harness adapter taking a list of `{gene, position, ref_aa, alt_aa}` and returning a list of the
   dicts above, so the box's agent can call it as a tool without reading our files.
3. `aiscientist/skills/backbone_geometry_cases.json` — a regression fixture of at least these rows,
   with the expected verdict, taken from `Q1-rama_rows.csv`:
   - one `ref F → alt O` at pLDDT ≥ 90 (there are 96 rows, 16 distinct changes; CD33 is the largest)
   - one `ref F → alt F` at the left-handed alpha basin (the case the phi proxy gets wrong)
   - one glycine in an experimentally annotated beta strand at positive phi (18 distinct positions;
     EEF2 has the most)
   - one `NO_GEOMETRY` row
   - one pre-proline row (237 table keys have `next_is_pro`)
   - one row from each of BRCA1, HNRNPU, NF1, PELP1 (the four non-canonical genes)
4. A `what_it_cannot_say` string literal in the module, lifted from `Q1-rama_rule.md`'s closing
   section. The harness prints it beside any verdict.

## 4. Mechanical assertions the module must carry (fail loudly, never degrade)

| # | assertion | why |
|---|---|---|
| A1 | the six contour files' SHA-256 prefixes match `Q1-fetch_contours.py`'s `EXPECTED` | a contour is a density estimate over a particular library; a changed table is a changed claim |
| A2 | `annotation["ref_aa"] == ref_aa` for every call | residue-numbering shift (D-300) |
| A3 | `reference_sequences["genes"][gene]["sequence"][position-1] == ref_aa` | second, independent numbering witness; passes for all 19,578 rows today |
| A4 | for BRCA1, HNRNPU, NF1, PELP1 the `sequence_id` is `P38398-7`, `Q00839-2`, `P21359-2`, `ENSP00000301396` | D-300. A model or annotation fetched under the canonical accession shifts every number silently |
| A5 | `structure_is_predicted` is true for every row used | every structural claim must be labelled predicted |
| A6 | `alt_aa` is one of C D E F H I K L M N Q R S T W Y | A, G, P and V are installed in **0 of 19,578** rows; a request for one of them is a caller bug or a different box, and must not be answered silently |
| A7 | `approx_secondary_structure` is never read | it is phi/psi retold (`features/annotate.py` lines 160–175); using it would be one witness speaking twice (D-034) |

## 5. The adapter's honesty requirements

The adapter is what the sandbox's agent sees, so it is where a false impression gets created.

- Every returned dict carries `residue_specific: False` and the sentence: *"this verdict is the same
  for all of C, D, E, F, H, K, L, M, N, Q, R, S, T, W, Y at this position; only isoleucine can differ,
  because the reference contours pool all non-Gly/Pro/pre-Pro/Ile/Val residues into one density."*
- `ABSTAIN` is returned, never a guess, for: no phi/psi (2,088 rows), pLDDT below the floor, a gene
  not in `reference_sequences.json`, or `ref_aa` disagreeing with either witness.
- No verdict is ever returned for proline **introduction**, glycine introduction, alanine or valine
  introduction. 0 rows each; the adapter raises on A6 rather than returning `TOLERATED`.
- The adapter does not sum its output into a score with the baseline's features. It returns a reason.
  The track plan's §confound makes this mandatory: at pLDDT ≥ 70 the class is 46–62% buried against
  30% for all missense, so a naive sum double-counts burial.

## 6. Failure modes, each one checkable

| # | failure | how it shows | the check |
|---|---|---|---|
| F1 | treating a missing bin as "unknown" instead of density 0 | `KeyError`, or an implausible drop in outlier counts | bins present per table must be exactly: general 27,151 · glycine 29,072 · cis-Pro 6,510 · trans-Pro 9,276 · pre-Pro 17,410 · Ile/Val 21,272, out of 32,400. For the general table that is 5,249 absent bins, which must land inside its 19,807 outlier bins |
| F2 | wrong bin centres (off-by-one-bin, or snapping to the bin's lower edge) | verdicts shift at sharp contour edges; the error is invisible in the middle of a basin | `bin_centre(-180) == -179`, `bin_centre(180) == -179`, `bin_centre(0) == 1`, `bin_centre(-0.5) == -1` |
| F3 | wrong category precedence — testing Ile/Val before pre-proline, or pre-proline before glycine | a glycine before a proline silently scored on the wrong plot | 237 table keys have `next_is_pro`; a glycine with `next_is_pro` must still have `ref_category == "glycine"` |
| F4 | one threshold for all six categories | cis-proline over-called allowed, general under-called | reproduce the area table: favoured area 16.3% general, 35.9% glycine, 10.1% pre-Pro, 10.1% Ile/Val, 5.7% cis-Pro, 4.6% trans-Pro |
| F5 | assuming phi > 0 means glycine-only | the rule fires on 1,381 rows and is wrong on the majority of them | at bin (+61, +41) the general-case density is 0.146, which is **favoured**. Only isoleucine (0.00205) is penalised there |
| F6 | sweeping the positive-phi cut-off and reporting it as swept | four identical rows presented as a sensitivity analysis | **0 of 2,900** glycine rows have −30 < phi ≤ +45. Report the gap, not the sweep |
| F7 | using `approx_secondary_structure` as the check | spuriously perfect agreement | A7 |
| F8 | reporting rows as if they were observations | 156 rows sounds like 156 experiments; it is **26 distinct changes in 16 genes** | every count reported as rows **and** distinct changes **and** genes |
| F9 | scoring the rule against the baseline without an increment test | a gain that is burial | fit with and without RSA and buried-bulk present; a gain that vanishes is not a gain |
| F10 | treating `NO_GEOMETRY` as tolerated | 2,088 rows of false negatives | `ABSTAIN`, asserted in the fixture |
| F11 | fetching an AlphaFold model under the canonical accession for the four non-canonical genes | every residue number shifts; the rule returns confident nonsense | A4, plus `structure_residue_matches_ref_aa` in `features/residue_annotation.csv` |
| F12 | reporting a per-substitution-type difference as chemistry | the table is residue-blind within `general` | §7 of `Q1-rama_rule.md`; the G→E and G→D zeros are sample size (8.9% and 58% by binomial) |

## 7. Evaluation, when `ffff-val` exists — and not before

`ffff-val` does not exist; it is the top blocker in `BACKLOG.md`. Until it does, **this skill is
built and tested for correctness, and reports no score.** When it exists:

1. Missense only. Never pooled with stop-gains (D-023).
2. Reported pooled **and** per gene, with each gene's fatal-call count beside it (D-308: MCC +0.586
   from 3 fatal calls, withdrawn).
3. Stratified by substitution type — and expect **no** within-glycine stratification to be meaningful,
   because the rule is residue-blind across the six glycine-loss types. A per-type difference that
   does appear is a difference in position sets.
4. The gate named with the number (D-038: the same baseline reads 0.057, 0.091, 0.097 and 0.075
   across gate settings), against the +0.441 **pooled** ceiling (D-030).
5. **Increment over the baseline, mandatory** (F9), and additionally against a **burial-matched null**:
   draw a comparison set with the same RSA distribution and the same pLDDT distribution as the fired
   rows, because the pLDDT floor is a burial filter in this dataset (fraction buried 0.012 → 0.126 →
   0.399 → 0.561 across pLDDT bands 0–50, 50–70, 70–90, 90–100).
6. Both numbers published: validation score **and** the single `ffff-proto5` score. The gap is the
   finding.
7. Pre-registered falsifier, from `KING-PLAN.md` and now sharpened by measurement: **if the gain is
   confined to rows below pLDDT 70, it is a prediction artefact** — and we now know what that looks
   like, because below pLDDT 50 our own backbone is a Ramachandran outlier in 27.5% of rows against
   0.05% in the experimental reference library.

## 8. What the worker must NOT do

- Not touch `starter/sandboxes/ffff-proto5/private/`. Not score against proto5. Not tune anything
  against any box.
- Not read `lfc_mean`, `lfc_min`, `lfc_max`, `lfc_sd` or `n_guides` inside the skill. They are in
  `Q1-rama_rows.csv` for the evaluator, which is a different program.
- Not add a "helix propensity" feature keyed on `approx_secondary_structure` (A7).
- Not average, blend or sum a contour density with a chemistry feature into one scalar. The
  deliverable is a reason plus a three- (four-) valued call.
- Not substitute the `rama.combined` files for the `rama8000` ones. The repository's README says they
  are unpublished Top500-based tables combined with steric clash data, serving as a restraint
  potential; they are a different object with a different purpose.
- Not submit the Dunbrack NDRD contact form, or any form. If the residue-specific distributions are
  wanted — and they would turn this two-valued answer into a twenty-one-valued one — that is a
  request for Amit to make, recorded in `Q1-inputs.md` row E8.
