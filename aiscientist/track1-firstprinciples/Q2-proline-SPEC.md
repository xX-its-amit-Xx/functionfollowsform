# Q2 — SPEC for the worker

Track 1, queen question 2. Written 2026-12-02 by the Q2 queen, from
`Q2-proline_rule.md` and `Q2-proline_classes-COLUMNS.md`. A worker who did not do the
research can implement from this file alone.

---

## 0. Read this before you write a line of code

**Do not build a proline lethality predictor.** I measured it and it does not work: every
class contrast reduces to substitution type, predicted-structure confidence, gene
composition or the single-guide subset (`Q2-proline_rule.md` §2, §6, §10). A worker who
builds the class table as a scorer will reproduce the existing baseline's volume feature
in a geometry costume and the increment will be zero or negative.

**Build these two things instead, in this order:**

- **S-A, the shared hydrogen-bond service** (`aiscientist/skills/backbone_hbonds.py`).
  Validated, strictly better than `approx_secondary_structure`, and **Q3 and Q4 both need
  it**: Q3's rule must fire only inside a hydrogen-bonded element rather than a dihedral
  basin, and Q4 needs backbone donors and acceptors around each buried polar group. This
  is the deliverable with real value.
- **S-B, the proline abstention** (a function inside
  `aiscientist/skills/backbone_geometry.py`). Three-valued, and its honest answer on most
  proline rows is *physics has nothing to say here*. It raises the score the way Q5's
  abstention channel does — by moving the fatal budget off rows we cannot speak about —
  not by predicting.

Reference implementation to port, read and reuse: `scripts/Q2-ks_hbond.py` (the
algorithm), `scripts/Q2-check_numbering.py` (the authentication gate),
`scripts/Q2-curate_proline.py` (the row builder). They are standard-library only and run
under `python -P`.

---

## 1. S-A — `aiscientist/skills/backbone_hbonds.py`

### 1.1 Inputs

| input | path / form | required |
|---|---|---|
| a predicted model | `C:\Temp\ffff-track1\pdb\<GENE>.pdb`, AlphaFold Database monomer PDB | yes |
| the numbering map | `features/residue_annotation.csv`, columns `gene`, `position`, `canonical_position`, `ref_aa` | yes, for any lookup by screen position |
| the model URL list | `aiscientist/track1-firstprinciples/Q2-model_urls.tsv`, two columns `gene \t url` | only to re-download |

**Downloading**: the default `curl` User-Agent gets **HTTP 403** from a proxy on this
machine. Send a generic agent (`curl -A "python-requests/2.31"`). Never put the user's
name, email or any identifying string in a request header.

### 1.2 Parse

Read `ATOM` records of the **first model only** (stop at `ENDMDL`), altLoc blank or `A`,
atom names `N`, `CA`, `C`, `O`, `CB`. One residue per `(chain, resSeq, iCode)` in file
order. **The Cα B-factor column (61–66) is pLDDT**, not a temperature factor.

Refuse, loudly, anything with more than one chain, any insertion code, or any altLoc
beyond `A`. AlphaFold Database monomer models have none of these; if one appears, the
input is not what this code is for.

### 1.3 The algorithm — exact, no substitutions

Constants, all verbatim from `PDB-REDO/dssp` `libdssp/src/dssp.cpp` lines 243–249:

```
K_COUPLING            = -27.888   # kcal*A/mol  (= -332 * 0.42 * 0.20)
K_MIN_HBOND_ENERGY    = -9.9      # kcal/mol floor
K_MINIMAL_DISTANCE    = 0.5       # A
K_MINIMAL_CA_DISTANCE = 9.0       # A
K_MAX_PEPTIDE_BOND    = 2.5       # A
HBOND_CUTOFF          = -0.5      # kcal/mol, from ksdssp 040728 and the ChimeraX docs
```

**Step 1 — place the amide hydrogen.** For residue i:
```
H = N(i)
if residue i is NOT proline and residue i-1 exists in the same chain
   and |C(i-1) - N(i)| <= K_MAX_PEPTIDE_BOND:
       H = N(i) + ( C(i-1) - O(i-1) ) / |C(i-1) - O(i-1)|
```
The displacement is a **unit** vector, so N–H is 1.0 Å, pointing from the preceding
carbonyl oxygen toward its carbon. For proline and for a chain's first residue, H stays
on N, which is how DSSP marks "no donor here".

**Step 2 — the energy.** For donor i, acceptor j:
```
if residue i IS proline:            return 0.0      # no N-H exists; do not compute
if any of H,N (donor) or O,C (acceptor) is missing: return 0.0
d_HO, d_HC, d_NC, d_NO = the four distances
if min(d_HO, d_HC, d_NC, d_NO) < K_MINIMAL_DISTANCE:  E = K_MIN_HBOND_ENERGY
else: E = K_COUPLING/d_HO - K_COUPLING/d_HC + K_COUPLING/d_NC - K_COUPLING/d_NO
E = round(E * 1000) / 1000                           # DSSP compatibility
E = max(E, K_MIN_HBOND_ENERGY)
```

**Step 3 — the candidate pairs.** For every i < j with |Cα(i) − Cα(j)| ≤ 9.0 Å: compute
donor i → acceptor j **always**, and donor j → acceptor i **only when j ≠ i+1**. That
single asymmetry is why DSSP never reports a residue donating to its immediate
predecessor. Keep every energy below 0; a bond exists when E < `HBOND_CUTOFF`.

**Step 4 — secondary structure.** `Hbond(a, d)` below means "the C=O of a accepts from the
N–H of d", **first index the acceptor** — this is Kabsch–Sander's own order and the easiest
thing in the whole spec to get backwards.

- *n*-turn at i: `Hbond(i, i+n)` with no chain break between i and i+n.
- *n*-helix: `nturn(i, n) and nturn(i+1, n)` assigns residues i+1 … i+n the code
  **H** for n=4, **G** for n=3, **I** for n=5. Apply in the order I, G, H so H wins ties.
- parallel bridge(i, j): `[Hbond(i-1,j) and Hbond(j,i+1)] or [Hbond(j-1,i) and Hbond(i,j+1)]`
- antiparallel bridge(i, j): `[Hbond(i,j) and Hbond(j,i)] or [Hbond(i-1,j+1) and Hbond(j-1,i+1)]`
  (evaluate parallel first; a pair that is parallel is not also tested as antiparallel)
- bridge-flagged residues: a run of 1 is **B**, a run of ≥ 2 is **E**.
- priority H > B > E > G > I > T. Anything left that lies inside any 3-, 4- or 5-turn span
  is **T**; the rest is `-`.
- chain break between k and k+1 when `|C(k) - N(k+1)| > K_MAX_PEPTIDE_BOND` or the chains
  differ.

**Step 5 — dihedrals.** φ(i) = dihedral(C(i−1), N(i), Cα(i), C(i));
ψ(i) = dihedral(N(i), Cα(i), C(i), N(i+1));
ω(i) = dihedral(Cα(i−1), C(i−1), N(i), Cα(i)).
**IUPAC sign.** If you write your own dihedral routine, the sign is the bug you will have:
my first version was flipped on every residue and only an independent implementation
caught it. Cross-check against `Bio.PDB.vectors.calc_dihedral` on ≥ 100 residues before
trusting it (§4 test T3).

### 1.4 Outputs

```python
assign(pdb_path, cutoff=-0.5) -> {
  "residues": [ {chain, resseq, aa, plddt, atoms} , ... ],   # file order
  "ss":       [ "H" | "G" | "I" | "E" | "B" | "T" | "-" , ... ],
  "dihedrals":[ (phi|None, psi|None, omega|None), ... ],
  "donors":   { donor_index: [ (acceptor_index, energy), ... ] },  # sorted ascending
  "acceptors":{ acceptor_index: [ (donor_index, energy), ... ] },  # sorted ascending
}
```
Plus a lookup by screen coordinates:
```python
at(gene, position) -> {"model_index", "plddt", "dssp", "phi", "psi", "omega",
                       "best_donor_partner", "best_donor_energy",
                       "best_acceptor_partner", "best_acceptor_energy",
                       "authenticated": bool, "note": str}
```

### 1.5 The authentication gate — non-negotiable, and it must fail loudly

Before any geometry is returned for `(gene, position)`:

1. map `position` → `canonical_position` from `features/residue_annotation.csv`;
2. assert `canonical_position` is present in the model's residue numbers;
3. **assert the model's residue at that number equals `ref_aa`**.

If any step fails, return `authenticated: False` with the reason and **no geometry**.
Do not fall back to `position` when `canonical_position` is missing, and do not return
a nearest residue.

**Hard-coded expectations, asserted at import, which fail the build if the data changes:**

| gene | screen sequence | model | expected behaviour |
|---|---|---|---|
| BRCA1 | `P38398-7` | `AF-P38398-F1` | 1,862 of 1,884 annotation rows map; all 1,862 amino acids match |
| HNRNPU | `Q00839-2` | `AF-Q00839-F1` | 806 of 806 map and match |
| PELP1 | `ENSP00000301396` | `AF-Q8IZL8-F1` | 1,130 of 1,130 map and match; **2 proline positions still fail the residue check and must be excluded** |
| **NF1** | `P21359-2` | `AF-P21359-5-F1`, **593 residues** | **only 593 of 2,818 rows map, and only 574 of those 593 match.** Treat NF1's structural columns as UNUSABLE project-wide until reconciled |
| **BRCA2** | `P51587` | **none** (AlphaFold Database returns HTTP 404; 3,418 residues, above the single-fragment limit) | always abstain |

Net coverage to expect on the proline set: **2,448 of 2,646 rows, 380 of 413 positions,
45 of 46 genes.**

### 1.6 Failure modes to handle explicitly

| failure | what to do |
|---|---|
| no model file for the gene | `authenticated: False`, note `"no AlphaFold DB model for this accession"` |
| `canonical_position` beyond the model's length | `authenticated: False`, note with the position number |
| model residue ≠ `ref_aa` | `authenticated: False`, note naming both residues. **Never return the geometry anyway** |
| HTTP 403 on download | retry with a generic User-Agent; a 403 body is 134 bytes of HTML, so **check the first line is `HEADER`** before trusting a downloaded file |
| missing N, Cα, C or O | energy 0.0 for any pair involving it; φ/ψ/ω `None` |
| chain break | no turn, helix or bridge may span it; φ/ψ `None` across it |
| peptide bond > 1.5 Å | should never happen (max observed 1.390 Å over 25,413 bonds). If it does, the parse is wrong — raise, do not continue |
| ω near 0° at pLDDT < 70 | **do not emit a *cis* call.** Below pLDDT 50 this predictor gives non-*trans* bonds for all residue types at 16.50% |
| a "satisfied" counterfactual donor at a cut-off other than −0.5 | refuse. The −0.75 kcal/mol cell is 7 positions and 11 fatal calls and inverts at −1.0 |

---

## 2. S-B — the proline abstention

### 2.1 Signature

```python
proline_verdict(gene, position, ref_aa, alt_aa) -> {
  "call":   "abstain" | "tolerated_by_physics" | "fatal_by_physics",
  "reason": str,                  # names the geometry, not a number
  "class":  str,                  # the proline_class value
  "inputs_used": {"plddt":…, "dssp":…, "phi":…, "psi":…, "omega":…,
                  "cf_donor_energy":…, "cf_donor_partner":…,
                  "model":"AF-…", "structure_is_predicted": True},
  "cannot_say": str,
}
```

### 2.2 The rule, in full. There is no `fatal_by_physics` branch, and that is deliberate.

```
if ref_aa != "P":                           return None        # not this rule's business
if alt_aa == "P":                           raise ValueError   # impossible: 0 of 19,578 rows
if not authenticated:    call = "abstain"; reason = the authentication note
elif plddt < 70:         call = "abstain"; reason = "pLDDT %.1f below the D-020 floor of 70"
elif dssp in ("H","G","I") and dist_from_helix_nterm <= 3 and not cf_donor_satisfied:
                         call = "tolerated_by_physics"
                         reason = ("proline at position %d of a %d-residue %s helix; the "
                                   "amide hydrogen a substitution restores reaches no "
                                   "acceptor (best %.3f kcal/mol to %s), so the "
                                   "hydrogen-bond axis is inert here")
else:                    call = "abstain"; reason = "<class>: no first-principles call"
```

**Why no fatal branch.** The measured fatal rates are: helix N-terminal cap 16.09%,
coil/turn 18.82%, helix-interior kink 9.26%, strand/extended 5.30%, low-confidence 5.53%,
against 8.77% overall — and **every one of those spreads is substitution type**
(P→F 13.89%, P→L 7.04%, P→S 3.99% irrespective of geometry). A fatal branch would be the
volume feature with extra steps.

**The `tolerated_by_physics` branch fires on 174 rows / 28 positions / 16 genes and its
measured fatal rate is 16.09%, which is ABOVE the 8.77% base rate.** So on this data the
branch is *wrong in the direction it claims*, and its entire justification is the physics
in `Q2-proline_rule.md` §3a plus the one-sided-label caveat (D-045). **Ship it behind a
flag, default OFF, and report the validation number with and without it.** If it does not
help on `ffff-val`, delete it and keep only the abstention. That is the expected outcome
and it is not a failure of the worker.

### 2.3 Expected firing counts, to assert in a test

| branch | rows | positions |
|---|---|---|
| `abstain`, authentication | 198 | 33 |
| `abstain`, pLDDT < 70 | 1,465 | 223 |
| `abstain`, no call | 809 | 129 |
| `tolerated_by_physics` | 174 | 28 |
| total | **2,646** | **413** |

### 2.4 `cannot_say`, returned on every call verbatim

> "One-directional: proline is never introduced, 0 of 19,578 missense rows (measure:
> curated missense rows), because a proline codon is CCN and a cytosine base editor only
> destroys cytosines. This call rests on a PREDICTED structure, uses no perturbation data,
> and says nothing about conservation, cell line, pathway, essentiality, whether the edit
> occurred, side-chain contacts or water-mediated hydrogen bonds. The counterfactual
> hydrogen-bond energy is computed on an unrelaxed backbone and is a lower bound."

---

## 3. Harness adapter

```python
# aiscientist/skills/adapters/backbone_hbonds_adapter.py
def handle(request: dict) -> dict
# request: {"changes": [{"gene","position","ref_aa","alt_aa"}, ...]}
# response: {"verdicts": [ ... ], "grounded_in": "...", "cannot_say": "..."}
```
No file paths in the response, no repository contents, and no number without the measure
that produced it. `grounded_in` names the AlphaFold Database model entry per gene and
states "predicted structure".

---

## 4. Tests the worker must write, with the numbers to assert

| id | test | assertion |
|---|---|---|
| **T1** | φ against the existing pipeline | `features/residue_annotation.csv` `phi_deg` vs computed φ: **2,448 of 2,448 proline rows within 0.1°**, 0 rows above 1° |
| **T2** | peptide bond length | over all 25,413 bonds in the 46 models: min ≥ 1.30, max ≤ 1.40, **0 above 1.5 Å** |
| **T3** | dihedral sign, against an independent library | `Bio.PDB.vectors.calc_dihedral` on all 187 interior HRAS residues × (φ, ψ, ω) = 561 angles, **0 mismatches above 0.01°**. This test exists because the first implementation was sign-flipped on every residue |
| **T4** | the physics self-check | at pLDDT ≥ 70 over the 46 models, proline against all residues: **H enrichment 0.398 (143/724 vs 8,147/16,436)**, E 0.481, coil 3.040, turn 1.643 |
| **T5** | proline is never a donor | for every proline in every model, the donor energy to every acceptor is exactly 0.0 |
| **T6** | the donor yardstick | real non-proline donors at pLDDT ≥ 70 in DSSP H: **n = 8,031, median −2.215 kcal/mol, 60.9% below −2.0**. Counterfactual proline donors in H: **n = 143, median −0.397, 0.0% below −2.0** |
| **T7** | authentication | NF1 → 16 of 20 proline positions unauthenticated; BRCA2 → all 15 unauthenticated; PELP1 → 2 unauthenticated; total **198 of 2,646 rows** |
| **T8** | the *cis* gate | 306 rows have \|ω\| < 90°; **only 6 survive the pLDDT ≥ 70 gate**, from 1 position in 1 gene. No *cis* call may be emitted below the gate |
| **T9** | the cut-off sweep is reported, not chosen | the sweep output must contain all seven cut-offs with their position counts; a build that hard-codes anything but −0.5 fails |
| **T10** | `approx_secondary_structure` is not an input | grep the skill for `approx_secondary_structure`; it may appear only in a comparison report, never in a call |

---

## 5. Scoring, and the three pre-registered falsifiers

Score **on `ffff-val` only**. `ffff-proto5` is touched once, at the end, and its `private/`
is not read. Missense only, never pooled with stop-gains (D-023). Reported pooled **and**
per gene with each gene's fatal-call count beside it (D-308). Bar: mean missense MCC
**+0.091** at the 5-fatal / 20-total gate, which is 20.6% of the measured pooled ceiling
of **+0.441** (D-030, D-038 — the gate is quoted with the number, always).

Stratify by substitution type. **A proline term that gains only on P→F has gained
nothing**, because P→F is the most fatal substitution everywhere regardless of geometry.

| falsifier | what kills the claim |
|---|---|
| **confined to low confidence** | if the gain lives below pLDDT 70, it is a structure-prediction artefact. 1,465 of 2,646 proline rows are there |
| **redundant with the baseline** | if the gain disappears when charge, volume, hydropathy and RSA are in the model, the term is the volume feature renamed. P→F is +134 Å³ on proline, P→L +55, P→S −20 |
| **it is the single-guide subset** | if the gain holds on `n_guides == 1` and not on `n_guides >= 2`, it is editing or measurement noise. This is exactly what killed the ζ axis: 2.47× against 1.21× |
| **it is gene reputation** | if it survives pooled but not within gene, it is D-013 again. The ζ axis was higher in 6 genes and lower in 8 |

---

## 6. What NOT to build

| do not build | why, with the number |
|---|---|
| a *cis*-proline rule | 1 distinct position at pLDDT ≥ 70; the 306 raw *cis* rows are a sub-50-pLDDT artefact (16.50% of **all** residue types there) |
| a distance-from-helix-N-terminus term | non-monotone: satisfied fractions 21.7%, 0.0%, 62.5%, 0.0%, 66.7% at distances 0, 1, 2, 3, 5, on 1–23 positions per cell |
| a ψ(i−1) ζ-basin term | 16.26% vs 6.59% pooled, and it fails confidence, guide-count and within-gene control |
| a β-strand proline term | 13 distinct positions in the whole panel have a real hydrogen-bonded bridge at a measured proline |
| anything keyed on `approx_secondary_structure` | it labels 73.98% of proline rows `approx_strand`; it is near-constant on this class, and it is φ/ψ renamed (D-034) |
| a relaxed-backbone counterfactual | it needs a force field. Not first principles, not in this box, and Track 1's whole claim is that its score is honest out-of-sample because it uses no fitting |
| an NF1 or BRCA2 structural feature | NF1's model is a 593-residue isoform with 19 mismatched positions; BRCA2 has none |

---

## 7. Hand-offs

- **To Q3 (beta-branch introduction)**: `assign()`'s `ss` array is the hydrogen-bonded
  element assignment Q3's spec requires in place of `approx_secondary_structure`, and the
  helix element bounds give distance-from-either-end. Q3 must apply the same
  authentication gate and will lose the same genes.
- **To Q4 (buried charge with a named partner)**: `donors` and `acceptors` give every
  backbone donor and acceptor within 9 Å of a buried polar group, with named partners and
  energies. Q4's own side-chain pair search is separate and this does not replace it.
- **To Q5 (abstention)**: the 198 authentication failures and the 1,465 sub-pLDDT-70 rows
  are 1,663 of 2,646 proline rows that must abstain. Q5's `abstain.csv` should carry the
  same reason strings.
- **To the emperor, as a decision, not a finding**: NF1's structural columns rest on a
  593-residue isoform model and 19 positions carry another residue's geometry. Every
  result in any track that uses NF1's `rsa`, `plddt`, `phi_deg`, `psi_deg` or
  `approx_secondary_structure` should be rechecked. **My default if nobody decides: treat
  them as unusable.**
