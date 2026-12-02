# SPEC — `buried_charge_partner`: the Track 1 salt-bridge rule, for a worker to implement

Queen: Track 1 Q4 (buried charge and the partner). Written 2026-12-02.
Research behind it: `Q4-charge_rule.md`. Data provenance: `Q4-partner_table.md`.
**You do not need to repeat the research. You do need to read §7 of this spec before you start.**

Named `Q4-saltbridge-SPEC.md` rather than `Q4-SPEC.md` because another queen is also writing `Q4-*`
files into this directory; do not assume any other `Q4-*` file is mine.

---

## 1. What you are building

One skill file plus one harness adapter. Given a gene, a residue position, a reference amino acid and
an alternative amino acid, it answers: **was there a charge pair at that buried position in the
predicted structure, and what does this substitution do to it?** It returns a call, the named partner
residues with distances, a confidence tier, and an explicit abstention when it cannot know.

Deliverables, per `aiscientist/HIERARCHY.md` ("what every deliverable must have"):

1. `aiscientist/skills/buried_charge_partner/buried_charge_partner.py` — runs standalone.
2. `aiscientist/skills/buried_charge_partner/adapter.py` — callable by the box's agent as a tool.
3. `aiscientist/skills/buried_charge_partner/GROUNDING.md` — what it is grounded in and what it
   cannot say. **Copy §7 of this spec into it verbatim.** State which box it was tuned on (answer:
   none, see §6).
4. A measured score against the +0.441 pooled ceiling, labelled pooled — **on the validation box
   only**, and only once that box exists.

---

## 2. Inputs

### 2.1 Build-time inputs (already on disk, do not re-derive)

| input | path | notes |
|---|---|---|
| Precomputed partner table | `aiscientist/track1-firstprinciples/Q4-partner_table.csv` | 786 rows, 64 columns. Column meanings in `Q4-partner_table.md` |
| PAE per pair | `aiscientist/track1-firstprinciples/Q4-pae_pairs.json` | already merged into the CSV; keep for re-cutting tiers |
| Confound composition | `aiscientist/track1-firstprinciples/Q4-confounds.json` | you must honour §5.3 |
| Identity check | `aiscientist/track1-firstprinciples/Q4-model_identity_check.json` | 786/786 pass |
| Missense rows | `features/residue_features.csv` | owned by the features stream; read-only |

### 2.2 Run-time inputs (for positions not in the precomputed table)

The precomputed table covers only the 786 rows of this class. To answer a position outside it, you
need coordinates:

- **Fetch script, already written and tested:**
  `aiscientist/track1-firstprinciples/scripts/Q4-fetch_models.py`
  Run: `python -P Q4-fetch_models.py <features/cache dir> <empty out dir>`
  It downloads exactly the `pdbUrl` recorded in `features/cache/<GENE>.json`, so coordinates match
  the model that produced the `rsa` and `plddt` columns. Skip-if-done. ~16 MB for 46 models, about a
  minute. **46 of 47 genes; BRCA2 has no model.**
- **Models are NOT in the repository.** They are re-downloadable; do not commit them. Do not write
  them to `C:\` root or to `D:\` (3.9 GB free). Use a session scratch directory.
- Geometry code to copy, do not rewrite: `scripts/Q4-partner_table.py` — PDB parser (pLDDT comes from
  the B-factor column), the 10 Å cell-hash neighbour grid, the charged-group atom table, the anchor
  logic, the five-valued call.

---

## 3. The rule, step by step

Implement exactly this. Every constant is named; none was fitted to any outcome.

```
INPUT: gene, position, ref_aa, alt_aa
```

**Step 0 — applicability gate.** Proceed only if `alt_aa in {D, E, K, R}` (the substitution
introduces a charge) AND predicted `rsa < 0.25` (buried). Otherwise return
`{"applicable": false, "reason": "not a buried charge introduction"}`.
*Why RSA < 0.25:* the whole mechanism is that a buried charge is unscreened. The oily protein
interior has an effective dielectric constant near 4–10 against water's ~80, so the same charge pair
interacts roughly ten times more strongly when buried. On the surface, water cancels the field and
the argument evaporates. 0.25 is the class definition inherited from the king's count table; it is a
convention, not a measured optimum, and the raw RSA must be returned so a caller can re-cut it.

**Step 1 — resolve numbering.** Index the model by `canonical_position`, **never** by the screen's
`position`. Four genes are not UniProt canonical — BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2,
PELP1 ENSP00000301396 (D-300) — and the AlphaFold models are built on the canonical accession, so
using `position` silently shifts every residue number for 2,765 rows.

**Step 2 — verify the residue.** Assert that the model's residue at `canonical_position` is `ref_aa`.
If not, return `call = "model_residue_mismatch"` and abstain. (All 786 precomputed rows pass; a new
position may not.)

**Step 3 — find the anchor.** The reference residue's own charged functional group:

| reference residue | anchor atoms | formal charge at pH ≈ 7.2 |
|---|---|---|
| glutamate (E) | OE1, OE2 (carboxylate oxygens) | −1 |
| aspartate (D) | OD1, OD2 | −1 |
| lysine (K) | NZ (ammonium nitrogen) | +1 |
| arginine (R) | NE, NH1, NH2 (guanidinium nitrogens) | +1 |
| **anything else, incl. glycine** | **none exists** | — |

If there is no charged side-chain group, return `call = "not_measurable_no_side_chain"` and
**abstain**. Set `anchor_atom = "CA"` and still populate the neighbourhood columns for a human
reader, but **the rule must not fire.** This is 378 of the 786 rows (48.1%), all glycine references.
*Why:* glycine's side chain is one hydrogen. The group that would form the bridge does not exist in
the wild-type model, and a lysine's terminal nitrogen sits ~6.4 Å from its own alpha carbon with four
rotatable bonds deciding the direction. There is nothing to measure.

**Step 4 — index charged groups in the model.** Same atom table as Step 3, for every residue, plus
the model's N-terminal amino group (+1) and C-terminal carboxylate (−1).
**Exclude histidine from the call.** Its side-chain pKa is near 6.0, so at pH 7.2 most of the
population is neutral; report it separately in `weak_his_partners_4A_atom`. Counting it as a full
charge manufactures partners.

**Step 5 — measure distances two ways, and report both.**
- `d_min_atom` = minimum distance over all (anchor atom, partner atom) pairs.
- `d_centroid` = distance between the two functional-group centroids.

**Default criterion: `d_min_atom <= 4.0 Å`.** Rationale, with the honest caveat: the 4 Å figure
traces to Barlow & Thornton 1983 (J Mol Biol 168:867–885,
[DOI](https://doi.org/10.1016/s0022-2836(83)80079-5)), whose abstract says "less than or equal to 4 A
between charged groups" — read **ABSTRACT only; the full text is paywalled and was NOT-OPENED.**
Donald et al. 2011 (Proteins 79:898–915, [DOI](https://doi.org/10.1002/prot.22927), read **FULL**)
characterises that cutoff as being between nearest N–O atom pairs, and Kumar & Nussinov's as between
group centroids. **I could not resolve the disagreement from the origin paper.** On our own rows the
two criteria disagree on 48 of 336 E→K rows (14.3%): 222 pass by nearest atom, 174 by centroid.
**Your output must name which criterion it used.** Both counts are already in the CSV at seven
cut-offs each.

**Step 6 — make the call.** With `q_ref` the reference side chain's charge and `q_alt` the introduced
one's:

| condition | call | fires? |
|---|---|---|
| reference has no charged side chain | `not_measurable_no_side_chain` | **no — abstain** |
| no opposite-charge partner within cut-off | `no_partner_found` | **no — abstain** (see §5.2) |
| a partner opposite to `q_ref`, and `q_alt * q_ref < 0` | `charge_pair_reversed_into_repulsion` | **YES** |
| a partner opposite to `q_ref`, and `q_alt * q_ref > 0` | `charge_pair_retained_geometry_altered` | **no — abstain** |
| a partner opposite to `q_ref`, and `q_alt == 0` | `charge_pair_destroyed` | out of scope here |

`charge_pair_reversed_into_repulsion` is the only firing call, and in this library it is reachable
only from **E→K**: the attraction between a carboxylate and an ammonium or guanidinium group becomes a
repulsion between two positive groups, buried, with no water to screen them. `charge_pair_destroyed`
is **0 rows in this class by construction** (the class introduces a charge) — keep the branch, because
the same code must later serve the 3,737 charge-loss rows (D→N, E→Q; D-015).
R→K abstains because arginine and lysine are both +1: the attraction survives, only the geometry
changes (arginine's flat guanidinium grips a carboxylate with two hydrogen bonds in a six-atom ring;
lysine's single ammonium nitrogen cannot). That is a real but much weaker defect, and this rule has
no calibration for it.

**Step 7 — confidence, and it needs two numbers, not one.**
- `min_plddt_site_and_partners` = the **lower** of the mutated residue's pLDDT and its partners'. A
  salt bridge is a claim about two side chains. Using the site's own number alone counts 162 rows
  confident at a floor of 90 where only 126 survive the pair minimum — **36 rows, 22%, inflated.**
- `pae_max` = AlphaFold predicted aligned error for the pair, `max(PAE(i,j), PAE(j,i))`. Fetch with
  `scripts/Q4-pae_pairs.py`; already merged for all 63 precomputed pairs. **Rounded to whole
  angstroms by the database — 1 Å is the resolution floor.**

| tier | condition |
|---|---|
| **A** | pair pLDDT ≥ 90 **and** PAE ≤ 2 Å |
| **B** | pair pLDDT ≥ 70 **and** PAE ≤ 4 Å |
| C | pair pLDDT ≥ 70 **and** PAE ≤ 8 Å |
| untrusted | anything else |

**FIRE ONLY ON TIERS A AND B. Abstain on C and untrusted.**
These thresholds are conventions I chose and did **not** tune against any outcome. If you re-cut
them, say so and keep the raw columns.
Why PAE and not pLDDT alone: PEX10 E116K and PEX6 E221K both clear pLDDT ≥ 70 and have PAE of 9 and
12 Å **for the very pair the claim is about**. No pLDDT threshold catches them.

**Step 8 — burial depth, as a continuum.** Return `n_heavy_atoms_within_6A/_8A/_10A` around the anchor
centroid. **Rank on the raw atom count.** `waters_displaced_est_10A_derived` is a constant multiple
(×0.572) for human readability, and one of its two constants (protein partial specific volume
0.73 cm³/g) is a textbook value **unverified in this session** — so it must never decide anything.
Depth is not a relabelling of RSA: over the E→K rows, `r(RSA, depth10A) = −0.651`, so `r² = 0.42` and
more than half the variance is independent.

---

## 4. Outputs

### 4.1 Per query (the adapter's return value)

```json
{
  "applicable": true,
  "gene": "RNH1", "position": 231, "canonical_position": 231,
  "ref_aa": "E", "alt_aa": "K",
  "call": "charge_pair_reversed_into_repulsion",
  "fires": true,
  "criterion": "nearest_heavy_atom_pair_4.0A",
  "partners": [
    {"resname": "LYS", "number": 205, "charge": 1,
     "d_min_atom_A": 2.68, "d_centroid_A": 2.82, "plddt": 98.9, "pae_max_A": 1}
  ],
  "n_same_sign_partners": 1,
  "rsa_predicted": 0.1718,
  "n_heavy_atoms_within_10A": 140,
  "min_plddt_site_and_partners": 98.88,
  "pair_confidence_tier": "A",
  "structure_is_predicted": true,
  "model_entry": "AF-P13489-F1",
  "limits": ["pLDDT is a backbone (lDDT-Calpha) confidence and does not score the side-chain rotamer this call depends on",
             "monomer model: a partner on another chain cannot be seen"]
}
```

`structure_is_predicted` must be `true` in every response and must not be omittable. A computed label
is marked computed; a predicted structure is labelled predicted, every time.

### 4.2 Per batch (what you report)

Always both rows **and** distinct changes, because one change appears up to 6× (editor × cell line):

- fired rows / distinct changes / genes, by tier;
- abstained rows, **split by reason**: `not_measurable_no_side_chain`, `no_partner_found`,
  `charge_pair_retained_geometry_altered`, tier C, untrusted;
- `no_partner_found` split by the `at_biological_interface` flag (see §5.2);
- the criterion used (nearest-atom or centroid) and the cut-off.

### 4.3 Expected applicability — state this before any score

| quantity | rows | distinct changes | genes | % of 19,578 missense rows |
|---|---|---|---|---|
| class as defined by the king | 786 | 131 | 32 | 4.0% |
| measurable (reference has a charged side chain) | 408 | 68 | — | 2.1% |
| `charge_pair_reversed_into_repulsion`, any tier | 222 | 37 | 16 | 1.13% |
| **FIRING SET: tiers A + B** | **186** | **31** | **16** | **0.95%** |

**0.95%, not 4.0%.** If your implementation reports much more than 186 rows firing, you have a bug —
most likely you let glycine rows through Step 3, or read a tier without gating on
`anchor_is_reference_side_chain_charge == True` (tiers are assigned to CA-anchored rows too, where the
"pair" is alpha-carbon-to-partner and is not a salt bridge).

The 16 genes: CUL3, EEF2, ERBB2, FBXO42, HNRNPU, HRAS, KPNB1, MED12, NF2, PELP1, PEX10, PEX6,
PIK3CA, POLR1C, RNH1, SF3B1.

---

## 5. Failure modes — each one is a real way this gets silently wrong

**5.1 Numbering.** Using `position` instead of `canonical_position` shifts every residue for BRCA1,
HNRNPU, NF1 and PELP1. **Test:** assert the model residue equals `ref_aa` for all 786 rows; the
expected answer is 786/786 (`Q4-model_identity_check.json`). A wrong frame matches about 1 in 20 by
chance, so this test has no ambiguous middle (D-300).

**5.2 `no_partner_found` is not an absence.** The models are **monomers**. If the glutamate's partner
is an arginine on the *other* protein in a complex, it is not in the file. **24 of the 114 E→K
no-partner rows (21.1%) sit at an annotated protein–protein interface, against 8.1% of the
partner-found rows** — a 2.6× enrichment. Jumper et al. 2021 (FULL) names the failure directly:
*"AlphaFold is much weaker for proteins that have few intra-chain or homotypic contacts compared to
the number of heterotypic contacts"*. **Never report `no_partner_found` as "no salt bridge". Report
it split by the interface flag, and call it "no partner in this single-chain predicted model".**

**5.3 Composition, the trap this project fell into nine times.** Before any comparison of the two
groups:
- **Hold substitution type constant.** Compare only within E→K. Across types you are also comparing
  glycine loss, which is a different mechanism with 3,098 rows of its own.
- **Stratify by gene, or restrict to the 6 genes carrying both calls** (EEF2, ERBB2, KPNB1, MED12,
  NF2, RNH1). 10 genes have only `reversed` and 7 only `no_partner`, so a pooled comparison is also a
  comparison of 16 genes against 13. Report both the stratified and the pooled number.
- Already checked clean (`Q4-confounds.json`): editor ratio identical (5.0 : 1 in both groups), cell
  line proportions identical, guides per row equal, RSA near-identical. Protein length differs
  slightly and **in the direction that works against the claim** (the no-partner group is longer on
  average, 1,037 vs 961), so this is not D-038's length artefact. pLDDT and depth also run against
  the flattering direction.

**5.4 Do not treat this feature as independent of Track 2.** AlphaFold's inputs are multiple sequence
alignments, and its accuracy collapses below about 30 aligned sequences (Jumper et al. 2021, FULL,
Fig. 5a). A predicted salt bridge therefore partly reflects co-evolutionary coupling between the two
positions. **If a conservation feature and this feature agree, that is one estimate, not two**
(D-034). Say so in `GROUNDING.md`.

**5.5 Tuning.** **Never fit the cut-off, the pLDDT floor, the PAE floor or the tier boundaries against
any LFC.** No LFC column was read in producing any number in this spec, deliberately. Tune on
`ffff-val` once it exists (BACKLOG); **never on `ffff-proto5`, and never read its `private/`.** Report
the validation score and the single test score side by side; the gap is the finding.

**5.6 Coverage gaps that are not evidence.** BRCA2 has no AlphaFold model (3,418 residues, over the
database's length limit) and contributes 0 rows — that is a gap, not a negative result. NF1's model is
`AF-P21359-5-F1`, a 593-residue model of a different isoform, so NF1 is covered only over roughly its
first 593 residues.

**5.7 Scale.** 786 rows, 46 models, max 2,177 residues. The reference implementation runs in seconds
in pure Python with a 10 Å cell hash. If you reach for a structural-biology dependency, you have
overbuilt. Check the resource guard before anything heavy; the machine is shared and was at WARN
throughout this work.

---

## 6. Which box this was developed on

**Neither.** No box's oracle, labels or `private/` was read. The class was defined from
`features/residue_features.csv` (the curated screen table, owned by the features stream) and the rule
from the chemistry plus three primary records. Every count in this spec is a count of rows the rule
*could* fire on, never of rows it got right. So there is nothing yet to report against the +0.441
pooled ceiling, and `GROUNDING.md` must say exactly that until a validation score exists.

---

## 7. What this contribution CANNOT say — copy this into `GROUNDING.md` verbatim

1. **It cannot say a salt bridge is really there.** Every coordinate is from a **predicted** model. No
   experimental structure was consulted for any of the 47 genes. pLDDT is the model's confidence in
   the **alpha-carbon** position — Jumper et al. 2021 (FULL) states that pLDDT "reliably predicts the
   Cα local-distance difference test (lDDT-Cα) accuracy", and its Methods define lDDT-Cα on Cα atoms
   only. The carboxylate oxygen and ammonium nitrogen that make the bridge are three and four
   rotatable bonds away from that alpha carbon. Side-chain χ angles are predicted by a **separate**
   head of the network, which pLDDT does not score, and the paper's own CASP14 numbers put all-atom
   error at 1.5 Å against 0.96 Å for the backbone. A rotamer correct only to within 40° (the paper's
   own criterion) moves a glutamate's oxygen by more than 1 Å — a quarter of the 4 Å budget.
   **A predicted side chain's rotamer is the least reliable part of a predicted model, and it is
   exactly what this rule depends on.**
2. **Per-atom confidence does not exist for these models.** AlphaFold 2 emits one number per residue
   (pLDDT) and one per residue pair (PAE). There is nothing finer to look up. PAE **is** available —
   not in the `.pdb` files, but as a separate file in the same database, and it was fetched for all 63
   pairs — and it is rounded to whole angstroms, so 1 Å is the floor. The statement that side chains
   are less reliable than backbones is **inference from the paper's measured backbone/all-atom gap**,
   tagged as inference, not a number read off any model.
3. **It cannot support a claim about 786 rows.** 378 of them (48.1%) have glycine as the reference
   residue, which has no side chain, so the group that would form the bridge does not exist in the
   wild-type model and the question has no answer there. The defensible firing set is **186 rows / 31
   distinct changes / 16 genes = 0.95% of the 19,578 missense rows.**
4. **`no_partner_found` does not mean there is no partner.** The models are monomers. 24 of 114 such
   E→K rows sit at an annotated protein–protein interface, where the partner would be on another
   chain. The measure is "no partner in this single-chain predicted model", and that is how it must be
   written.
5. **Row counts are not independent evidence.** One change appears up to six times (two editors ×
   five cell lines). 222 rows are 37 distinct changes. Always report both.
6. **It cannot rank energies.** It reports distances, signs and atom counts. No electrostatic energy,
   no desolvation free energy, no pKa shift, no explicit dielectric model, and no relaxation of the
   mutant structure was computed. "Repulsion" is a sign argument about two formal charges, not a
   number in kcal/mol. A rule that says *which* rows are worse, not *how much*, cannot be calibrated
   against LFC magnitude (task 2).
7. **The 4 Å criterion is a convention, and I could not pin down whose.** The origin paper's full text
   is paywalled (NOT-OPENED); its abstract says "between charged groups" while Donald et al. 2011
   (FULL) characterises it as between nearest N–O atom pairs. The two readings disagree on 48 of 336
   E→K rows. The sweep from 3.0 to 6.0 Å is a smooth ramp (228 → 342 rows) with no natural break, so
   there is no distance the physics puts there.
8. **The hydrogen-bond columns are not hydrogen bonds.** They count nitrogen and oxygen atoms within
   3.5 Å. These models contain no hydrogens, no donor–hydrogen–acceptor angle was evaluated, and DSSP
   is not installed on this machine. A geometric hint.
9. **It cannot say the rule works.** No LFC was read anywhere in producing it. Fired-row counts are
   not hit rates, and the validation box does not yet exist.
10. **It is not independent of evolution, so it is not independent of Track 2.** AlphaFold is trained
    on the PDB and driven by multiple sequence alignments; a predicted contact partly encodes
    co-evolutionary coupling between the two positions. Calling this feature "data-agnostic first
    principles" is true of the *chemistry* in the rule and **false of the coordinates it runs on**. If
    this feature and a conservation feature agree, that is **one** estimate, not two.
11. **It says nothing about why the cell died.** It names a proximate molecular defect — a buried
    charge pair turned into a repulsion. It does not connect that to a pathway or to a death route,
    and the screen's LFC cannot grade that step at all (D-018, D-045).
12. **It cannot test most of the chemistry this mechanism belongs to.** Our cytosine base editors
    reach 26 of 380 possible substitutions. E→K is the only charge flip in either direction; the other
    seven need an adenine editor or codon-level saturation (D-015 addendum). Proline is never
    introduced (0 of 19,578) and 0 of 3,537 measured positions touch a UniProt active site (D-020,
    D-306). **This rule is not weak because buried charge reversal is unimportant; it is narrow
    because the library can only make one of the eight flips.** Those are different claims and must not
    be swapped.
