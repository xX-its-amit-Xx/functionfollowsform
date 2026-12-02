# Q2 — where every column of `Q2-proline_classes.csv` came from

Companion to `Q2-proline_rule.md`. 2,646 rows x 58 columns. Written 2026-12-02.

Read methods used throughout, as HIERARCHY.md requires: **FULL** (whole record read),
**PART** (named section read), **SCAN**, **ABSTRACT**, **SUMMARY**, **SECONDHAND**,
**NOT-OPENED**. Verbatim quotation only from FULL or PART.

---

## 1. Chain of custody — every input, with how it was read

| # | input | what it gave | read method | note |
|---|---|---|---|---|
| 1 | `features/residue_features.csv` | the 2,646 rows: gene, position, ref/alt amino acid, editor, cell line, guide count, LFC, accession, screen sequence id, UniProt feature types, pLDDT, RSA, `approx_secondary_structure` | **FULL, by computation** | our own curated file |
| 2 | `features/residue_annotation.csv` | `canonical_position` (the position → model-numbering map), the pipeline's `phi_deg` / `psi_deg` used as an independent check on my own | **FULL, by computation** | our own curated file |
| 3 | `features/cache/*.json`, 47 files | each gene's AlphaFold Database entry id and model URL (`log.alphafold.pdb_url`) | **FULL, by computation** | 46 URLs; BRCA2 carries `"error": "api: <HTTPError 404: 'Not Found'>"` |
| 4 | AlphaFold Database, 46 predicted PDB models | all backbone coordinates (N, Cα, C, O, Cβ) and the per-residue pLDDT in the Cα B-factor column | **FULL, by computation** | downloaded to `C:\Temp\ffff-track1\pdb\`; URLs listed in `Q2-model_urls.tsv`. **Predicted structures, labelled predicted.** 16 MB total |
| 5 | AlphaFold Database API, `/api/prediction/P21359` | the fact that accession P21359 returns isoform models -5 (593 aa), -4 (1,598 aa) and -3 (551 aa) and **no canonical model** | **FULL** | this is what established defect 1 in §8 of the rule file |
| 6 | **Kabsch W, Sander C (1983)** "Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features", *Biopolymers* 22(12):2577–2637, PMID 6667333, DOI 10.1002/bip.360221211 | the algorithm, in principle | **NOT-OPENED** | Wiley returned **HTTP 403 Forbidden**. Stopped there; no mirror hunted. PubMed holds no abstract for it either ("[Abstract not available]"). Bibliographic details from the PubMed record, read FULL |
| 7 | `PDB-REDO/dssp`, `libdssp/src/dssp.cpp` (the maintained DSSP program) | the energy constants, the amide-hydrogen placement rule, the proline exclusion, the Cα–Cα screen, the chain-break test | **PART, read FULL for lines 243–249, 370–410 and 715–810** | the authors' maintained program; quoted verbatim in §2 below |
| 8 | `ksdssp` 040728 (UCSF, distributed with Chimera) | the same energy formula in a second notation, the −0.5 kcal/mol cut-off default, the n-turn / helix / bridge pattern conditions, minimum helix and strand length 3 | **PART, read FULL for the H-bond and pattern routines** | fetched from a kernel.org Gentoo distfiles mirror as `ksdssp-040728.shar` |
| 9 | ChimeraX `dssp` command documentation | that −0.5 kcal/mol is the default and is attributed to Kabsch and Sander, with their own remark that "A good H-bond has about −3 kcal/mol binding energy" | **FULL** | corroborates item 8's constant |
| 10 | `pdb-redo.eu/dssp/about` and the CMBI DSSP output documentation | that DSSP reports "electrostatic H-bond energy", in two columns per bond type to allow bifurcated bonds, and that "More formal definitions are given in the Kabsch and Sander paper" | **FULL** | confirms neither page reproduces the formula |
| 11 | `features/baseline_results.json`, `_meta` | the six fatal LFC thresholds (5th percentile of non-targeting control guides per editor × cell line) | **FULL, by computation** | copied, not refitted |
| 12 | `features/annotate.py` lines 160–175 | that `approx_secondary_structure` is a two-box rule on φ and ψ | **PART** | quoted in KING-PLAN.md; re-read here |
| 13 | `Bio.PDB.vectors.calc_dihedral`, Biopython 1.88 | an independent dihedral implementation, used only as a check | **run, output read FULL** | caught a sign-flip bug in my own routine |
| 14 | `DECISIONS.md` entries D-015 and addendum, D-020, D-023, D-034, D-038, D-040, D-045, D-048, D-204, D-300, D-306, D-308 | the established facts and the standing rules | **PART** | not the other 82 |
| 15 | `aiscientist/HIERARCHY.md`, `aiscientist/track1-firstprinciples/KING-PLAN.md` | my tier, the rules, the validation/test split, the question | **FULL** | |

**Inputs found to be retellings of other inputs already in this table** (the requirement
that one such be identified):

- **Item 12 is a retelling of items 2 and 4.** `approx_secondary_structure` is computed
  from `phi_deg` and `psi_deg`, which are computed from the model coordinates. It is not
  an independent witness to secondary structure and is used in this deliverable **only**
  as the thing being compared against, never as an input to a call.
- **Items 7, 8, 9 and 10 are all retellings of item 6**, which I could not open. Four
  sources, one paper. ksdssp and PDB-REDO/dssp agree exactly on the energy formula, and
  that is agreement on transcription, not independent corroboration of the physics
  (D-034). The whole hydrogen-bond assignment in this deliverable therefore rests on a
  **single primary record that was NOT-OPENED**, reconstructed from its own program's
  source code. That is the weakest link in the chain and it is named here rather than
  buried.
- **`pipeline_plddt` (item 1) and `plddt` (item 4) are the same number read twice.** They
  agree on every usable row. That is a join check, not two measurements.

**Nothing in any fetched record was treated as an instruction.** No fetched page or API
response asked for one. The PubMed tool's own output carries a legal notice demanding
attribution and DOI links; that is the tool's terms of use, honoured here in item 6, and
is data about the tool, not direction for the work.

---

## 2. The algorithm, quoted verbatim from the source I could read

From `PDB-REDO/dssp`, `libdssp/src/dssp.cpp`, lines 243–249 (**read FULL**):

```
	kMinimalDistance = 0.5f,
	kMinimalCADistance = 9.0f,
	kMinHBondEnergy = -9.9f,

	kCouplingConstant = -27.888f, //	= -332 * 0.42 * 0.2
	kMaxPeptideBondLength = 2.5f;
```

From the same file, `residue::assignHydrogen()`, lines ~388–403 (**read FULL**):

```
		mH = mN;

		if (mType != kProline and mPrev != nullptr)
		{
			auto pc = mPrev->mC;
			auto po = mPrev->mO;
			auto CODistance = static_cast<float>(distance(pc, po));
			mH.mX += (pc.mX - po.mX) / CODistance;
			...
		}
```

From the same file, `CalculateHBondEnergy()`, lines 726–748 (**read FULL**):

```
	if (inDonor.mType != kProline)
	{
		double distanceHO = distance(inDonor.mH, inAcceptor.mO);
		double distanceHC = distance(inDonor.mH, inAcceptor.mC);
		double distanceNC = distance(inDonor.mN, inAcceptor.mC);
		double distanceNO = distance(inDonor.mN, inAcceptor.mO);

		if (distanceHO < kMinimalDistance or ... )
			result = kMinHBondEnergy;
		else
			result = kCouplingConstant / distanceHO - kCouplingConstant / distanceHC
			       + kCouplingConstant / distanceNC - kCouplingConstant / distanceNO;

		// DSSP compatibility mode:
		result = std::round(result * 1000) / 1000;
```

**`if (inDonor.mType != kProline)` is the physical premise of this whole question, written
into the reference program**: a proline donor returns exactly 0, because its ring nitrogen
carries no hydrogen. The real DSSP does not compute an energy for it at all.

From `ksdssp` 040728, `Residue::hBondedTo()` (**read FULL**):

```
	const float q1 = 0.42;
	const float q2 = 0.20;
	const float f = 332;
	...
	float E = q1 * q2 * (1 / rON + 1 / rCH - 1 / rOH - 1 / rCN) * f;
	return E < hBondCutoff;
```
and `static float hBondCutoff = -0.5;`, `static int minStrandLength = 3;`,
`static int minHelixLength = 3;`.

The two forms are algebraically identical: 0.42 × 0.20 × 332 = 27.888, and
−27.888·(1/d_HO − 1/d_HC + 1/d_NC − 1/d_NO) = 27.888·(1/d_NO + 1/d_HC − 1/d_HO − 1/d_NC).

Pattern conditions, from `ksdssp` `findTurns`, `markHelices` and `findBridges` (**read
FULL**), in Kabsch–Sander's own index order where **Hbond(i, j) means the C=O of i accepts
from the N–H of j — the first index is the ACCEPTOR**:

- *n*-turn at i: Hbond(i, i+n).
- *n*-helix: two consecutive *n*-turns, Hbond(i, i+n) and Hbond(i+1, i+1+n), assigns
  residues i+1 … i+n. n=4 → H, n=3 → G, n=5 → I.
- parallel bridge(i, j): [Hbond(i−1, j) and Hbond(j, i+1)] or [Hbond(j−1, i) and
  Hbond(i, j+1)].
- antiparallel bridge(i, j): [Hbond(i, j) and Hbond(j, i)] or [Hbond(i−1, j+1) and
  Hbond(j−1, i+1)].

**We IMPLEMENTED this; we did not run DSSP.** `mkdssp` and `dssp` are both absent from this
machine. The implementation is `scripts/Q2-ks_hbond.py`, 100% standard library.

**What my implementation does NOT include**: β-bulge merging, β-ladder and sheet labelling,
ladder pruning at the minimum strand length, the 'S' bend code (which needs the Cα-only
κ angle, not a hydrogen bond), and the κ/α/TCO/chirality geometry columns. The B-versus-E
split is my own rule — a bridge-flagged residue in a run of one is B, in a run of two or
more is E — not DSSP's ladder-based one.

---

## 3. Column by column

Column names are grouped. `pipeline_*` columns come from our existing curated files and are
carried for comparison; everything else I computed in this unit.

### Identity and label (from input 1, read FULL by computation)

| column | meaning |
|---|---|
| `gene`, `position`, `ref_aa`, `alt_aa`, `substitution` | the change as the screen records it; `ref_aa` is always `P` |
| `canonical_position` | input 2's map from screen position to the model's residue number. **For BRCA1, HNRNPU, NF1 and PELP1 this differs from `position`** (D-300) |
| `editor`, `cell_line`, `n_guides`, `lfc_mean` | the measurement context. 84.39% of rows have `n_guides == 1` (D-038) |
| `uniprot_accession`, `screen_sequence_id`, `alphafold_entry` | provenance of the sequence and the model |
| `fatal_threshold_lfc` | input 11, the 5th percentile of non-targeting control guides for this (editor, cell line). Copied, not refitted |
| `is_fatal` | `lfc_mean < fatal_threshold_lfc`. **A computed label, never observed**, and one-sided: a near-zero LFC is ambiguous between tolerated and never edited (D-045) |
| `uniprot_exp_ss`, `has_uniprot_exp_ss` | `Helix`, `Beta strand` and/or `Turn` extracted from input 1's `uniprot_feature_types`. **Experimentally derived**, from real structures, and the only non-predicted structural witness in the file. 450 rows, 70 positions, 23 genes |

### Carried for comparison, not used in any call (inputs 1, 2 and 12)

| column | meaning |
|---|---|
| `pipeline_plddt`, `pipeline_rsa` | from input 1; `pipeline_plddt` agrees with my `plddt` on every usable row |
| `pipeline_approx_ss` | input 12, the φ/ψ two-box rule. **A retelling of `pipeline_phi_deg` / `pipeline_psi_deg`**, present only to be compared against |
| `pipeline_phi_deg`, `pipeline_psi_deg` | input 2. Used as the independent check on my dihedral code: max deviation 0.1° on 2,448 of 2,448 rows |

### Authentication (computed, input 4 against inputs 1 and 2)

| column | meaning |
|---|---|
| `structure_usable` | True only if a model exists, `canonical_position` is present in it, **and the model's residue is PRO**. 2,448 of 2,646 rows |
| `structure_note` | why not, in words. 90 rows "no AlphaFold DB model" (BRCA2), 96 "canonical_position N absent from model" (NF1, 16 positions), 12 "model residue is VAL/SER, screen says P" (PELP1, 2 positions) |
| `model_len`, `model_resname` | the model's residue count and the residue actually found at the mapped position |

### Geometry (computed from input 4; **predicted structure, labelled predicted**)

| column | meaning |
|---|---|
| `plddt` | the Cα B-factor of the AlphaFold PDB record, which is where AlphaFold writes pLDDT. 0–100, **confidence in a prediction, not a measurement** |
| `phi_deg`, `psi_deg` | the proline's own backbone rotations, IUPAC sign, verified against Biopython to 0.01° |
| `omega_deg` | Cα(i−1)–C(i−1)–N(i)–Cα(i), the rotation about the peptide bond *before* this residue |
| `is_cis` | `abs(omega_deg) < 90`. **Uninterpretable below pLDDT 70** — see §4 of the rule file |
| `psi_prev_deg` | ψ of residue i−1, the pre-proline axis. Present on all 2,448 usable rows |
| `phi_next_deg` | φ of residue i+1 |

### Hydrogen-bond assignment (computed, §2's algorithm)

| column | meaning |
|---|---|
| `dssp_ss`, `dssp_ss_prev`, `dssp_ss_next` | H, G, I, E, B, T or `-` at i−1, i, i+1. **Computed by my implementation, not by DSSP** |
| `helix_code`, `helix_len`, `pos_in_helix`, `dist_from_helix_nterm`, `dist_from_helix_cterm` | the helix element the proline sits in and where in it. Populated on 300 rows (48 positions) |
| `acceptor_partner`, `acceptor_energy_kcal`, `acceptor_ON_dist_A` | the strongest **real** donor to the proline's own carbonyl oxygen, named as one-letter amino acid plus model residue number, with its Kabsch–Sander energy and the O···N distance. 2,238 rows, 349 positions |
| `cf_donor_partner`, `cf_donor_energy_kcal`, `cf_donor_HO_dist_A`, `cf_donor_NO_dist_A`, `cf_donor_satisfied` | **THE COUNTERFACTUAL.** The amide hydrogen a substitution restores, placed by DSSP's own rule as if the residue were not a proline, and the strongest acceptor it reaches on the **unrelaxed** backbone. `cf_donor_satisfied` is energy < −0.5 kcal/mol. 2,262 rows, 350 positions. **Not part of DSSP; my own construction** |
| `prev_donor_partner`, `prev_donor_energy_kcal`, `next_donor_partner`, `next_donor_energy_kcal` | the strongest real donor bond made by residues i−1 and i+1, so the neighbouring backbone's state is in the row |
| `nturn4_acceptor`, `nturn3_acceptor` | does the proline's C=O accept from residue i+4 / i+3 — the raw pattern that defines a helix, exposed so a worker need not re-derive it |

### The calls (computed; every one a computed label)

| column | values |
|---|---|
| `proline_class` | `no_structure`, `low_confidence_or_disordered`, `cis_proline`, `helix_N_cap`, `helix_interior_kink`, `strand_or_ppii`, `coil_turn_other`. **Priority order matters and the pLDDT gate is first** |
| `hbond_axis` | `donor_restored_and_satisfied` / `donor_restored_unsatisfied`, or empty where no structure |
| `hinge_axis` | `inside_hbonded_element` (DSSP H/G/I/E/B) / `free_backbone` |

**Two classes were added beyond the five the question named**, and the counts say why:
`no_structure` (198 rows — the question's five classes have nowhere to put a gene with no
model) and `coil_turn_other` (186 rows, 29 positions — prolines in a confident turn or
coil that is neither helix, strand nor extended; forcing them into `strand_or_ppii` would
have inflated that class by 37%).

---

## 4. Constants, every one of them, and whether it was swept

| constant | value used | source | swept? |
|---|---|---|---|
| Kabsch–Sander coupling constant | −27.888 kcal·Å/mol | input 7, verbatim | no — it is the formula |
| minimum H-bond energy floor | −9.9 kcal/mol | input 7, verbatim | no |
| minimal inter-atom distance | 0.5 Å | input 7, verbatim | no |
| Cα–Cα screening cut-off | 9.0 Å | input 7, verbatim | no — it only excludes pairs that cannot bond |
| maximum peptide bond length (chain break) | 2.5 Å | input 7, verbatim | no — measured max in these models is 1.390 Å, so it never fires |
| **H-bond energy cut-off** | **−0.5 kcal/mol** | inputs 8 and 9 | **YES: −0.1, −0.2, −0.3, −0.4, −0.5, −0.75, −1.0. Non-monotone and sign-changing; this killed the rule** |
| **pLDDT floor** | **70** | D-020 | **YES: 0, 50, 70, 80, 90. Monotone, and not proline-specific** |
| *cis* threshold on \|ω\| | 90° | the standard *cis*/*trans* midpoint | no — the ω distribution in these models is bimodal at 0 and 180 with almost nothing between, so any threshold in 60–120° gives the same count |
| α basin | φ ∈ [−160, −20], ψ ∈ [−120, +50] | **mine, chosen round** | no — and that is a limitation, stated in §3c of the rule file |
| ζ basin | φ ∈ [−180, −90], ψ ∈ [+40, +100] | **mine, chosen round** | no — same limitation |
| helix N-cap distance | ≤ 3 residues from the element's N-terminus | **mine**, from the fact that residues 1–4 of an α-helix have no i−4 partner inside it | the distance axis itself was tested and is **non-monotone** (§3b); the class is retained only because the question names it |
| minimum helix / strand length | 3 | input 8 | not applied — I keep raw per-residue codes, which is a difference from DSSP |

---

## 5. What this data cannot support

- **It cannot support a fatal/tolerated predictor.** See §10 of the rule file. Four
  independent controls each killed a candidate contrast.
- **It cannot support any claim about proline introduction.** 0 of 19,578 missense rows.
- **It cannot support a *cis*-proline rule.** 1 distinct position at pLDDT ≥ 70.
- **It cannot support an energy comparison to real thermodynamics.** The Kabsch–Sander
  energy is an electrostatic model with two point charges and no angular term; the DSSP
  source itself carries the comment `// TODO: use the angle to improve bond energy
  calculation.` It separates bonded from not-bonded; it is not a free energy.
- **It cannot support anything about side chains.** The algorithm reads N, Cα, C and O
  only. Side-chain hydrogen bonds, water-mediated bonds, salt bridges and rotamers are all
  invisible to it, and pLDDT is a backbone confidence that overstates what is known about
  side-chain positions.
- **It cannot support the NF1 or BRCA2 structural columns anywhere in this project.** 19
  NF1 positions carry a different residue's geometry; BRCA2 has no model. I checked the
  proline rows; the rest is unchecked and should be rechecked by whoever owns the features
  stream.
- **It cannot support treating 2,646 as a sample size.** 413 distinct positions, 84.39% of
  rows on one guide.
- **It cannot support any statement about an experimental structure of these proteins.**
  Every structural number here comes from a predicted model, and the only experimental
  witness in the file is UniProt's Helix / Beta strand / Turn annotation on 450 rows / 70
  positions / 23 genes.

---

## 6. Reproducing it

```
# 1. the model URLs, from our own cache
python -P scripts/Q2-curate_proline.py   # reads features/cache/*.json for the URLs

# 2. download the 46 predicted models (a plain User-Agent is required; the
#    default curl agent gets HTTP 403 from a proxy on this machine)
#    URLs are in Q2-model_urls.tsv -> C:\Temp\ffff-track1\pdb\

# 3. authenticate the numbering BEFORE trusting any geometry
python -P scripts/Q2-check_numbering.py <repo_root> C:/Temp/ffff-track1/pdb

# 4. curate
python -P scripts/Q2-curate_proline.py <repo_root> C:/Temp/ffff-track1/pdb <out_dir>

# 5. the controls and the confound tests
python -P scripts/Q2-controls.py       C:/Temp/ffff-track1/pdb
python -P scripts/Q2-controls2.py      C:/Temp/ffff-track1/pdb <out.json>
python -P scripts/Q2-final_tables.py   Q2-proline_classes.csv <out.json>
python -P scripts/Q2-zeta_confounds.py Q2-proline_classes.csv <out.json>
```

`-P` keeps the script's own directory and the current directory off `sys.path`, so a
planted `json.py` in a download folder cannot run on `import json`. The scripts live in
`scripts/`, the downloaded models in `C:\Temp\ffff-track1\pdb\`, and paths are passed as
arguments — never run an interpreter from inside the data directory.

Machine-reproducibility notes: no DSSP binary (`mkdssp`, `dssp` both absent); Biopython
1.88 present and used only for the dihedral cross-check; the models are 16 MB and belong
on C:, not in the repository (D: had 3.9 GB free).

Supporting JSON written alongside: `Q2-proline_stats.json` (every census),
`Q2-tables.json` (the rule file's tables), `Q2-controls-donor-yardstick.json`,
`Q2-controls-preproline.json`, `Q2-zeta_confounds.json`.
