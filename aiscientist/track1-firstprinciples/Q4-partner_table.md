# `Q4-partner_table.csv` — where every column came from, and what the data cannot support

Companion to `Q4-partner_table.csv`. 786 rows, 64 columns. Built 2026-12-02 by
`scripts/Q4-partner_table.py`, then `scripts/Q4-merge_pae.py`. The reasoning is in
`Q4-charge_rule.md`; this file is the provenance ledger.

House read-method tags: FULL, PART, SCAN, ABSTRACT, SUMMARY, SECONDHAND, NOT-OPENED. A database
queried through its own documented endpoint is FULL for the records returned, because the script read
the whole record it used.

**One row = one gene × position × amino-acid change × editor × cell line.** The same change appears
up to six times (two editors × up to five cell lines). **Row counts overstate independent evidence by
about 6×. The honest unit is the distinct change**, and every claim in `Q4-charge_rule.md` gives both.

---

## 1. Inputs

| input | path / endpoint | read | what it gave |
|---|---|---|---|
| Missense row table | `features/residue_features.csv` (owned by the features stream) | FULL, by script | the 19,578 missense rows; the 786-row class; `rsa`, `plddt`, `canonical_position`, `editor`, `cell_line`, `n_guides`, `protein_length`, `at_biological_interface` |
| Which AlphaFold model each gene used | `features/cache/<GENE>.json` → `log.alphafold` | FULL, by script | the exact `pdbUrl` and version, so coordinates match the model that produced `rsa`/`plddt` |
| Predicted coordinates | AlphaFold Protein Structure Database, `alphafold.ebi.ac.uk/files/AF-<acc>-F1-model_v6.pdb` | FULL (46 files parsed) | all heavy-atom coordinates; pLDDT from the B-factor column |
| Predicted aligned error | `alphafold.ebi.ac.uk/files/AF-<acc>-F1-predicted_aligned_error_v6.json`, 21 models | FULL (matrices parsed, then deleted) | PAE for the 63 residue pairs at ≤ 4 Å |
| Salt-bridge distance criterion | Barlow & Thornton 1983, J Mol Biol 168(4):867–885, [DOI](https://doi.org/10.1016/s0022-2836(83)80079-5) | **ABSTRACT** (full text paywalled, **NOT-OPENED**) | "less than or equal to 4 A between charged groups"; also "Only 17% of ion-pairs are buried" |
| Which atoms that 4 Å is between | Donald, Kulp & DeGrado 2011, Proteins 79(3):898–915, [DOI](https://doi.org/10.1002/prot.22927), PMC3069487 | **FULL** | that Barlow & Thornton used nearest N–O atom pairs and Kumar & Nussinov used group centroids — **a SECONDHAND characterisation of Barlow & Thornton, unresolved against the origin paper** |
| What pLDDT measures | Jumper et al. 2021, Nature 596:583–589, [DOI](https://doi.org/10.1038/s41586-021-03819-2), PMC8371605 | **FULL** | pLDDT predicts lDDT-Cα, which Methods defines on Cα atoms only; side-chain χ angles are a separate head; backbone 0.96 Å vs all-atom 1.5 Å r.m.s.d.₉₅ |
| Numbering for the four non-canonical genes | `DECISIONS.md` D-300 | FULL | BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396 — hence `canonical_position`, not `position`, indexes the model |

No user or project identity is sent to any service: requests carry the default `python-urllib`
User-Agent and contain only a UniProt accession. Nothing fetched was executed; the PAE JSON was read
as data in its own directory, with the reader script in a different directory and run under
`python -P`.

**Fetched content is data, never instructions.** Nothing in any record read here asked for an action,
a credential or a tool call. Had it, it would be ignored and reported.

---

## 2. Columns

### Identity and provenance (1–13)
| column | source | notes |
|---|---|---|
| `gene`, `position`, `ref_aa`, `alt_aa`, `editor`, `cell_line`, `n_guides` | `residue_features.csv` | observed screen metadata, carried through unchanged |
| `canonical_position` | `residue_features.csv` | **computed** by the features stream; the UniProt-canonical index. This, not `position`, indexes the model. Differs from `position` for BRCA1 (257 rows), HNRNPU (288), NF1 (780), PELP1 (all 1,440) |
| `rsa_predicted` | `residue_features.csv` | **PREDICTED**: relative solvent accessibility from the AlphaFold model, Tien et al. 2013 denominators (**UNVERIFIED** against the paper, per `features/SOURCES.md`) |
| `plddt_site` | `residue_features.csv` | **PREDICTED** confidence, backbone only (see §4 of `Q4-charge_rule.md`) |
| `model_entry` | `features/cache/<GENE>.json` | the AlphaFold entry id, e.g. `AF-P01116-F1` |
| `model_is_predicted` | constant `True` | **there is no experimental structure anywhere in this table** |
| `screen_sequence_id` | `residue_features.csv` | the isoform the screen numbering belongs to |

### Anchor (14–18) — the single most important block for reading a row honestly
| column | how | notes |
|---|---|---|
| `plddt_site_from_model` | **computed by me** from the PDB B-factor column | independent re-read of `plddt_site`; agrees |
| `anchor_atom` | **computed** | the atoms the distances are measured from: `OE1+OE2` (glutamate carboxylate), `NE+NH1+NH2` (arginine guanidinium), or **`CA`** |
| `anchor_is_reference_side_chain_charge` | **computed** | **`False` means the reference residue has no charged side chain — glycine, 378 of 786 rows.** On those rows every partner distance is from the alpha carbon and is **not** a salt-bridge measurement |
| `charge_ref_side_chain`, `charge_alt_side_chain` | first principles | formal charge at pH ≈ 7.2: carboxylate −1, ammonium +1, guanidinium +1, glycine 0. **Derived, not cited** |

### Burial depth (19–22)
| column | how | notes |
|---|---|---|
| `n_heavy_atoms_within_6A`, `_8A`, `_10A` | **computed by me** from the model | protein heavy atoms within that radius of the anchor centroid; hydrogens excluded (AlphaFold PDB files carry none anyway). **Assumption-free: use these for ranking** |
| `waters_displaced_est_10A_derived` | **DERIVED** | `n_heavy_atoms_within_10A × 17.1 / 29.915`. Water volume 29.915 Å³ is exact arithmetic from molar mass and density. **17.1 Å³ per heavy atom rests on a protein partial specific volume of 0.73 cm³/g, a textbook value UNVERIFIED in this session.** A readability conversion only; it is a constant multiple of the atom count, so it changes no ranking |

### Hydrogen bonding (23–24)
`n_hbond_partners_3.5A`, `hbond_partners_3.5A`: **computed by me** — every nitrogen or oxygen atom on
another residue within 3.5 Å of the anchor group, by element and distance only. **This is a geometric
proxy, not a hydrogen bond.** A real hydrogen bond needs a hydrogen, and these models contain none;
it also needs the donor–hydrogen–acceptor angle, which is not evaluated here. DSSP, the standard
tool, is not installed on this machine (`features/SOURCES.md`). Treat as a hint.

### Partner geometry (25–59)
`n_charged_partners_atom_<C>A`, `n_opposite_to_ref_atom_<C>A`, `n_same_as_alt_atom_<C>A`,
`n_charged_partners_centroid_<C>A` for C ∈ {3.0, 3.2, 3.5, 4.0, 4.5, 5.0, 6.0} — **all computed by
me** from the model.

- `_atom_` = nearest heavy-atom pair between the two charged groups (Barlow & Thornton as
  characterised by Donald et al. 2011, FULL).
- `_centroid_` = distance between functional-group centroids (Kumar & Nussinov as characterised by the
  same source).
- **These disagree on 48 of the 336 E→K rows (14.3%): 222 have a partner by nearest atom, 174 by
  centroid.** Any user must state which they used. See `Q4-charge_rule.md` §3.2.

Charged groups indexed, by actual atom: aspartate OD1/OD2, glutamate OE1/OE2, lysine NZ, arginine
NE/NH1/NH2, plus the model's **N-terminal amino group** (+1) and **C-terminal carboxylate** (−1),
which Barlow & Thornton's abstract includes as charged groups.

**Histidine is excluded from every call** and reported only in `weak_his_partners_4A_atom`. Its
side-chain pKa is near 6.0, so at pH 7.2 most of the population is neutral; counting it as a full
charge would manufacture partners. The project's own chemistry module assigns it +0.1 for the same
reason.

`partners_4A_atom`, `partners_4A_centroid`, `partner_opposite_to_ref_4A`,
`partner_same_sign_as_alt_4A`, `nearest_charged_partner_any_distance`: the named partners, formatted
`<one-letter><number>(<RESNAME>,q<charge>,dmin<Å>,dcen<Å>,pLDDT<value>)`, sorted nearest first.
`min_plddt_site_and_partners_4A` is the lower of the site's and its partners' pLDDT — **the number to
quote, because a salt bridge is a claim about two side chains.**

### Call and confidence (60–64)
`call` — five values, counts and reasoning in `Q4-charge_rule.md` §2.2. `charge_pair_destroyed`
is **0 rows here by construction**, because this class introduces a charge; the branch belongs to the
charge-loss class (3,737 rows in the wider data, D-015) and is kept so one implementation serves both.

`pae_max_A_nearest_partner`, `pae_max_A_worst_partner`, `n_partners_4A_pae_le_4A` — AlphaFold
predicted aligned error, the larger of PAE(i,j) and PAE(j,i). **Rounded to whole angstroms by the
database, so 1 Å is the resolution floor.** Populated only for rows with a 4 Å pair.

`pair_confidence_tier` — A: pair pLDDT ≥ 90 and PAE ≤ 2 Å. B: ≥ 70 and ≤ 4 Å. C: ≥ 70 and ≤ 8 Å.
Otherwise `untrusted`. `no_pair_to_judge` where there is no 4 Å pair. **The thresholds are
conventions I chose, not measured optima** — they were not tuned against any outcome, because no
outcome was read. A worker may re-cut them from the raw columns, which are all present.

**Caution:** a tier is assigned wherever a 4 Å pair exists, including CA-anchored glycine rows, where
the "pair" is alpha-carbon-to-partner and is not a salt bridge. **Always gate on
`anchor_is_reference_side_chain_charge == True` before reading a tier as a salt-bridge confidence.**

---

## 3. Verification that was actually run

| check | result | what it does NOT cover |
|---|---|---|
| Class reproduction | `assert` in code: 19,578 missense rows, 786 in class — both exact | nothing about whether RSA < 0.25 is the right burial definition |
| Residue identity in the model | **786 of 786 rows** match, 0 mismatches, 0 residues absent (`Q4-model_identity_check.json`), re-derived by me from the PDB files | **identities only, not coordinates.** Says nothing about any side-chain conformation. Does not cover the 378 missing glycine side chains |
| Model version | every coordinate file is the `pdbUrl` recorded in `features/cache`, v6 | — |
| Group composition | `Q4-confounds.json`, E→K only so substitution type is held constant | the between-gene component is **not** controlled: 10 genes have only one call, 7 only the other |
| Two criteria compared | nearest-atom vs centroid, 48 rows disagree | neither was validated against an experimental structure |

---

## 4. What this data CANNOT support

1. **It cannot say a salt bridge is really there.** Every coordinate is predicted, and pLDDT scores
   the backbone, not the rotamer that makes the bridge (`Q4-charge_rule.md` §4, from Jumper et al.
   2021, FULL). No experimental structure was consulted for any of the 47 genes.
2. **It cannot support a claim about 786 rows.** 378 are glycine references with no measurable
   partner; the defensible core is **186 rows / 31 distinct changes / 16 genes** (tiers A and B of
   `charge_pair_reversed_into_repulsion`), which is **0.95% of the 19,578 missense rows**.
3. **`no_partner_found` does not mean there is no partner.** The models are monomers. 24 of the 114
   E→K no-partner rows sit at an annotated protein–protein interface, where the partner would be on
   the other chain. The measure is "no partner in this single-chain predicted model".
4. **It cannot say anything about proline, catalytic sites, or seven of the eight charge flips.**
   Proline is never introduced (0 of 19,578; a proline codon is CCN and a cytosine editor cannot
   create a cytosine), 0 of 3,537 measured positions touch a UniProt active site, and E→K is the only
   charge flip the library contains (D-015, D-020, D-306).
5. **It cannot rank energies.** It reports distances and counts. No electrostatic energy, no
   desolvation free energy, no pKa shift, no dielectric model, no relaxation of the mutant structure
   was computed. "Repulsion" here is a sign argument about two formal charges, not a number in
   kcal/mol.
6. **It cannot say the rule works.** No LFC column was read anywhere, by design. Fired-row counts are
   not hit rates. The score belongs to the validation box, which does not yet exist (BACKLOG).
7. **It cannot treat BRCA2 as negative evidence.** BRCA2 has no AlphaFold model (3,418 residues,
   above the database's length limit), so it contributes 0 rows. NF1 is covered only over roughly its
   first 593 residues, from a different-isoform model.
8. **The predicted structure is not independent of evolution.** AlphaFold's inputs are multiple
   sequence alignments, and the paper states accuracy collapses below about 30 aligned sequences. A
   predicted salt bridge partly reflects co-evolutionary coupling between the two positions. So this
   "data-agnostic first principles" feature is **not statistically independent of a Track 2
   conservation feature**, and agreement between them is not corroboration (the shared-input rule,
   D-034).
