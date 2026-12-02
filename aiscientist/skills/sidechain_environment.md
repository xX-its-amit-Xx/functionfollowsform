# `sidechain_environment` — the side-chain layer

**Track 1, data-agnostic first principles.** Worker deliverable, 2026-12-02.
Files: `aiscientist/skills/sidechain_environment.py` (the skill),
`aiscientist/skills/sidechain_environment_adapter.py` (the harness adapter), this page.

Terms are spelled out at first use because this page is read on its own.

---

## What it does

For one amino-acid change — gene, residue position, the replacement amino acid — it describes the
physical surroundings of that side chain, in three layers, each with its own abstention. All three
run on the **same** AlphaFold **predicted** monomer model, so they share one source of error and are
not three witnesses.

**Layer 1 — a real backbone hydrogen-bond assignment.** A *hydrogen bond* here is the Kabsch &
Sander electrostatic energy between a backbone amide nitrogen–hydrogen group (the donor) and a
backbone carbonyl carbon–oxygen group (the acceptor):

> E = Q/d(H,O) − Q/d(H,C) + Q/d(N,C) − Q/d(N,O),  Q = −27.888 kcal/mol·Å,
> counted as a bond when E < −0.5 kcal/mol

That is four point charges, two on each peptide unit: the partial positive on the amide hydrogen and
its nitrogen, the partial negative on the carbonyl oxygen and its carbon. The 1/d form is Coulomb's
law; the four terms are the two attractions (H···O, N···C) minus the two repulsions (H···C, N···O),
so the energy goes strongly negative only when the hydrogen sits close to the oxygen *and* the two
groups are aligned, which is what makes it a geometry test and not a distance test. The models
contain no hydrogen atoms, so the layer **places** the amide hydrogen 1.0 Å from the nitrogen along
the unit vector from the preceding residue's carbonyl oxygen to its carbonyl carbon — DSSP's own
rule, and a geometric construction, not an observation.
From the resulting bond set it derives the DSSP secondary-structure code (H α-helix, G 3₁₀ helix,
I π-helix, E extended β strand, B isolated bridge, T turn, `-` none), the contiguous element the
residue sits in, its length, the residue's distance to the nearer end of it, and whether this
residue's own backbone both donates and accepts a bond. **No DSSP binary exists on this machine**, so
the algorithm is implemented, via
`aiscientist/track1-firstprinciples/scripts/Q2-ks_hbond.py` (Q2's work), with a 9 Å cell-hash
neighbour search added so a 2,177-residue protein does not cost 2.4 million residue-pair tests.
*Why this matters:* **layer 1 uses N, CA, C and O only — backbone atoms — which is the part of a
predicted model its own confidence number actually scores.** It is the firmest of the three.

**Layer 2 — a beta-branched side chain introduced inside a hydrogen-bonded helix.** *Beta-branched*
means the second carbon of the side chain (C-β, attached to the backbone's α-carbon) carries two
further carbons instead of one: isoleucine, valine, threonine. Two substituents on C-β restrict
rotation about the Cα–Cβ bond, and in a **coiled** α-helix one of the remaining rotations collides
with the preceding turn's backbone carbonyl, so a helix pays a steric and entropic price an extended
strand does not. The gate: `alt ∈ {I,V,T}`, `ref ∉ {I,V,T}`, DSSP code helical, element length ≥ 6,
distance from the nearer end ≥ 2, **and the residue's own backbone hydrogen-bond-satisfied**. The
last condition is the part Q2 makes possible and the UniProt annotation cannot: "inside a
hydrogen-bonded element" measured from the bonds, not asserted from a label.
**This rule is shipped as a measured negative result — see "What it cannot say", item 3.**

**Layer 3 — a charge introduced at a buried position, checked against a NAMED partner at a MEASURED
distance.** The protein interior has an effective dielectric constant near 4–10 against water's ~80,
so the same pair of charges interacts roughly ten times more strongly when buried; on the surface
water cancels the field and the argument evaporates, which is why the gate is predicted relative
solvent accessibility < 0.25. The layer finds the reference residue's own charged group (glutamate
and aspartate carboxylate oxygens, lysine ammonium nitrogen, arginine guanidinium nitrogens), names
every oppositely charged group within 4.0 Å nearest-heavy-atom distance with its residue number and
both distances, and fires only on `charge_pair_reversed_into_repulsion`. Histidine is excluded from
the call and reported separately: its side-chain pKa is near 6.0, so at pH ≈ 7.2 most of the
population is neutral and counting it as a full charge manufactures partners.

**The general principle worth carrying out of this file:** an annotation tells you a label, a
geometry tells you a mechanism, and only the second one can be wrong in a way you can check. The
same distinction separates a diagnosis code from a measurement in a medical record, and a schema
column from the invariant it was meant to enforce in a database.

---

## What it is grounded in

| input | what it is | read method |
|---|---|---|
| `C:\Temp\ffff-track1\pdb\<GENE>.pdb`, 46 of 47 genes | AlphaFold Protein Structure Database monomer models, `model_v6`, the exact `pdbUrl` recorded in `features/cache/<GENE>.json`, so the coordinates are the same model that produced the `rsa` and `plddt` columns. **PREDICTED.** Re-downloadable with `scripts/Q4-fetch_models.py`; not in the repository | FULL (coordinates parsed) |
| Kabsch & Sander 1983, PMID 6667333, DOI 10.1002/bip.360221211 | the hydrogen-bond energy, the constants and the pattern rules | **NOT-OPENED** (Wiley paywall). Constants transcribed from PDB-REDO/dssp `libdssp/src/dssp.cpp` lines 243-249 and ksdssp 040728, both **FULL** |
| O'Neil & DeGrado, Science 250:646-651 (1990), PMID 2237415, via AAindex `ONEK900102` | helix propensities, kcal/mol, glycine = 0.00, more negative = more helix-stabilising. **Host system, carried in every response:** a designed non-covalent α-helical coiled-coil dimer, one solvent-exposed guest site surrounded by small neutral side chains, aqueous | numbers **SECONDHAND** (AAindex entry, FULL); primary paper **NOT-OPENED** (paywall) |
| Koehl & Levitt, AAindex `KOEP990101`/`KOEP990102` | the second helix scale and the sheet scale, carried alongside and **never averaged** with the first — different host, different assay, different zero | **SECONDHAND** (AAindex entries) |
| Barlow & Thornton 1983, J Mol Biol 168:867-885, DOI 10.1016/s0022-2836(83)80079-5 | the 4 Å salt-bridge criterion. Its abstract says "less than or equal to 4 A between charged groups"; Donald et al. 2011 (Proteins 79:898-915, **FULL**) reads that as nearest nitrogen–oxygen atom pairs, Kumar & Nussinov as group centroids | **ABSTRACT** only; full text paywalled, **NOT-OPENED** |
| Jumper et al. 2021 | that pLDDT scores the α-carbon, and that AlphaFold is weak where heterotypic contacts dominate | **FULL** |
| `features/residue_features.csv` | residue numbering (`canonical_position`, **never** `position`), predicted `rsa`, predicted-model confidence `plddt`, guide count. Four genes are not UniProt canonical — BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396 (D-300) | FULL |
| `Q4-partner_table.csv`, `Q4-pae_pairs.json` | the 786-row buried-charge class and the predicted aligned error of each specific pair | FULL |
| `Q3-secondary_structure_elements.csv` | 1,571 UniProt elements with evidence `ECO:0007829` / source PDB — curator-transferred from experimental structures, so **OBSERVED**. Used as the independent witness layer 1 is checked against, never as layer 1's input | FULL |

Each number is labelled where it comes from: the secondary structure is **computed** from a
**predicted** structure; the UniProt element beside it is **observed**. Two labels in one response.

---

## What it cannot say

1. **Nothing about a protein–protein interface as a mechanism class**, beyond what single-chain
   geometry gives it. Over 2,181 fatal and 11,878 non-fatal missense rows, an annotated interface is
   enriched among the fatal rows at only **1.15×**, against **2.29×** for a buried polar group and
   2.15× for buried bulk (D-306). Destabilisation is the testable mechanism here; an interface is
   not. A named partner *protein* bought as an assay is Track 3's territory.
   `no_partner_found` therefore means **"no partner in this single-chain predicted model"** and
   nothing more: 24 of 114 such glutamate-to-lysine rows (21.1%) sit at an annotated interface
   against 8.1% of partner-found rows, a 2.6× enrichment, and Jumper et al. 2021 (FULL) names the
   failure — *"AlphaFold is much weaker for proteins that have few intra-chain or homotypic contacts
   compared to the number of heterotypic contacts"*.
2. **Nothing about side-chain rotamer accuracy.** A *rotamer* is which of the few favoured rotations
   a side chain actually takes about its single bonds. pLDDT is confidence in the **α-carbon**
   position; the carboxylate oxygen and ammonium nitrogen that make a salt bridge are three and four
   rotatable bonds away, predicted by a separate head of the network that pLDDT does not score.
   CASP14 all-atom error 1.5 Å against 0.96 Å for the backbone; a rotamer correct only to within 40°
   moves a glutamate oxygen more than 1 Å, a quarter of the 4 Å budget. **Layer 3 depends on exactly
   the least reliable part of a predicted model. Layer 1 does not — it is backbone-only.** There is
   no finer confidence to look up: AlphaFold 2 emits one number per residue and one per pair, and the
   pair number is rounded to whole angstroms, so 1 Å is the floor.
3. **The beta-branch rule does not work and is not a predictor.** Increment over the comparator
   `buried_bulk + rsa + volume_delta`, grouped 5-fold cross-validation by gene at the same-budget
   threshold, 19,578 missense rows: Matthews correlation coefficient **0.0336 → 0.0360, +0.0024**.
   The control that kills it: in **beta strands**, where the mechanism cannot operate (the backbone
   is extended, not coiled, and Kim & Berg's experimental sheet scale makes isoleucine the *most*
   sheet-favouring of all twenty amino acids at −0.56 kcal/mol), the same gate gives a fatal-rate
   ratio of **2.63** against the helix ratio of **1.60**. A rule that fires at least as well where
   its own physics does not apply is measuring structural context, not propensity. Leave-one-gene-out:
   dropping TFRC takes 1.60 → 1.18, dropping BAX → 1.23. Carried as a labelled, low-weight,
   abstaining feature so a caller can see it and switch it off.
4. **It cannot say a hydrogen bond or a salt bridge is really there.** Every coordinate is predicted;
   no experimental structure was consulted for any of the 47 genes.
5. **It cannot rank energies of substitution.** Layer 1's kcal/mol are for the **wild-type** backbone.
   No mutant structure was built or relaxed; no desolvation free energy, pKa shift or explicit
   dielectric model. "Repulsion" is a sign argument about two formal charges, not a ΔΔG.
6. **It is not independent of evolution, so not independent of Track 2.** AlphaFold is driven by
   multiple sequence alignments and collapses below about 30 aligned sequences (Jumper, FULL,
   Fig. 5a), so a predicted contact partly encodes co-evolutionary coupling between the two
   positions. "Data-agnostic first principles" is true of the chemistry and **false of the
   coordinates**. If this skill and a conservation feature agree, that is **one** estimate (D-034).
7. **It cannot say why the cell died.** It names a proximate molecular defect. The screen's log fold
   change cannot grade the step from defect to death at all (D-018, D-045).
8. **It cannot say a change is tolerated.** The assay is one-sided: a near-zero log fold change is
   ambiguous between "tolerated" and "never edited" at an editing-failure rate of roughly a third
   (D-045). Non-firing is an abstention, never a vote the other way.
9. **It cannot test most of the chemistry it belongs to.** The cytosine base editors reach 26 of 380
   substitutions. Glutamate→lysine is the **only** charge flip in either direction. Proline is never
   introduced — **0 of 19,578 missense rows**, because a proline codon is CCN and a
   cytosine-to-thymine editor cannot create a cytosine. Valine is never introduced either
   (**0 of 19,578**), so layer 2's rule can never be checked in the reverse direction. 0 of 3,537
   measured positions touch a UniProt active site (D-015, D-020, D-306). The layer is **narrow
   because of the library**, not weak because the mechanism is unimportant.
10. **Coverage gaps are not negative results.** BRCA2 has no model (3,418 residues, over the
    database's length limit) and contributes nothing. NF1's model is `AF-P21359-5-F1`, 593 residues
    of a different isoform, so NF1 is covered only to about canonical position 593. PELP1 has
    reference residues with no UniProt counterpart; those return `no_canonical_position` rather than
    being attached to the wrong residue.

---

## How to call it

```
python -P aiscientist/skills/sidechain_environment.py --gene RNH1 --position 231 --alt K
python -P aiscientist/skills/sidechain_environment.py --gene BAX  --position 20  --alt I
python -P aiscientist/skills/sidechain_environment.py --selftest | --census | --holdout
```
Optional: `--ref`, `--canonical-position`, `--criterion {nearest_atom,centroid}`, `--cutoff`,
`--pdb-dir`. Python standard library only, so `python -P` works (`-P` keeps the script's and the
current directory off the import path; `-I` is not used because it also disables the user
site-packages this machine keeps numpy in).

**As a harness tool.** `sidechain_environment_adapter.py` exposes `TOOL_SPEC` (`name`,
`description`, `inputSchema` — the Model Context Protocol `tools/list` entry shape that
`harness/run_agent.py` wires the agent to over `mcp__lab__*`) and `call(arguments) -> dict`. Three
forms: register `TOOL_SPEC`+`call` with any MCP server; run it as a subprocess
(`python -P sidechain_environment_adapter.py '<json>'`, or JSON on stdin); or import `call`.
`python -P ..._adapter.py --spec` prints the schema. Required arguments: `gene`, `position`
(screen numbering), `alt_aa`. It never raises on bad input — it returns `{"ok": false, "error": ...}`.
The agent-facing `description` states the negative result, the predicted label, the interface
silence, the rotamer silence and "non-firing is not tolerance" **in the description itself**, so an
agent that never reads `could_not_evaluate` still cannot misuse the tool; test A10 asserts that.

---

## Applicability, measured

`--census`, over the 19,578 missense rows of `features/residue_features.csv` (rows with
`is_stop_gain` false and neither amino acid `*`):

| quantity | value |
|---|---|
| isoleucine-introduction rows | **3,659** (3,203 of them already beta-branched, so not introductions) |
| buried charge-introduction rows (`alt ∈ {D,E,K,R}`, predicted RSA < 0.25) | **786** |
| **applicability domain** | **4,445 rows, 22.7%, 9 of 28 substitution types** (E>K, G>D, G>E, G>K, G>R, M>I, R>K, T>I, V>I) |
| layer 2 fires | 84 rows / 14 distinct changes / 7 genes (BAX, EEF2, ERBB2, KPNB1, MED12, SLC25A28, TFRC) |
| layer 3 `charge_pair_reversed_into_repulsion` called | 222 rows / 37 distinct changes |
| layer 3 **fires** (pair confidence tier A or B) | **186 rows / 31 distinct changes / 16 genes** |
| valine introduced / proline introduced | **0 / 0** |

Layer 3's 222 → 186 → 31 → 16 reproduces `Q4-saltbridge-SPEC.md` §4.3 and its 16 named genes
exactly, from coordinates, independently of the precomputed table. Layer 2's 84 rows differ from
Q3's 72 **because the element is different**: Q3 gates on the OBSERVED UniProt element, which is
missing for 2,297 of the 3,659 isoleucine rows; layer 2 gates on the element computed from
hydrogen-bond energies, which exists everywhere the model does. Both numbers are reported.
One change appears up to six times (2 editors × 5 cell lines), so rows and distinct changes are
always both given. **These are counts of rows the layers can speak about and fire on. They are not
hit rates: no log fold change was read to produce any of them.**

---

## Score: there is none, and this is why

`aiscientist/HIERARCHY.md` requires every skill to be developed and scored on **`ffff-val`**, the
validation box.

> **CORRECTED 2026-12-02.** The paragraph that stood here said `sandboxes/` held ffff-proto through
> ffff-proto5 and no `ffff-val`, and concluded that no number for this skill could be trusted. That
> was true when written and is now false. **`ffff-val` exists**: it is built by
> `harness/build_val_box.py` on EEF2, NF1 and FBXO42 - chosen so their measurable fatal rates
> disagree (24.4, 17.3 and 11.6 per cent), so a hard-coded threshold cannot win - with disjointness
> from the test box asserted in code on 3 proteins and 108 case ids. As of 2026-12-02 it passes
> `broadbox check` with **0 hard failures**, its reference answer scores **1.000** on
> `mean_missense_mcc` and on each protein's own coefficient, and it is mirrored into `sandboxes/`.
> `sync.sh` now reports any drift between it and the test box on every run (DECISIONS.md D-061,
> D-063, D-092).
>
> So a number for this skill CAN be obtained honestly. What is still true, and is the more useful
> caution, is that this skill has never produced one: it emits no per-change severity, so
> `harness/score_skills_on_val.py` reports it at 0 per cent coverage and it cannot be ranked,
> thresholded or ensembled (D-065, D-074). The blocker was never the validation box.

`--holdout` reports the one leak-free measurement available: the eight panel genes that are **not**
among ffff-proto5's 39 (ELOF1, HPRT1, KRAS, MCL1, PSMA6, RPS20, SNRPD1, SOX10).
**Result: 1,056 missense rows, 186 in the applicability domain, 0 fired.** The zero is explained, not
just stated — the breakdown shows all 24 buried-charge rows in those genes have a **glycine**
reference (no charged side chain exists in the wild type, so there is nothing to measure) and the 18
true branch-introduction rows are all **outside a hydrogen-bonded helix**. The 16 genes layer 3 fires
in and the 7 layer 2 fires in contain none of these eight. **So this subset cannot measure the skill
at all: the zero is a property of which genes the rules reach, not evidence about whether they are
right.** Reporting it as "no signal on held-out genes" would be the error this project corrected on
2026-12-01.

---

## The test, and its real output

`python -P aiscientist/skills/sidechain_environment.py --selftest` — **12 of 12 passed, exit 0**:

```
PASS  1 grid hash == reference pair scan (BAX, 192 residues)  -- donors ref=183 fast=183, bonds ref=1352 fast=1352; compared as sets of (donor, acceptor, energy) because the two enumeration orders break an exact energy tie differently far above the -0.5 cutoff. Does NOT check that either implementation matches the real DSSP program, which is not installed here.
PASS  2 BAX (all-alpha BCL-2 fold) is majority helical by Kabsch-Sander  -- helical fraction 0.729
PASS  3 computed DSSP helix vs OBSERVED UniProt helix, 13379 rows  -- agreement 0.9170; observed-helix 0.2430, computed-helix 0.2955. Does NOT validate either assignment: UniProt's elements are curator-transferred from experimental structures and cover only part of each protein, the computed codes come from a PREDICTED model, and disagreement can be either one being wrong or real helix fraying at the ends.
PASS  4 model residue == ref_aa on all 786 rows of the buried-charge class  -- mismatches: []
PASS  5 glycine reference abstains with not_measurable_no_side_chain (40 of 378 sampled)  -- []
PASS  6 charge_pair_reversed_into_repulsion reachable only as E>K  -- {'E>K': 222}
PASS  7 valine introduced 0 times and proline 0 times (measure: alt_aa over missense rows)  -- valine 0, proline 0
PASS  8 no outcome column read outside holdout() (22 defs scanned)  -- []. Does NOT prove the skill is label-free: it checks column names, not that a constant was chosen without looking at an outcome.
PASS  9 BAX M20I returns a complete layer-2 record  -- fires=True penalty=0.27 disagreement=True
PASS  10 RNH1 E231K is charge_pair_reversed_into_repulsion with a named partner  -- partners=[('LYS', 205, 2.682)] tier=A
PASS  11 M>I and A>I flag scale_disagreement and state no direction  -- M>I 0.27/-0.17, A>I 0.54/-0.22
PASS  12 every answer labels the structure predicted and names both silences

12 of 12 tests passed.
```

`python -P aiscientist/skills/sidechain_environment_adapter.py --selftest` — **13 of 13 passed**
(A1 named partner, A2 JSON-serialisable, A3 both silences present, A4 verdict carried, A5 layer 1
bonds reported, A6 out-of-domain said so, A7 BRCA2 names the coverage gap, A8 four malformed
requests return `ok:false`, A9 MCP shape, A10 the description itself carries the warnings).

**What these checks do NOT cover.** Test 1 proves the fast search agrees with the reference
implementation in this repository; **neither is checked against the real DSSP program, which is not
installed here**, so a shared transcription error in both would pass. Test 3 is an agreement rate
between a computed assignment on a predicted model and a curator-transferred observed annotation
that covers only part of each protein — 91.70% over 13,379 rows with observed-helix 24.30% and
computed-helix 29.55%; it does not validate either one, and disagreement can be either being wrong
or real helix fraying at the element ends. Test 4's 786/786 proves the numbering frame, nothing
about whether the predicted coordinates are correct. Test 6 proves the firing call is reachable only
as glutamate→lysine **in this library**, which is a fact about the base editors, not about chemistry.
Nothing here tests accuracy against any outcome, because no outcome was read.

### Two worked answers

`RNH1 E231K` — predicted RSA 0.1718, glutamate's OE1/OE2 anchor, partner **LYS205 at 2.682 Å**
nearest-atom and 2.819 Å centroid, partner pLDDT 98.88, pair pLDDT minimum 98.88, pair predicted
aligned error 1 Å → **tier A, fires**, 140 heavy atoms within 10 Å. Reproduces `Q4-saltbridge-SPEC.md`
§4.1's worked example from coordinates.

`BAX M20I` — DSSP code **H**, element 16-37, length 22, 4 residues from the nearer end; donates to
SER16 at **−2.441 kcal/mol**, accepts from ALA24 at **−2.454 kcal/mol**, backbone
hydrogen-bond-satisfied, backbone pLDDT 96.06. Layer 2 fires, and the answer immediately states that
the two experimental helix scales disagree in sign for methionine→isoleucine (O'Neil & DeGrado
**+0.27**, Koehl & Levitt **−0.17** kcal/mol), so **no direction is stated**, and that the mechanism
is "beta-branch introduction OR methionine-specific loss (indistinguishable in this panel)" because
456 of the 468 branch-introducing rows are methionine→isoleucine.
