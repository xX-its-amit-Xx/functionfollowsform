# Q4 — Buried charge and the partner: is there a salt bridge there, and what did we just do to it?

Track 1 (data-agnostic first principles), queen deliverable. Written 2026-12-02.
Companion files: `Q4-partner_table.csv` (the data), `Q4-partner_table.md` (column provenance),
`Q4-saltbridge-SPEC.md` (what the worker implements), `Q4-salt_bridge_sweep.json`,
`Q4-pae_pairs.json`, `Q4-pair_confidence_tiers.json`, `Q4-confounds.json`,
`Q4-model_identity_check.json`. Scripts in `scripts/Q4-*.py`.

**No log fold change (LFC — how much a guide's barcode was depleted in the screen) is read anywhere
in this work.** Every count below is a count of rows the rule *could fire on*, never of rows it got
right. The rule is specified from chemistry; it is scored later, on the validation box, by someone
else. This is deliberate: the moment a cut-off is chosen because it improves a score, the rule stops
being first-principles and becomes a fit.

---

## 1. The physics, down to the atoms

A **glutamate** side chain ends in a **carboxylate**: a carbon bonded to two oxygens sharing one
extra electron, so the group carries a net charge of −1 at the pH inside a cell (about 7.2). A
**lysine** side chain ends in an **ammonium** group: a nitrogen carrying three hydrogens and a net
charge of +1. An **arginine** ends in a **guanidinium** group: a carbon bonded to three nitrogens,
the positive charge spread over all of them, which is why arginine can grip a carboxylate with two
hydrogen bonds at once ("bidentate") where lysine can only manage one.

Two opposite charges a short distance apart attract. The energy of that attraction goes as
`q1*q2 / (4*pi*epsilon*r)` — inversely with distance `r`, and inversely with the **dielectric
constant** `epsilon`, which measures how well the surrounding medium cancels out the field. Liquid
water has a dielectric constant near 80, because water molecules are themselves lopsided in charge
and rotate to point their partial charges at any nearby ion, cancelling most of its field. The oily
interior of a folded protein has an effective dielectric constant more like 4 to 10. So **the same
pair of charges interacts roughly ten times more strongly when buried than when sitting on the wet
surface**, and this single fact is the whole reason this question is restricted to buried positions.

Now the substitution. A cytosine base editor can turn a glutamate codon (GAA or GAG) into a lysine
codon (AAA or AAG) by changing one G to an A on the opposite strand. At the protein level that takes
a −1 group and makes it a +1 group at the same position — a **charge reversal**, the only one our
library can make in either direction (DECISIONS.md D-015, D-015 addendum: 1 of the 8 possible flips).

- If that glutamate's carboxylate was sitting 2.7 Å from a lysine's ammonium nitrogen, the two were
  **attracting**, and that attraction was part of what held the fold together. After the edit there
  are **two +1 groups** at that distance, **repelling**, in a pocket with no water to screen them.
  The protein must pay that repulsion, or distort, or not fold.
- If that glutamate had no charged partner nearby, the edit swaps one buried charge for another. Both
  cost roughly the same **desolvation penalty** — the energy price of stripping the water shell off a
  charged group and pushing it into the oily core. Roughly one penalty in, roughly one penalty out.

**The baseline cannot tell these apart.** It has `charge_delta`, `charge_flip` and relative solvent
accessibility (RSA — the fraction of a residue's surface still reachable by water, so a small number
means buried), so every buried E→K looks identical to it. Physically they are not. That is the gap
this deliverable closes.

---

## 2. What the data actually says

The class, reproduced exactly from `features/residue_features.csv` (computed by me, script
`scripts/Q4-partner_table.py`, asserted in code): **786 of 19,578 missense rows (4.0%)** introduce a
charged residue (aspartate, glutamate, lysine or arginine) at a position with predicted RSA < 0.25,
across **131 distinct amino-acid changes and 32 genes**. A "row" is one gene × position × change ×
editor × cell line, so the same change appears up to six times. **The honest unit of independent
evidence is the distinct change, not the row.** Both are given everywhere below.

### 2.1 Half the class cannot be measured at all, and that is the first finding

| substitution | rows | distinct changes | reference residue has its own charged side chain? |
|---|---|---|---|
| E→K | 336 | 56 | **yes** — carboxylate present in the model |
| R→K | 72 | 12 | **yes** — guanidinium present |
| G→K | 168 | 28 | no |
| G→R | 150 | 25 | no |
| G→E | 48 | 8 | no |
| G→D | 12 | 2 | no |
| **glycine subtotal** | **378 (48.1%)** | **63** | **no side chain exists to measure from** |

Glycine's side chain is a single hydrogen atom. The predicted model contains no CB (beta carbon) for
a glycine, let alone the tip of the lysine that the editor would put there. **So for 378 of the 786
rows — 48% of the class — the question "is there a salt bridge there?" has no answer from the
wild-type structure**, because the group that would make the bridge does not exist yet. Measuring
from the alpha carbon instead (which the table does, flagged `anchor_atom = CA`) answers a different
question: what charges are in the *neighbourhood*. A lysine's terminal nitrogen sits about 6.4 Å from
its own alpha carbon along an extended side chain, and which direction it points depends on four
rotatable bonds. Those rows are reported with the anchor named and the call set to
`not_measurable_no_side_chain`. **A worker must not treat them as salt-bridge calls.**

This halves the applicability of the class before any structural confidence is considered. The
headline "786 rows" is real; the headline "786 rows with a measurable partner" would not be.

### 2.2 The measurable part splits, and sharply

Over the **336 buried E→K rows (56 distinct changes, 23 genes)**, using a 4.0 Å cut-off between the
nearest heavy atoms of the two charged groups:

| call | rows | % of E→K | distinct changes | genes |
|---|---|---|---|---|
| **charge pair reversed into repulsion** | **222** | **66.1%** | **37** | **16** |
| no partner found | 114 | 33.9% | 19 | 13 |

So two thirds of buried E→K substitutions destroy a named, predicted charge pair and replace it with
a like-charge pair. One third do not. **The baseline scores all 336 identically. Physics says 222 of
them are a different event from the other 114.**

The partner is arginine in 144 cases and lysine in 126 (counting partners, not rows; a row can have
two). **48 of the 222 rows have two positive partners within 4.0 Å** — a networked bridge, where the
edit creates two repulsions rather than one. That gives a natural severity gradient and is in the
table as `n_same_as_alt_atom_4A`.

For **R→K (72 rows, 12 changes)**, 48 rows have an opposite-charge partner and 24 do not — but
arginine and lysine are *both* +1, so the attraction survives the edit. What changes is geometry:
arginine's flat guanidinium can hold a carboxylate with two hydrogen bonds in a six-atom ring;
lysine's single ammonium nitrogen cannot. That is a real but much weaker defect, and it is neither
"destroyed" nor "reversed". It is called `charge_pair_retained_geometry_altered` rather than being
forced into one of the three named values. **The brief asked for a three-valued call; the data needs
five, and saying so is more useful than rounding.** The five, with counts over all 786 rows:

| call | rows |
|---|---|
| `not_measurable_no_side_chain` (glycine reference) | 378 |
| `charge_pair_reversed_into_repulsion` | 222 |
| `no_partner_found` | 138 |
| `charge_pair_retained_geometry_altered` (R→K) | 48 |
| `charge_pair_destroyed` (reference charge neutralised) | **0** |

**The zero is a property of the library, not of chemistry.** `charge_pair_destroyed` requires the
introduced residue to be uncharged, and this class is defined as *introducing* a charge, so the
branch cannot fire here by construction. Charge *loss* does exist in the wider data — 3,737 rows,
13.8%, e.g. D→N and E→Q (D-015) — and that is where this branch belongs. It is kept in the schema
because the same code must serve that class, and removed from the applicability claim for this one.

---

## 3. The 4 Å cut-off: whose 4 Å?

### 3.1 The primary record, and what I could not read

The criterion traces to **Barlow, D.J. & Thornton, J.M. (1983) "Ion-pairs in proteins", Journal of
Molecular Biology 168(4):867–885**, [DOI](https://doi.org/10.1016/s0022-2836(83)80079-5), PubMed
6887253. **Read: ABSTRACT.** Found via PubMed. The abstract states the criterion in its own words:

> "A 'working definition' for an ion-pair has been derived based upon analysis of the distance
> distributions for like- and oppositely charged groups in 38 proteins. Ion-pairs defined according
> to this criterion (less than or equal to 4 A between charged groups) ..."

Two further figures from that same abstract bear directly on this deliverable: **"on average
one-third of the charged residues in a protein are involved in ion-pairs"**, and **"Only 17% of
ion-pairs are buried"**. A buried ion pair is therefore the uncommon case, which is part of why it
should be load-bearing when it exists.

**The full text is paywalled.** Attempted 2026-12-02 via `doi.org`, which redirects to
`linkinghub.elsevier.com`; the page served no article text. **Tagged NOT-OPENED for the full text;
ABSTRACT for the quotation above.** I did not look for another copy of a paywalled paper.

### 3.2 Which atoms — and this is not a detail, it moves a fifth of the class

The abstract says "between charged groups", which reads as group centroids. But
**Donald, J.E., Kulp, D.W. & DeGrado, W.F. (2011) "Salt bridges: geometrically specific, designable
interactions", Proteins 79(3):898–915**, [DOI](https://doi.org/10.1002/prot.22927), PMC3069487,
**read FULL** (PubMed Central full text, Introduction/Results), says otherwise, verbatim:

> "Barlow and Thornton used a cutoff of 4 Å between N-O atom pairs as a definition of salt bridge
> formation[1], and later work from that group used a similar distance-based definition using van der
> Walls radii[2],[3]. Kumar and Nussinov have also used a more restrictive cutoff of 4 Å between
> functional group centroids[4],[5]. ... As we are interested in the distribution of all salt bridges
> within folded proteins, we preferred the definition of Barlow and Thornton. In addition, the
> centroid distance restriction removes almost all "backside" Arg salt bridges, one of the major
> types of Arg bas[ed salt bridges]"

So there are **two different 4 Å criteria in circulation**, and Donald et al.'s characterisation of
Barlow & Thornton (nearest nitrogen–oxygen atom pair) disagrees with the wording of Barlow &
Thornton's own abstract (between charged groups). **I cannot resolve that from the primary record,
because the primary full text is behind a paywall.** The characterisation of Barlow & Thornton's
atoms is therefore **SECONDHAND via Donald et al. 2011 (FULL)**, not established from the origin
paper, and this document does not claim otherwise.

**This is not an academic quibble. Measured on our own rows:**

| 4.0 Å criterion | E→K rows with an opposite-charge partner |
|---|---|
| nearest heavy-atom pair (Barlow & Thornton as characterised by Donald et al., FULL) | **222** of 336 |
| functional-group centroid (Kumar & Nussinov as characterised by Donald et al., FULL) | **174** of 336 |
| rows where the two criteria **disagree** | **48** (14.3% of all E→K rows; 21.6% of the 222) |

Picking the "standard 4 Å salt-bridge criterion" without saying which one silently moves the class by
a fifth. Both are in `Q4-partner_table.csv` as `n_charged_partners_atom_*` and
`n_charged_partners_centroid_*`, and the worker must name which it used. Donald et al. give the
mechanistic reason the centroid version is stricter: arginine's "backside" binding mode puts one
carboxylate oxygen close to one guanidinium nitrogen while the two group centres stay far apart, so a
centroid rule throws those away. Our own 48 disagreeing rows are mostly that geometry — visible in
the table as rows with small `dmin` and large `dcen`, e.g. PELP1 E425 (dmin 2.71 Å, dcen 4.66 Å) and
KPNB1 E185's second partner R182 (dmin 3.56 Å, dcen 5.30 Å).

### 3.3 The sweep

Rows with at least one opposite-charge partner, over the **408 measurable rows** (E→K and R→K; the
378 glycine rows are excluded because they have no anchor). Nearest-heavy-atom criterion. "pLDDT
floor" is applied to the **weaker of the two side chains** (see §4), not to the mutated residue
alone. Row counts; `Q4-salt_bridge_sweep.json` carries distinct-change and gene counts at every cell.

| cut-off (Å) | no floor | pair pLDDT ≥ 70 | pair pLDDT ≥ 90 | of which E→K reversed, ≥70 |
|---|---|---|---|---|
| 3.0 | 228 | 210 | 96 | 174 |
| 3.2 | 246 | 228 | 108 | 186 |
| 3.5 | 258 | 240 | 120 | 198 |
| **4.0** | **270** | **252** | **126** | **204** |
| 4.5 | 294 | 276 | 144 | 216 |
| 5.0 | 318 | 300 | 162 | 234 |
| 6.0 | 342 | 324 | 186 | 258 |

**Read this as a ramp, not a cliff.** From 3.0 Å to 6.0 Å the count rises smoothly from 228 to 342 —
a 50% spread with no natural break anywhere. There is no distance at which the number of fired rows
jumps, which means **the 4 Å figure is a convention calibrated on a 1983 survey of 38 crystal
structures, not a threshold the physics puts there.** Moving it one step either way (3.5 or 4.5 Å)
changes the fired-row count by about 5% in each direction. That is the honest sensitivity, and it is
the reason the rule should carry the distance as a column rather than bake it into a boolean.

The pLDDT floor is the bigger lever: at 4.0 Å, a floor of 70 costs 18 rows (7%), a floor of 90 costs
144 rows (53%).

---

## 4. REQUIRED LIMIT STATEMENT: pLDDT is a backbone number, and a rotamer is the least reliable part of a predicted model

This section is mandatory in this deliverable and is the part most likely to be skipped by a reader
in a hurry, so it is stated with the primary record attached.

**What pLDDT is.** pLDDT means *predicted local-distance difference test*. From
**Jumper, J. et al. (2021) "Highly accurate protein structure prediction with AlphaFold", Nature
596:583–589**, [DOI](https://doi.org/10.1038/s41586-021-03819-2), PMC8371605, **read FULL**
(PubMed Central full text), Main text, verbatim:

> "we show that our confidence measure, the predicted local-distance difference test (pLDDT),
> reliably predicts the Cα local-distance difference test (lDDT-Cα) accuracy of the corresponding
> prediction (Fig. 2c)"

and from the same paper's Methods, section "Metrics", verbatim:

> "The distances are either computed between all heavy atoms (lDDT) or only the Cα atoms to measure
> the backbone accuracy (lDDT-Cα). As lDDT-Cα only focuses on the Cα atoms, it does not include the
> penalty for structural violations and clashes."

and from Methods, "Training regimen", verbatim:

> "the output single representations of the structure module are used to predict binned per-residue
> lDDT-Cα values"

**Therefore: pLDDT is the model's confidence in the position of the alpha carbon — the backbone —
and nothing else.** It is the predicted value of a metric that is defined, by the same paper, on Cα
atoms only. A salt bridge is a statement about the position of a carboxylate oxygen and an ammonium
nitrogen, which are three and four bonds away from that alpha carbon respectively, free to rotate
about every one of those bonds. **A high pLDDT at a glutamate says the backbone is placed well. It
does not say the carboxylate is pointing the right way.**

The same paper is explicit that side-chain accuracy is a *separate, lower* quantity, and that the two
heads of the network are separate. Verbatim, Main text:

> "AlphaFold is able to produce highly accurate side chains (Fig. 1c) when the backbone is highly
> accurate"

— a conditional, not an identity — and, from the architecture description:

> "Predictions of side-chain χ angles as well as the final, per-residue accuracy of the structure
> (pLDDT) are computed with small per-residue networks on the final activations at the end of the
> network."

Two separate per-residue heads. **pLDDT does not score the chi-angle prediction.** The paper's own
Fig. 2b legend defines the side-chain measure separately — "A rotamer is classified as correct if the
predicted torsion angle is within 40°" — and the headline CASP14 numbers show the gap directly:
backbone accuracy 0.96 Å root-mean-square deviation at 95% coverage, all-atom accuracy 1.5 Å. **All-
atom error is about 1.6× backbone error on the same targets.** A chi-angle correct only to within 40°
can swing a carboxylate oxygen by more than 1 Å at the end of a glutamate side chain, which is a
quarter of the whole 4 Å budget.

**So every salt-bridge call in `Q4-partner_table.csv` rests on two predicted rotamers, and pLDDT
scores neither of them.** Any claim phrased as "high-confidence salt bridge, pLDDT 95" is overstating
what was measured, and this document does not make it.

### 4.1 Two things done about it rather than noted and ignored

**(a) The pair's minimum, not the site's own number.** A salt bridge needs both side chains. The
table carries `min_plddt_site_and_partners_4A`, the lower of the mutated residue's pLDDT and its
partners'. This is not cosmetic: at a 4.0 Å cut-off and a floor of 90, **162 rows pass on the mutated
residue's own pLDDT but only 126 pass on the pair minimum. 36 rows — 22% — would have been counted
confident on a number that describes only one of the two residues the claim is about.**

**(b) Predicted aligned error, which IS a pair quantity, and which we do hold.** The brief asked me
to say so if AlphaFold's predicted aligned error (PAE) or per-atom confidence were unavailable in the
models we hold. The honest answer is in two parts:

- **Per-atom confidence does not exist for these models.** AlphaFold 2, which produced every model in
  the AlphaFold Protein Structure Database, emits one confidence number per residue (pLDDT) and one
  per residue pair (PAE). There is no per-atom and no per-side-chain confidence to look up. Claims
  about side-chain reliability here are therefore **inference from the paper's measured backbone/all-
  atom gap, tagged as such**, not a number read off the model.
- **PAE is not in the `.pdb` files we hold — but it is a separate file in the same database, and I
  fetched it.** PAE(i,j) is the expected error in residue j's position when the prediction and the
  true structure are aligned on residue i. That is precisely the uncertainty in the *relative*
  position of two residues, which is what a salt bridge is. I downloaded
  `AF-<acc>-F1-predicted_aligned_error_v6.json` for each of the **21 models** that has a 4 Å pair,
  extracted the **63 distinct residue pairs**, and deleted the large files again
  (`scripts/Q4-pae_pairs.py`, result in `Q4-pae_pairs.json`, read FULL for the matrices parsed).

Measured over those 63 pairs: median PAE 2 Å, minimum 1 Å, maximum 31 Å; **34 pairs at ≤ 2 Å, 55 at
≤ 4 Å, 5 above 8 Å.** The database rounds PAE to whole angstroms, so 1 Å is the resolution floor and
no claim finer than that is possible.

The five worst pairs — where a pLDDT-only reading would have been actively misleading:

| gene | change | nearest partner | min pair pLDDT | PAE (Å) |
|---|---|---|---|---|
| ERBB2 | G704K | D871, dmin 3.99 Å | 38.6 | **22** |
| PEX6 | E221K | R295, dmin 2.64 Å | 70.7 | **12** |
| MED12 | E1652K | K1664, dmin 2.61 Å | 56.3 | **9** |
| PEX10 | E116K | R146, dmin 2.83 Å | 71.3 | **9** |

PEX10 E116K and PEX6 E221K are the instructive ones: **both clear the usual pLDDT ≥ 70 floor, and
both have a predicted aligned error of 9 and 12 Å for the very pair the claim is about.** A 2.8 Å
contact asserted between two residues whose relative position is uncertain to 9 Å is not evidence of
a salt bridge. Neither row would have been caught by any pLDDT threshold.

### 4.2 The confidence tiers the table carries

| tier | condition | all 786 rows | of the 222 reversed-into-repulsion | distinct changes (reversed) |
|---|---|---|---|---|
| **A** | pair pLDDT ≥ 90 **and** PAE ≤ 2 Å | 132 | **108** | 18 |
| **B** | pair pLDDT ≥ 70 **and** PAE ≤ 4 Å | 138 | **78** | 13 |
| C | pair pLDDT ≥ 70 **and** PAE ≤ 8 Å | 6 | 6 | 1 |
| untrusted | anything else | 36 | 30 | 5 |
| no 4 Å pair to judge | — | 474 | 0 | — |

**The defensible core of this deliverable is tiers A and B of the reversed-into-repulsion call: 186
rows, 31 distinct changes, 16 genes.** Not 786, and not 222. Those 16 genes are CUL3, EEF2, ERBB2,
FBXO42, HNRNPU, HRAS, KPNB1, MED12, NF2, PELP1, PEX10, PEX6, PIK3CA, POLR1C, RNH1, SF3B1.

Worked example, tier A, the kind of row this whole exercise is for: **RNH1 E231K**. Predicted RSA
0.172 (buried). The glutamate's carboxylate oxygen sits **2.68 Å** from the terminal nitrogen of
lysine 205 — hydrogen-bond distance, a textbook salt bridge. Pair pLDDT 98.9, PAE 1 Å. Turning
residue 231 into a lysine puts two ammonium groups 2.7 Å apart, buried, with no water to screen them.
The baseline sees "charge flip, buried". This table says which group it is fighting, by name and
distance, with the confidence of the pair stated.

---

## 5. Burial as a continuum, not a threshold

The brief asked for burial depth — how many water molecules would have to be displaced — so that
"buried" stops being an RSA threshold. The table carries, for every row, the count of protein heavy
atoms within **6, 8 and 10 Å** of the anchor group, plus a water-equivalent conversion.

**Why an atom count is the right primitive.** RSA asks a surface question: can a water-sized probe
rolled over the outside of the protein touch this residue? It saturates. A residue 3 Å under the
surface and a residue 12 Å under the surface both score RSA ≈ 0, yet the second one is in a far
lower-dielectric environment and its charge is far less screened. Counting the protein atoms in a
sphere around the group asks the volumetric question instead: how much of the space that water could
have occupied is already full of protein. It does not saturate.

Measured over the 336 E→K rows, the correlation between RSA and the 10 Å heavy-atom count is
**r = −0.651** (Pearson, computed by me). Negative as expected, and `r² = 0.42` — so **depth and RSA
share less than half their variance, and depth carries real information RSA does not.** It is not a
relabelling of the column the baseline already has. Quartiles (rows):

| group | heavy atoms within 10 Å (q1 / median / q3) | water-equivalents displaced (q1 / median / q3) |
|---|---|---|
| all 786 | 131 / 152 / 176 | 75 / 87 / 101 |
| E→K reversed | 121 / 134 / 168 | 69 / 77 / 96 |
| E→K no partner | 131 / 143 / 166 | 75 / 82 / 95 |

**The water conversion is DERIVED and labelled so in the column name**
(`waters_displaced_est_10A_derived`). Its two constants:

- **Water molecular volume in bulk, 29.915 Å³.** Exact arithmetic from molar mass and density:
  18.015 g/mol ÷ 6.02214076×10²³ /mol = 2.9915×10⁻²³ g; at 1.000 g/cm³ that is 2.9915×10⁻²³ cm³ =
  29.915 Å³. No source needed beyond the two inputs; **computed, not cited**.
- **Mean volume per protein heavy atom, 17.1 Å³.** Derived from a protein partial specific volume of
  0.73 cm³/g, a mean residue mass of 110 Da and a mean 7.8 heavy atoms per residue. **The 0.73 figure
  is a textbook value entered from memory and is UNVERIFIED against any paper in this session** — the
  same provenance warning `features/SOURCES.md` already carries for the Zamyatnin volumes and the
  Kyte–Doolittle hydropathy scale.

So the water number is a readability conversion with one unverified constant in it, and it scales the
atom count by a single factor (0.572). **Any ranking or threshold must use the raw atom count, which
needs no constants at all. The water column is for explaining a row to a human, not for deciding
one.** If the 0.73 is wrong by 10%, every water number moves by 10% and every ranking is unchanged.

Note what this measure does **not** do: it counts atoms, so it does not distinguish a sphere packed
with hydrophobic leucines from one packed with polar serines, and the dielectric environment depends
on that composition. It is a geometry measure, not an electrostatics calculation.

---

## 6. Before anyone trusts the split: what ELSE differs between the groups

This project has retracted nine confident conclusions, every one a selection or composition artefact,
and every one downstream of protein length, which correlates +0.844 with the per-gene criteria that
failed (D-038, D-040, D-036). So the two groups the rule separates were compared on everything except
the outcome. Full output in `Q4-confounds.json`; the comparison is **restricted to E→K**, which holds
the project's first confounder — substitution type — exactly constant.

| | reversed into repulsion | no partner found | verdict |
|---|---|---|---|
| rows / distinct changes / genes | 222 / 37 / 16 | 114 / 19 / 13 | — |
| editor (be3 : be4) | 185 : 37 = 5.0 | 95 : 19 = 5.0 | **identical** |
| cell line proportions | A375 74, others 37 each | A375 38, others 19 each | **identical ratios** |
| guides per row (mean) | 1.19 | 1.16 | no difference |
| protein length (median / mean) | 980 / 961 | 858 / **1037** | small, and the *opposite* direction |
| RSA (median) | 0.159 | 0.144 | no meaningful difference |
| pLDDT at the site (mean) | **90.4** | **93.4** | reversed group is *less* confident |
| depth, heavy atoms within 10 Å (median) | 134 | 143 | reversed group is slightly *less* deep |
| hydrogen-bond partners within 3.5 Å (mean) | 2.03 | 1.74 | as expected if a partner is there |
| at an annotated biological interface | 18 / 222 = **8.1%** | 24 / 114 = **21.1%** | **see below** |

**What this clears.** Editor and cell line are proportionally identical in the two groups, because the
call is a property of the change and the structure, not of the assay — so the split is replicated
across all five cell lines rather than driven by one. The protein-length difference is small and runs
*against* the direction that would inflate a lethality claim (the no-partner group is the longer one
on average), so this is not D-038 again. RSA is near-identical, so the split is not secretly a burial
split. And pLDDT and depth both run *against* the flattering direction — the partner-found group is
slightly less confidently predicted and slightly less deeply buried — so the rule is not quietly
selecting the regions where AlphaFold is most comfortable.

**What this does NOT clear, and it changes the interpretation of one whole group.** The no-partner
group is **two and a half times more likely to sit at an annotated protein–protein interface** (21.1%
vs 8.1% of rows). Every model here is a **monomer**: one chain, alone. If a buried glutamate's
arginine partner is on the *other* protein in a complex, our model cannot contain it, and the row is
called `no_partner_found` when the truth is "partner not in the file". **So `no_partner_found`
conflates two different situations, and at least 24 of the 114 rows are the second one.** The
AlphaFold paper names this failure mode itself (Main text, FULL): *"AlphaFold is much weaker for
proteins that have few intra-chain or homotypic contacts compared to the number of heterotypic
contacts"*. The table therefore carries the interface flag alongside the call, and the worker must
report `no_partner_found` split by it. One metric's zero is not an absence.

**What is still not controlled.** The split is partly *between* genes, which is the trap:

- 6 genes have **both** calls (EEF2, ERBB2, KPNB1, MED12, NF2, RNH1) — within-gene contrast, clean.
- 10 genes have **only** reversed (CUL3, FBXO42, HNRNPU, HRAS, PELP1, PEX10, PEX6, PIK3CA, POLR1C, SF3B1).
- 7 genes have **only** no-partner (BCL2L1, BRCA1, FAS, NF1, NUDT5, SLC25A28, TFRC).

So a pooled comparison of the two groups is also a comparison of 16 genes against 13, and genes
differ in essentiality in these cell lines for reasons that have nothing to do with salt bridges.
**Any scoring of this rule must be stratified by gene, or restricted to the 6 genes carrying both
calls, and must report both.** That is a requirement on the worker, written into the spec.

---

## 7. What a check passing here does NOT cover

The residue-identity check passed completely: for all **786 rows across 32 genes**, the residue in the
predicted model at the mapped canonical position is the residue the screen says is there — **786 of
786, zero mismatches, zero residues absent from the model** (`Q4-model_identity_check.json`,
re-verified by me directly from the PDB files, independently of the features stream's own
`structure_residue_matches_ref_aa` column).

That is a strong check on **numbering**, and it matters here because four of our genes are not
UniProt canonical — BRCA1 is P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396 (D-300) —
while the AlphaFold models are built on the canonical accession. Indexing a model by the screen's own
position for those four would silently shift every residue number. The table uses
`canonical_position` and the check confirms it landed right.

**What it does not cover:**
- It says nothing about whether any **side-chain conformation** is right. It compares residue
  identities, not coordinates. §4 is the limit that matters, and this check does not touch it.
- It does not cover the 378 glycine rows' missing side chains, which are not a numbering problem.
- BRCA2 has **no AlphaFold model at all** (3,418 residues, over the database's length limit), so it
  contributes 0 rows to this class and cannot be checked. Its absence is not evidence about BRCA2.
- NF1's model is `AF-P21359-5-F1`, a 593-residue model of a *different isoform*; the features stream
  withholds structural values where the model's residue disagrees, so NF1 has structural coverage
  over roughly its first 593 residues only. NF1 appears in this class only through rows inside that
  window.
- It does not check that the *model* is right, only that it is the right sequence. Every structural
  number in this deliverable is **PREDICTED**.

---

## 8. The rule, stated for implementation

Full specification in `Q4-saltbridge-SPEC.md`. In one paragraph: for a substitution that introduces a
charge at a position with predicted RSA < 0.25, look up the reference residue's own charged functional
group in the predicted monomer model; if it has no such group (glycine), return
`not_measurable_no_side_chain` and stop. Otherwise find every oppositely charged functional group
whose nearest heavy atom is within 4.0 Å, record each partner by residue name, number and distance
(both nearest-atom and centroid), and call the row `charge_pair_reversed_into_repulsion` when the
introduced charge has the same sign as that partner, `charge_pair_retained_geometry_altered` when it
has the same sign as the reference, and `no_partner_found` when there is none. Attach the pair's
minimum pLDDT and its predicted aligned error, assign a confidence tier, and emit the burial depth as
a heavy-atom count. **Fire the rule only on tiers A and B; abstain on C, untrusted, and every
not-measurable row.** Report the fired count, the abstained count, and the interface-flag split of
`no_partner_found`, always as distinct changes as well as rows.

Expected applicability, stated honestly up front: **186 rows, 31 distinct changes, 16 genes — 0.95%
of the 19,578 missense rows.** That is one twentieth of the headline 4.0%, and it is the number to
judge this rule by.
