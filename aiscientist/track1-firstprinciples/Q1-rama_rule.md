# Q1 — The Ramachandran term: what this backbone can physically do, and what breaks when we take away the only residue that can do it

Queen of Track 1 (data-agnostic first principles), 2026-12-02.
Deliverables in this directory: `Q1-rama_table.csv`, `Q1-rama_rows.csv`, this file,
`Q1-inputs.md` (chain of custody), `Q1-SPEC.md` (what a worker implements),
`Q1-rama_sweeps.json`, `Q1-diagnostics.json`, and three scripts
(`Q1-fetch_contours.py`, `Q1-rama_contours.py`, `Q1-build_rama.py`, `Q1-diagnostics.py`).

**Nothing here was tuned, scored or compared against `ffff-proto5`. Its `private/` was not
opened. No perturbation data of any kind enters any number below: every count is a count of
rows, and no row's log fold change was looked at.**

---

## Words, plain first, because a document is read alone

- **Amino acid**: one link in a protein chain. Twenty kinds. Each has an identical *backbone*
  (nitrogen – central carbon – carbonyl carbon, repeated) and a different *side chain* hanging
  off the central carbon.
- **Phi (φ) and psi (ψ)**: the two rotations the backbone can make at each link. Phi is the twist
  about the bond from the backbone nitrogen to the central carbon; psi is the twist about the bond
  from that central carbon to the carbonyl carbon. Measured in degrees, −180 to +180. Together they
  say what shape the chain takes at that one residue.
- **Ramachandran plot**: the map of phi against psi, showing which combinations are physically
  possible. Most of the map is forbidden, because at most phi/psi pairs two atoms of the backbone
  would have to occupy the same space.
- **Beta carbon (Cβ)**: the first carbon of the side chain. Every amino acid has one **except
  glycine**, whose entire side chain is a single hydrogen atom. That missing carbon is the whole
  story of this document: it is the atom that collides, and glycine does not have it.
- **Favoured / allowed / outlier**: the three-way verdict a structure-validation program gives a
  residue's phi/psi. Favoured means this shape is common in real, well-measured proteins; allowed
  means rare but real; outlier means essentially never seen, i.e. the chain would have to be
  strained.
- **Relative solvent accessibility (RSA)**: the fraction of a residue's surface still touching water
  once the protein has folded. Below 0.25 this project calls the residue *buried*.
- **pLDDT**: AlphaFold's own confidence in its **predicted** structure, per residue, 0 to 100.
- **Base editor / cytosine base editor (CBE)**: a DNA-targeting protein fused to an enzyme that
  strips the amine group off carbon 4 of a cytosine base, turning it into uracil, which the cell's
  replication machinery reads as thymine. So a CBE makes C-to-T changes and only those.
- **Log fold change (LFC)**: how much a cell population carrying one change grew or shrank over the
  screen. It is the readout we are ultimately predicting, and it is **not used anywhere in this
  document**.
- **Matthews correlation coefficient (MCC)**: a score for a yes/no prediction that uses all four
  cells of the confusion matrix, so it sits near zero for any constant answer. This project's
  physics baseline reaches mean missense MCC **+0.091** against a measured pooled ceiling of
  **+0.441** (DECISIONS D-030, D-023).

---

## The answer in one line

The glycine-only region of the Ramachandran map is **not** the left-handed-alpha basin the
positive-phi proxy was built to catch — fifteen of our sixteen installable amino acids are
*favoured* there — it is the high-phi extended region at **phi +60 to +120 with psi beyond ±150 or
near 0**, and **156 of 19,578 missense rows (26 distinct changes, 16 genes)** sit in it at
pLDDT ≥ 70 with a replacement the contours call an outright outlier.

## The answer in a paragraph

I took the Richardson laboratory's Top8000 density-derived Ramachandran contours — the six primary
tables that MolProbity, Phenix and the worldwide Protein Data Bank use for backbone validation — and
asked them, at every one of our 17,490 measured positions that carries a predicted phi and psi, two
questions: is this shape favoured for the residue that is there, and is it favoured for the residue
our base editor installs. Three things came out, and two of them contradict the plan I was given.
First, **the positive-phi cut-off is not a constant at all**: swept over 0, +20, +30 and +45 degrees
it returns *identical* counts, because AlphaFold places exactly **0 of 2,900** glycine positions in
−30 < phi ≤ +45. The phi distribution is strictly bimodal with an empty band through zero, so there
is nothing in that constant to tune — which is a property worth having, and I would not have known
it without sweeping. Second, **positive phi is a bad proxy for "only glycine can do this"**: at the
left-handed-alpha bin (+61, +41) glycine scores density 0.993 but the general-case plot scores
0.146, which is *favoured*; the only one of our sixteen replacements that is penalised there is
isoleucine, at 0.00205. The genuinely glycine-only conformation is the high-phi extended region, and
only a two-dimensional contour lookup finds it. Third, the contours hand us a **calibration of our
own predicted structures that cost no perturbation data**: scored against an experimental reference
library whose outlier rate is 0.05% by construction, our AlphaFold backbone is a Ramachandran
outlier in **0 of 6,435 rows above pLDDT 90, 6 of 3,396 (0.18%) in 70–90, 173 of 1,567 (11.0%) in
50–70, and 1,674 of 6,092 (27.5%) below 50**. That is an independent, geometry-only confirmation of
D-020's pLDDT ≥ 70 floor, and it is the strongest single result in this unit.

---

## 1. The contours, and which library they are a density estimate over

A Ramachandran contour is not a law of physics; it is a smoothed count of how often real,
well-measured proteins put a residue at each phi/psi. So the library is part of the claim.

| | |
|---|---|
| **data files** | six `rama8000-*.data` tables, `github.com/rlabduke/rotarama_data`, CC BY 4.0, Richardson Lab, Duke University. Read **FULL** (every byte parsed; checksums in `Q1-inputs.md`). |
| **publication** | Williams CJ *et al.* (2018) *Protein Science* 27(1):293–315, [doi:10.1002/pro.3330](https://doi.org/10.1002/pro.3330). Read **PART**, verbatim, from the PubMed Central copy: Methods and the Ramachandran section. |
| **library** | the Top8000. Verbatim: *"all protein chains solved by x-ray crystallography and released by the PDB as of March 25, 2011. To be eligible for inclusion in the dataset, a chain had to have been solved at a resolution better than 2.0Å ... requiring chains to have a MolProbity score ... better than 2.0, and overall geometric quality was enforced by requiring chains to have ≤5% of residues with Cβ deviations, ≤5% of residues with bond angle outliers, and ≤5% of residues with bond length outliers."* |
| **redundancy filter** | verbatim: *"grouped according to PDB homology clusters, separately at 90%, 70%, and 50% sequence-identity levels ... The "standard" Top8000 used for Ramachandran and CaBLAM is filtered at the 70% homology level and contains 7957 protein chains."* The `70%` in every file header is this sequence-identity level, **not** a contour percentile. |
| **residue filter** | verbatim: *"In preparation of Ramachandran and CaBLAM contours, we excluded residues having any mainchain atom with a B-factor > 30."* This is the `B<30` in every file header. |
| **grid** | 180 × 180 bins of 2°, wrapping in both dimensions, from the files' own headers. Bins with zero density are omitted from the files (the general table carries 27,151 of 32,400) and are read as density 0, i.e. outlier. |
| **older four-case set** | Lovell SC *et al.* (2003) *Proteins* 50(3):437–450, [doi:10.1002/prot.10286](https://doi.org/10.1002/prot.10286). Read **ABSTRACT only** — no PubMed Central copy exists and the Wiley copy is paywalled; I did not hunt for another copy. Its abstract gives the Top500 predecessor: *"81,234 non-Gly, non-Pro, and non-prePro residues with B < 30 from 500 high-resolution proteins"*. |

**The brief said four special cases plus Ile/Val. The primary record says six, and the difference
matters.** Lovell 2003 (Top500) defined general, glycine, proline and pre-proline. The Top8000
update split proline into *trans* and *cis* and added Ile/Val, in the paper's own words:
*"The Top8000 dataset allowed us to add unique distributions for the cis-proline and the branched Cβ
(Ile/Val) cases and to update our existing Gly, Pro, prePro, and general cases."* I use the six.

### The thresholds, and where they come from

The favoured/allowed/outlier cut-offs are density values, not percentiles. Read **FULL** from
`cctbx_project/mmtbx/validation/ramalyze.py`, function `evalScore`, lines 382–400:

| category | favoured if density ≥ | allowed if density ≥ | else |
|---|---|---|---|
| general | 0.02 | 0.0005 | outlier |
| glycine | 0.02 | 0.0010 | outlier |
| trans-proline | 0.02 | 0.0010 | outlier |
| cis-proline | 0.02 | 0.0020 | outlier |
| pre-proline | 0.02 | 0.0010 | outlier |
| Ile/Val | 0.02 | 0.0010 | outlier |

Williams 2018 states the intent as a percentile — verbatim: *"The cutoffs for Favored vs Allowed vs
Outlier are unchanged, with 98% of observed reference datapoints in the favored region and 0.5%
(1 in 2000) in the outlier region."* **That sentence is internally inconsistent in the published
text**: 1 in 2000 is 0.05%, not 0.5%. I therefore treat the *implementation* as the operational
definition and quote the paper's percentile only as intent. Below, "0.05% by construction" means
1 in 2000.

### Which of the six plots a residue goes on

Read **FULL** from `ramalyze.py` lines 220–234. The order is a precedence, and the order matters:

1. residue is glycine → **glycine**
2. residue is proline → **cis-** or **trans-proline**
3. the **next** residue is proline → **pre-proline**
4. residue is isoleucine or valine → **Ile/Val**
5. otherwise → **general**

So a glycine that precedes a proline is scored on the glycine plot, not the pre-proline plot, and
Ile/Val is tested only after pre-proline — which is why that file is named `ileval-nopreP`.
`Q1-rama_table.csv` reproduces this precedence exactly, and that is why its key carries
`next_is_pro`: the verdict for a replacement depends on a residue our edit does not touch.

### How much of the map each residue type can use

Computed over all 32,400 bins of each table, so this is an area, not a count of residues:

| plot | favoured area | favoured + allowed |
|---|---|---|
| **glycine** | **35.9%** | **62.8%** |
| general | 16.3% | 38.9% |
| pre-proline | 10.1% | 22.2% |
| Ile/Val | 10.1% | 23.2% |
| cis-proline | 5.7% | 10.5% |
| trans-proline | 4.6% | 10.0% |

Glycine can use **2.2 times** as much of the map as a general residue and **6.3 times** as much as a
proline. That single number is the mechanism of this whole question, and it is a steric one: every
amino acid except glycine carries a beta carbon on its central carbon, and over most of the map that
carbon would be driven into the residue's own backbone carbonyl oxygen or into the amide nitrogen of
the next residue. Glycine has a hydrogen there instead, with roughly a third the van der Waals
radius, so the collision does not happen and the chain is free to turn. Proline is the opposite
extreme for a different reason: its side chain loops back and bonds to its own backbone nitrogen, so
phi is mechanically pinned near −60° and nine-tenths of the map is simply unreachable.

**The same principle, elsewhere.** This is steric exclusion setting the shape of a conformational
landscape, and it is why sugar rings pucker into two preferred envelopes rather than any ring shape,
why a cis double bond in a fatty acid kinks the chain and lowers the melting point of a membrane,
and why a substituted cyclohexane sits with the bulky group equatorial. In each case nothing is
"attracted" anywhere: a volume is forbidden, and what is left is the shape you observe.

---

## 2. The two constants, swept

### 2a. The positive-phi cut-off is inert over its whole range

Measure: glycine-reference missense rows of `features/residue_features.csv` with
`is_stop_gain == False`, joined to `features/residue_annotation.csv` on (gene, position), that carry
a predicted `phi_deg` — **n = 2,900 rows**.

| phi band | glycine rows | | phi band | glycine rows |
|---|---|---|---|---|
| (−180, −150] | 283 | | **(−30, 0]** | **0** |
| (−150, −120] | 84 | | **(0, +15]** | **0** |
| (−120, −90] | 162 | | **(+15, +30]** | **0** |
| (−90, −60] | 750 | | **(+30, +45]** | **0** |
| (−60, −30] | 240 | | (+45, +60] | 60 |
| | | | (+60, +75] | 228 |
| | | | (+75, +90] | 342 |
| | | | (+90, +120] | 324 |
| | | | (+120, +180] | 427 |

**0 of 2,900** glycine rows lie in −30 < phi ≤ +45. The sweep the plan demanded therefore returns
the same number four times:

| phi cut-off | pLDDT ≥ 0 | ≥ 50 | ≥ 70 | ≥ 90 |
|---|---|---|---|---|
| phi > 0 | 1,381 | 624 | 552 | 306 |
| phi > +20 | 1,381 | 624 | 552 | 306 |
| phi > +30 | 1,381 | 624 | 552 | 306 |
| phi > +45 | 1,381 | 624 | 552 | 306 |

**State the measure with the zero.** The zero is "rows with a predicted phi strictly between −30°
and +45°", over 2,900 glycine-reference rows carrying phi, from AlphaFold-predicted models. It is a
property of the *predictor's* phi distribution, and I tested it a second way rather than trusting
one measure: over **all** 25,465 annotated positions carrying phi (not only glycines, not only
measured ones) the same empty band appears, because the region is a genuine steric barrier — a
backbone cannot pass from the right-handed to the left-handed region without the carbonyl oxygen of
residue *i* sweeping through the amide hydrogen of residue *i*+1. So the gap is real physics that
AlphaFold reproduces, not a quirk of these 47 proteins. **What it does not cover**: it says nothing
about whether a *real* structure of these proteins would put a glycine at phi +20°; a few such
residues exist in the PDB, and we would not see them.

**Consequence for the plan.** D-038's standing worry — a load-bearing constant never varied — does
not apply to the phi cut-off here, because there is no setting of it that changes anything. The
load-bearing constants are the **pLDDT floor** (below) and the **density thresholds** (§2c).

### 2b. The pLDDT floor, with the burial fraction in every cell

Measure for every cell: glycine-reference missense rows carrying phi and pLDDT.
`buried` is RSA < 0.25. `alt not favoured` / `alt outlier` are the contour calls for the amino acid
the editor installs.

| phi cut | pLDDT floor | fired rows | distinct changes | genes | fraction buried | largest gene's share | mean pLDDT | alt not favoured | alt outlier |
|---|---|---|---|---|---|---|---|---|---|
| > 0 | ≥ 0 | 1,381 | 231 | 37 | **0.191** | ERBB2 0.08 | 58.5 | 1,237 | 817 |
| > 0 | ≥ 50 | 624 | 104 | 34 | **0.404** | EEF2 0.12 | — | 486 | 186 |
| > 0 | ≥ 70 | 552 | 92 | 33 | **0.457** | EEF2 0.11 | 89.5 | 426 | 162 |
| > 0 | ≥ 90 | 306 | 51 | 23 | **0.451** | ICAM1 0.14 | — | 240 | 102 |

(The +20/+30/+45 rows are identical, per §2a; the full 16-cell grid is in `Q1-rama_sweeps.json`.)

For comparison, all 17,490 missense rows carrying geometry are **0.299** buried.

### 2c. The density thresholds, which are the real free constants

Measure: 2,900 glycine-loss rows with geometry, classified by the **replacement's** contour density.
MolProbity's defaults are favoured 0.02 and allowed 0.0005 (general) / 0.0010 (other).

| allowed cut | alt-outlier rows | fraction buried | | favoured cut | alt-not-favoured rows | fraction buried |
|---|---|---|---|---|---|---|
| 0.0002 | 673 | 0.071 | | 0.002 | 1,129 | 0.138 |
| 0.0005 | 883 | 0.116 | | 0.01 | 1,411 | 0.157 |
| **0.0010 (default)** | **991** | **0.127** | | **0.02 (default)** | **1,586** | **0.155** |
| 0.0020 | 1,129 | 0.138 | | 0.05 | 1,748 | 0.168 |
| 0.0050 | 1,285 | 0.145 | | 0.1 | 1,874 | 0.189 |

A 25-fold change in the allowed cut-off moves the fired-row count by a factor of 1.9, and a 50-fold
change in the favoured cut-off by 1.7. **Neither constant is load-bearing**, and the burial fraction
is flat across both, so no setting of them creates or destroys the burial confound.

---

## 3. The rule that replaces the phi proxy, and what it buys

The phi-only proxy asks "is the backbone left-handed". The contour rule asks the question the brief
actually poses: **is this shape allowed for the residue we are putting there.** Four forms of it,
swept against the pLDDT floor. Measure: 2,900 glycine-loss rows with geometry.

| rule | pLDDT floor | fired rows | distinct changes | genes | fraction buried | fraction with phi > 0 | largest gene's share |
|---|---|---|---|---|---|---|---|
| alt is outlier | ≥ 0 | 901 | 151 | 27 | 0.127 | 0.907 | PELP1 0.11 |
| alt not favoured | ≥ 0 | 1,586 | 266 | 39 | 0.155 | 0.780 | MED12 0.09 |
| **ref favoured → alt outlier** | ≥ 0 | **516** | 86 | 24 | 0.186 | 0.942 | YAP1 0.09 |
| ref favoured → alt not favoured | ≥ 0 | 1,021 | 171 | 35 | 0.223 | 0.852 | MED12 0.09 |
| alt is outlier | ≥ 50 | 198 | 33 | 19 | 0.545 | 0.939 | ERBB2 0.12 |
| alt not favoured | ≥ 50 | 546 | 91 | 32 | 0.418 | 0.890 | EEF2 0.12 |
| ref favoured → alt outlier | ≥ 50 | 174 | 29 | 18 | 0.517 | 0.966 | ERBB2 0.10 |
| ref favoured → alt not favoured | ≥ 50 | 510 | 85 | 31 | 0.412 | 0.906 | EEF2 0.12 |
| alt is outlier | ≥ 70 | 174 | 29 | 17 | 0.621 | 0.931 | ERBB2 0.14 |
| alt not favoured | ≥ 70 | 480 | 80 | 30 | 0.475 | 0.887 | EEF2 0.11 |
| **ref favoured → alt outlier** | **≥ 70** | **156** | **26** | **16** | **0.577** | **0.962** | **ERBB2 0.12** |
| ref favoured → alt not favoured | ≥ 70 | 456 | 76 | 30 | 0.461 | 0.895 | EEF2 0.12 |
| alt is outlier | ≥ 90 | 108 | 18 | 12 | 0.611 | 0.944 | PIK3CA 0.17 |
| alt not favoured | ≥ 90 | 258 | 43 | 21 | 0.488 | 0.930 | ICAM1 0.16 |
| ref favoured → alt outlier | ≥ 90 | 96 | 16 | 11 | 0.562 | 1.000 | CD33 0.12 |
| ref favoured → alt not favoured | ≥ 90 | 246 | 41 | 21 | 0.463 | 0.951 | ICAM1 0.17 |

**No single gene carries any class**: the largest share is 17% (PIK3CA, 108-row cell). Per-gene
tables for the four headline settings are in `Q1-rama_sweeps.json` under `per_gene`.

### Where the glycine-only region actually is

The 156 rows of the headline class (ref favoured → alt outlier, pLDDT ≥ 70), binned at 30°:

| phi | psi | rows | | phi | psi | rows |
|---|---|---|---|---|---|---|
| +60 … +90 | −180 … −150 | 30 | | +60 … +90 | +150 … +180 | 12 |
| +90 … +120 | −30 … 0 | 24 | | +120 … +150 | +150 … +180 | 12 |
| +90 … +120 | +150 … +180 | 24 | | the remaining 6 cells | | 6 each |
| +90 … +120 | 0 … +30 | 18 | | (one of them at phi −90 … −60) | | |

**150 of 156 rows sit at phi > +60**, and the mode is phi +60 to +120 with psi in the extended range
beyond ±150. That is not the left-handed alpha helix; it is the region a glycine uses when the chain
has to reverse direction inside a tight turn or a beta bulge. Three named bins make the point, from
the contour tables directly (density, and the call):

| bin | glycine (reference) | the 15 general replacements | isoleucine |
|---|---|---|---|
| left-handed alpha (+61, +41) | **F** 0.993 | **F** 0.146 | **A** 0.00205 |
| gamma turn (+75, −61) | **F** 0.026 | **A** 0.00499 | **A** 0.00257 |
| right-handed alpha (−61, −41) | **F** 0.993 | **F** 0.957 | **F** 0.875 |
| beta strand (−121, +131) | **F** 0.085 | **F** 0.540 | **F** 0.741 |
| **glycine bridge (+81, −171)** | **F** 0.535 | **O** 0.000325 | **O** 0.000000 |

Read the first and last rows together. At the left-handed alpha basin the replacement is *favoured*
— the positive-phi proxy fires there and is wrong to. At the glycine bridge the replacement is an
outlier by a factor of 1,600 in density — the proxy fires there and is right. Only a 2-D lookup
separates the two, and `Q1-rama_table.csv` is that lookup.

The fourth row is the other direction and is just as useful: **in a beta strand, glycine is the
*less* comfortable residue** (0.085 against 0.540 general and 0.741 Ile/Val). Replacing a strand
glycine is geometrically an improvement, so the skill should say *tolerated by physics* there rather
than staying silent. A rule that only ever fires "fatal" throws away half of what the contours know.

### What the phi proxy misses, tested a second way

**84 of the 901** glycine-loss rows whose replacement is a contour outlier have phi ≤ 0, so the
phi > 0 proxy misses 9.3% of them — 14 distinct changes across 10 genes (ARNT 18 rows, HNRNPU 12,
PELP1 12, then CUL3, FOXA2, MED12, NFE2L2, PIK3CA, SLC25A28, SOX10 at 6 each). **But 72 of those 84
rows are below pLDDT 70**, leaving **12 rows (2 distinct changes)** at the honest floor. Example:
ARNT position 485, G→N, phi −86.6°, psi −150.7°, pLDDT **35.5**, replacement density 1.6 × 10⁻⁵ —
a conformation no residue should be in, in a region AlphaFold does not claim to know. So the proxy's
apparent blind spot is almost entirely prediction noise, and I would have reported it as a finding
if I had stopped at the first measure.

### One position, all the way down

The best-witnessed row in the whole table, so a reader can see what the rule is actually claiming.
**ARNT, screen position 371, glycine → asparagine** (G→N), from `Q1-rama_rows.csv`:

| quantity | value | kind |
|---|---|---|
| predicted phi | **+89.4°** | COMPUTED from AlphaFold model AF-P27540-F1, **predicted** |
| predicted psi | **+18.0°** | same |
| pLDDT | **91.4** | AlphaFold's own confidence; above every floor we sweep |
| RSA | **0.023** | deeply buried — 2.3% of the side chain's surface still touches water |
| UniProt experimental annotation | **Beta strand** | from a real diffraction experiment, independent of AlphaFold |
| 2° bin used | **(+89, +19)** | the bin centre both lookups land in |
| glycine's density there | **favoured** | Top8000 glycine contour |
| asparagine's density at the same bin | **4.43 × 10⁻⁴ → OUTLIER** | Top8000 general contour |

This is a **borderline** outlier and I will not pretend otherwise: the general-case allowed threshold
is 5.0 × 10⁻⁴, so the call sits at 0.89 of the cut-off and would flip to *allowed* if the threshold
were loosened to 4 × 10⁻⁴. §2c sweeps that constant; the count moves by a factor of 1.9 across a
25-fold change in it, so the class as a whole is stable even though this one row is not.

Phi +89° is far past the left-handed alpha basin. The backbone at this residue is rotated so that
the position a beta carbon would occupy is already taken by the residue's own carbonyl oxygen. A
glycine has a hydrogen there and fits; asparagine's Cβ, and the amide group hanging off it, do not.
And the position is buried, so there is no water-facing slack for the chain to relax into, and it sits
inside a strand a crystallographer has seen — which is the signature of a **beta bulge**, the one
place a strand accommodates an extra residue by forcing it into exactly this conformation. So the
claim is specific and checkable: putting an asparagine here requires the strand to either break its
hydrogen-bond register or push the new side chain into the protein's core.

**What the row still cannot say.** Whether ARNT tolerates a broken bulge at 371; whether the edit
happened; and whether any of this kills a cell. It says the local geometry cannot stay as it is.

---

## 4. The independent witness: UniProt experimental secondary structure

`approx_secondary_structure` in our files is computed from phi and psi by a two-box rule
(`features/annotate.py` lines 160–175), so it is phi and psi under another name and **cannot** check
anything here — that would be one witness speaking twice (D-034). The independent witness is
UniProt's `Helix`, `Beta strand` and `Turn` features, lifted from real X-ray and NMR structures.
Coverage: **5,561 of the 17,490** geometry-carrying missense rows (31.8%). The track plan reports
6,131 of 19,578 (31.3%) with a different and larger denominator — all missense rows, including the
2,088 with no phi or psi — and its Helix/Beta strand/Turn split (3,719 / 2,076 / 336) differs from
mine for a second reason: where a position's UniProt feature list carries more than one of the three
tags, I assign the first in the order Helix, Beta strand, Turn, so my per-element counts are a
partition and the plan's are not. The two agree on the union to within the geometry filter.

Contour call for the **reference** residue at its own predicted phi/psi:

| experimental annotation | n | favoured | allowed | outlier | % outlier |
|---|---|---|---|---|---|
| Helix | 3,251 | 3,179 | 30 | 42 | 1.29 |
| Beta strand | 2,034 | 1,944 | 78 | 12 | 0.59 |
| Turn | 276 | 240 | 24 | 12 | 4.35 |
| **any experimental annotation** | **5,561** | 5,363 | 132 | **66** | **1.19** |
| **no experimental annotation** | **11,929** | 8,646 | 1,496 | **1,787** | **14.98** |

Where a crystallographer has actually seen secondary structure, our predicted backbone is
Ramachandran-clean 98.8% of the time. Where nobody has, it is an outlier one time in seven.

**What this check does NOT cover, and it is a real limit.** A UniProt secondary-structure feature is
a **range**; a position inside the range need not be in the hydrogen-bonded core of the element. The
annotation also comes from an experimental structure of some construct of the protein — possibly a
fragment, possibly a different isoform — mapped by residue number, and four of our genes are not
UniProt canonical (BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396; D-300).
And the two witnesses are **not statistically independent even though they are independent in
provenance**: both track whether the region is ordered. They are independent in the sense that one
is AlphaFold's self-assessment and the other is a human reading of diffraction data; they are
dependent in the sense that both are high exactly where the protein is rigid.

**One flag I am not resolving.** **120 rows (18 distinct positions, 11 genes, mean pLDDT 87.7)** are
glycines at positive phi *inside* an experimentally annotated beta strand — EEF2 36 rows, ERBB2 18,
FBXO42 12, POLR1C 12, then ARNT, BAK1, CD33, HPRT1, ICAM1, KPNB1, PSMA6 at 6 each. A left-handed
glycine inside a real strand looks like a contradiction. Two readings fit and I cannot separate them
here: glycine is the classic **beta-bulge** residue, where an extra residue is inserted into one
strand and adopts exactly this conformation, which would make the annotation and the prediction both
right; or the annotated range simply extends past the hydrogen-bonded core. Settling it needs a real
backbone hydrogen-bond assignment, which is Q2's deliverable. **These 18 positions are the highest-
value positions in Q1** — high confidence, experimentally witnessed, geometrically glycine-only —
and they should be checked by hand before anything is claimed about them.

---

## 5. The confound, which reverses sign when you apply the floor

The plan I was given states that positive phi is not burial in disguise and *points the other way*:
phi > 0 rows 10.9% buried against 33.2% for the rest. **That is true with no pLDDT floor and false
with one**, and the reason is a selection effect I can show directly.

Fraction buried (RSA < 0.25) by pLDDT band, over all 17,490 geometry-carrying missense rows:

| pLDDT band | n | buried | fraction buried |
|---|---|---|---|
| 0–50 | 6,092 | 72 | **0.012** |
| 50–70 | 1,567 | 198 | **0.126** |
| 70–90 | 3,396 | 1,356 | **0.399** |
| 90–100 | 6,435 | 3,611 | **0.561** |

**In this dataset the pLDDT floor is a burial filter.** The mechanism is not subtle: AlphaFold is
unconfident exactly where the chain is a disordered loop, and a disordered loop is by definition
sitting in water. So requiring pLDDT ≥ 70, as D-020 does, silently selects buried positions, and any
rule gated on pLDDT inherits the baseline's strongest feature whether it wants to or not. This bears
on **every** Track 1 queen, not only this one.

**But the geometry call itself is not burial under another name**, and the right test is to condition
on the floor and compare burial *across* geometry classes. Within the 1,236 glycine-loss rows at
pLDDT ≥ 70 (206 distinct changes):

| class at pLDDT ≥ 70 | rows | distinct changes | genes | fraction buried |
|---|---|---|---|---|
| ref favoured → alt **outlier** (the fatal call) | 156 | 26 | 16 | **0.577** |
| ref favoured → alt **allowed** | 300 | 50 | 23 | **0.400** |
| alt density ≥ ref density (geometrically **improved**) | 198 | 33 | 20 | **0.727** |

The class the rule calls fatal is **less** buried than the class it calls improved. If the call were
burial in disguise, that ordering would be the other way round. So: the floor is confounded with
burial; the sort within the floor is not. **Both sentences have to be in any report of this rule**,
and the increment test against the baseline's RSA and buried-bulk features is mandatory before any
score is claimed (the plan's second pre-registered falsifier).

Protein length, the confound that killed nine conclusions in this project (D-038, length correlates
+0.844 with every per-gene criterion we built): the fatal class has mean protein length **727.5**
against **938.9** for all geometry-carrying missense rows — enriched in *shorter* proteins, the
opposite direction, so it is not a length detector. 16 genes, no gene above 12% of the class.

---

## 6. Our own backbone, calibrated against an experimental library

This is the result I did not expect to get and would not trade for the rule.

Measure: the MolProbity Top8000 call for the **reference** residue at its own AlphaFold-**predicted**
phi/psi, over the 17,490 missense rows carrying both angles. The Top8000 library it is scored
against has an outlier rate of 0.05% (1 in 2000) **by construction**.

| pLDDT band | n | % favoured | % outlier | ratio to the 0.05% reference |
|---|---|---|---|---|
| 0–50 | 6,092 | 52.0 | **27.48** | ≈ 550× |
| 50–70 | 1,567 | 78.6 | **11.04** | ≈ 220× |
| 70–90 | 3,396 | 96.3 | **0.18** | ≈ 3.5× |
| 90–100 | 6,435 | 98.5 | **0.00** (0 of 6,435) | at or below |
| all | 17,490 | 80.1 | 10.60 | — |

Over **all 25,465 annotated positions** carrying phi and psi — a different and larger denominator,
not only measured ones — the same shape: 28.06% outliers below pLDDT 50, 0.176% in 70–90, and
**0.035% (4 of 11,420) above pLDDT 90**, which is *at* the reference library's own rate.

**So D-020's pLDDT ≥ 70 floor is confirmed by pure geometry, from a source that contains no
perturbation data and never saw our screen.** Above 70 our predicted backbone is at crystal-
structure Ramachandran quality; below 50 it is not a conformation at all, and a positive phi there is
a placeholder, not physics.

**The shared-input warning, which must travel with that number.** This is *not* two independent
witnesses agreeing (D-034). AlphaFold was trained on the Protein Data Bank; the Top8000 is a
quality-filtered subset of the Protein Data Bank. The model was therefore trained toward exactly the
distribution it is here being scored against, so "AlphaFold is Ramachandran-clean where it is
confident" is partly a statement about its training objective. What the number *does* establish is
the **calibration of pLDDT as a usability gate for geometry**: the model's own confidence tracks its
own geometric plausibility steeply and monotonically, with the break between 50–70 and 70–90. That
is a claim about pLDDT, and it is the claim the skill needs.

---

## 7. The limitation that reshapes the deliverable, measured

The brief's premise is that the second half of the table is the point: not "is this allowed for
glycine" but "is it allowed for the residue we are putting there". **I built that table, and the
Richardson contours can answer it with two values, not sixteen.**

Over the 2,535 distinct `(ref_aa, next_is_pro, phi_bin, psi_bin)` keys in `Q1-rama_table.csv`:

- **2,145 keys (84.6%)**: all sixteen installable amino acids get the **identical** call.
- **390 keys (15.4%)**: exactly **two** distinct calls — and in every one of the 390, the dissenting
  residue is **isoleucine**.
- **237 keys**: the next residue is proline, so all sixteen go on the pre-proline plot together.
- **0 keys** have three or more distinct calls.

The cause is in the contour set's own design, and Ting *et al.* 2010 state it about the Richardson
work verbatim: *"all non-Gly, non-Pro, non-pre-Pro residues are treated in one density estimation."*
Of our sixteen installable residues, isoleucine goes on the Ile/Val plot, valine is never installed
(0 of 19,578 rows), glycine and proline are never installed, and the other fifteen share the general
plot exactly. **And isoleucine is never a glycine replacement** — our six glycine-loss types are
G→S, G→K, G→R, G→N, G→E and G→D. So:

> **For Q1's own class, glycine loss, the contour table returns exactly one verdict per position,
> identical for all six substitutions. The residue-specific half of the brief's question is not
> answerable from this source.**

The per-type counts look different only because the guides reach different positions:

| type | rows | with geometry | at pLDDT ≥ 70 | distinct positions ≥ 70 | fatal call (ref F → alt O) at ≥ 70 |
|---|---|---|---|---|---|
| G→S | 1,152 | 1,092 | 510 | 85 | 66 |
| G→K | 889 | 823 | 294 | 49 | 42 |
| G→R | 396 | 378 | 210 | 35 | 24 |
| G→N | 312 | 276 | 90 | 15 | 24 |
| G→E | 277 | 265 | 108 | 18 | **0** |
| G→D | 72 | 66 | 24 | 4 | **0** |

**The two zeros are not evidence that glutamate and aspartate are tolerated.** Measure: rows where
the reference call is favoured and the replacement's call is outlier, among glycine-loss rows at
pLDDT ≥ 70. The rule is residue-blind across all six, so a zero can only mean that the G→E and G→D
guides do not reach a glycine-only conformation. At the class base rate of 156/1,236 ≈ 12.6% of rows,
18 distinct G→E positions and 4 distinct G→D positions give an expectation of about 2.3 and 0.5
positions; observing none of either is what you would expect from that sample size **8.9%** and
**58%** of the time (binomial, 0.874^18 and 0.874^4, base rate 26 of 206 distinct changes = 0.126). **The zeros are sample size, not chemistry**, and reporting them as a finding is exactly
the error D-040 and the standing rule on zeros exist to prevent.

### What would fix it, and why I did not use it

The named alternative is the Dunbrack laboratory's **neighbour-dependent Ramachandran
distributions** — Ting D, Wang G, Shapovalov M, Mitra R, Jordan MI, Dunbrack RL Jr (2010)
*PLOS Computational Biology* 6(4):e1000763,
[doi:10.1371/journal.pcbi.1000763](https://doi.org/10.1371/journal.pcbi.1000763), read **PART**
(Methods and Discussion, via the open-access PLOS copy). It fits a **separate** density for each of
21 central residue types (cis and trans proline separate), on a 72 × 72 grid (5°), from 3,038
proteins at resolution ≤ 1.7 Å (the Discussion says 1.8 Å — the paper is inconsistent), R-factor
≤ 0.25, mutual sequence identity < 50%, with residues in the bottom 20th percentile of backbone
electron density excluded. It also publishes neighbour-**independent** per-residue distributions,
which is exactly the sixteen-column answer the brief wants.

**I did not use it, and the reason is a rule, not a judgement.** The distribution files
(`NDRD_TCBIG.txt` and three others) are not at any public path: the page at
`dunbrack.fccc.edu/lab/ndrd` carries no download link and the license page carries a contact form.
Four candidate paths returned HTTP 404 and two returned 500. I do not submit forms, give an address,
or act on Amit's behalf, so the data is tagged **NOT-OPENED** with that reason. The licence is
CC BY 4.0, so the data is almost certainly freely available **if a human asks for it** — that is a
one-line decision for Amit, and it is the single highest-value unblock in Track 1, because it turns
a 2-valued answer into a 21-valued one.

---

## What this contribution CANNOT say

This section is the deliverable, not a disclaimer. Nine confident conclusions were retracted in this
project and an honest version of this list would have caught every one.

1. **It cannot tell our six glycine-loss substitutions apart.** The Richardson general-case contour
   pools all non-Gly/Pro/pre-Pro/Ile/Val residues into one density, so G→S, G→K, G→R, G→N, G→E and
   G→D receive the **same** call at the same position. Measured: 2,145 of 2,535 table keys (84.6%)
   have one distinct call across all sixteen installable residues, 390 have two, and in all 390 the
   dissenter is isoleucine. Any apparent per-type difference in this document is a difference in
   which positions the guides reach. The sixteen columns of `Q1-rama_table.csv` are real and correct;
   they are just **not sixteen independent answers**.
2. **It cannot say that G→E and G→D are geometrically tolerated.** Zero fatal calls out of 108 G→E
   and 24 G→D rows at pLDDT ≥ 70 is 18 and 4 distinct positions against a 12.6% base rate. Those
   zeros are sample size.
3. **It is not an observed structure anywhere.** Every phi, psi, pLDDT and RSA is COMPUTED from an
   AlphaFold **PREDICTED** model (`structure_is_predicted` true throughout). The contours are from
   experimental crystal structures; our angles are not. The table never mixes them in one column, and
   no row of it should be read as "this protein is in this conformation".
4. **The pLDDT calibration is not two independent witnesses.** AlphaFold was trained on the Protein
   Data Bank and the Top8000 is a filtered subset of the Protein Data Bank, so the agreement between
   pLDDT and Ramachandran cleanliness is partly circular. What survives is a calibration of pLDDT as
   a gate, not a validation of the structures.
5. **The pLDDT floor is a burial filter in this dataset** (fraction buried 0.012 → 0.126 → 0.399 →
   0.561 across the four pLDDT bands), so a floored rule is **not** orthogonal to the baseline's RSA
   feature, contrary to the track plan's premise, which was computed without the floor. The call
   within the floor is not burial (fatal class 0.577 buried against 0.727 for the geometrically
   improved class), but the gain must be measured as an increment over a model that already has RSA
   and buried bulk, and I have measured no score at all.
6. **No score. None.** Not MCC, not precision, not enrichment. This unit used no log fold change, no
   fatal/tolerated label, and no guide count, on purpose. The 156-row headline class has **26 distinct
   changes across 16 genes**; with the 5-fatal / 20-total gate (D-038) that is a thin basis, and if
   it is scored per gene the YAP1 trap (D-308: MCC +0.586 from 3 fatal calls, withdrawn) is the
   failure mode to expect. The validation box `ffff-val` does not exist yet (BACKLOG top blocker);
   until it does, no number from this rule means anything.
7. **It cannot speak to proline at all in the direction that matters.** Proline is installed in
   **0 of 19,578** missense rows, because a proline codon is CCN and a cytosine base editor only
   destroys cytosines. Every proline-plot column in `Q1-rama_table.csv` is therefore descriptive of
   the reference residue only, and the pre-proline effect is a property of positions, not of any edit
   we can make. We also have **no omega angle**, so cis-proline cannot be distinguished from trans
   anywhere: every proline in this table is assumed trans and flagged as such.
8. **It cannot say the backbone stays where it is.** The whole rule rests on a rigid-backbone
   assumption: we ask whether the *existing* phi/psi is allowed for the *new* residue. A real protein
   with a bad substitution relaxes — the backbone moves, the local structure shifts, sometimes a
   neighbouring loop absorbs the strain. An outlier call therefore means "this position cannot stay
   as it is", not "the protein is destroyed". The step from local strain to a dead cell is not in
   this document and is not in Track 1 at all.
9. **It cannot say the edit happened.** The assay is one-sided: a near-zero log fold change is
   ambiguous between tolerated and never edited, at an editing-failure rate of roughly a third
   (D-045). Nothing geometric speaks to that, and Track 3 owns it.
10. **The 18 positive-phi glycines inside experimental beta strands are unresolved**, not a finding.
    Beta bulge and over-extended annotation range both fit, and separating them needs the hydrogen-
    bond assignment Q2 is building.
11. **Lovell 2003 was read ABSTRACT only** — no PubMed Central copy, Wiley paywall, and I did not
    hunt for another copy. Every quantitative statement about the contour library above comes from
    Williams 2018 (PART, verbatim) and from the data files themselves (FULL), not from Lovell.
12. **The glycine contours are symmetrised** (`Gly (sym)` in the file's own header), which is why the
    density at (+61, +41) and (−61, −41) is identical to six decimal places. No claim about an
    asymmetry in glycine's preferences can be made from this table, in either direction.
13. **2,088 of 19,578 missense rows (10.7%) have no predicted phi or psi** and are simply outside
    this rule. They are marked `NO_GEOMETRY`, not "tolerated". Treating a missing angle as a benign
    call is the single easiest way to turn this table into a false negative generator.
14. **Row counts are not independent observations.** Every distinct change appears about six times
    (once per gene × cell line), so 156 rows is 26 changes, and 80.97% of missense rows rest on a
    single guide (track plan, from D-038). Every count in this document is given as rows **and**
    distinct changes **and** genes for that reason; quote all three or none.
