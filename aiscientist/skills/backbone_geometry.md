# `backbone_geometry` — the Ramachandran layer

Track 1 (data-agnostic first principles), worker deliverable, 2026-12-02. Built from Q1
(`Q1-rama_rule.md`, `Q1-SPEC.md`) and Q2 (`Q2-proline_rule.md`, `Q2-proline-SPEC.md`).

**Files.** `backbone_geometry.py` (the skill), `adapters/backbone_geometry_adapter.py` (the
harness tool), `backbone_geometry_cases.json` (16-case regression fixture),
`backbone_geometry_score.py` (the evaluator — a separate program on purpose).

---

## Words, plain first, because a document is read alone

- **Amino acid.** One link in a protein chain. Twenty kinds. Each has the same *backbone*
  (nitrogen — central carbon — carbonyl carbon, repeated) and a different *side chain*
  hanging off the central carbon.
- **Phi (φ) and psi (ψ).** The two rotations the backbone can make at each link, in degrees
  from −180 to +180. Phi twists about the bond from the backbone nitrogen to the central
  carbon; psi about the bond from that central carbon to the carbonyl carbon. Together they
  say what shape the chain takes at that one residue.
- **Ramachandran plot.** The map of phi against psi showing which combinations are
  physically possible. Most of the map is forbidden, because at most phi/psi pairs two
  backbone atoms would have to occupy the same space.
- **Beta carbon (Cβ).** The first carbon of the side chain. Every amino acid has one
  **except glycine**, whose whole side chain is a single hydrogen atom. That missing carbon
  is the mechanism of this entire skill.
- **Favoured / allowed / outlier.** The three-way verdict a structure-validation program
  gives a residue's phi/psi. Favoured = common in real, well-measured proteins; allowed =
  rare but real; outlier = essentially never seen, so the chain would have to be strained.
- **pLDDT** (predicted Local Distance Difference Test). AlphaFold's own confidence in its
  **predicted** structure, per residue, 0 to 100.
- **RSA** (relative solvent accessibility). The fraction of a residue's surface still
  touching water once the protein has folded. Below 0.25 this project calls it *buried*.
- **CBE** (cytosine base editor). A DNA-targeting protein fused to an enzyme that strips the
  amine group off carbon 4 of a cytosine, turning it into uracil, which the cell's
  replication machinery reads as thymine. A CBE makes C-to-T changes and nothing else.
- **MCC** (Matthews correlation coefficient). A yes/no prediction score using all four cells
  of the confusion matrix, so it sits near zero for any constant answer.
- **LFC** (log fold change). How much a cell population carrying one change grew or shrank
  over the screen. It is the label. The **skill never reads it**; the evaluator does.
- **DSSP** (Define Secondary Structure of Proteins). The 1983 program that invented the
  standard way of calling helices and strands by finding backbone hydrogen bonds. Codes:
  **H** α-helix, **G** 3₁₀-helix, **I** 5-helix, **E** β-strand, **B** isolated β-bridge,
  **T** hydrogen-bonded turn, **-** none.

---

## What it does

Takes one substitution — gene, screen position, reference amino acid, new amino acid — and
returns one of three words, a reason naming the geometry, and the phi, psi and pLDDT it used:

| call | meaning |
|---|---|
| `fatal_by_physics` | this position cannot stay in its current conformation with the new residue in it |
| `tolerated_by_physics` | the backbone is at least as comfortable after the substitution as before |
| `physics_has_nothing_to_say` | the honest answer on 18,642 of 19,578 curated missense rows (95.2%) |

Three layers:

1. **The contour layer (Q1).** Look the position's **predicted** phi/psi up in the Richardson
   laboratory's Top8000 Ramachandran density **twice** — once on the plot the old residue
   belongs on, once on the plot the new residue belongs on — and compare. This is where
   glycine loss is decided, **conditioned on phi and psi together**, not on the sign of phi.
   *Why not the sign of phi:* at the left-handed alpha basin (+61, +41) glycine scores
   density 0.993 and a general replacement scores 0.146, which is **favoured** — the
   positive-phi proxy fires there and is wrong. The genuinely glycine-only region is high phi
   (+60 to +120) with extended psi: at the glycine bridge (+81, −171) glycine scores 0.535
   and a general replacement 3.25 × 10⁻⁴, an outlier by a factor of 1,600. Only a
   two-dimensional lookup separates those two cases, and both numbers are reproduced by the
   selftest.
   *The mechanism, at the atom:* glycine can use 35.9% of the map as favoured against 16.3%
   for a general residue (2.2×) and 5.7% / 4.6% for *cis* / *trans* proline (6.3× and 7.8×;
   Q1 quotes the 6.3×). Every amino acid except glycine
   carries a Cβ on its central carbon, and over most of the map that carbon would be driven
   into the residue's own carbonyl oxygen or the next residue's amide nitrogen. Glycine has a
   hydrogen there instead, with about a third the van der Waals radius, so the collision does
   not happen. Proline is the opposite extreme for a different reason: its side chain loops
   back and bonds to its own backbone nitrogen, pinning phi near −60° and making
   nine-tenths of the map unreachable.
   *The same principle elsewhere:* steric exclusion setting a conformational landscape is why
   sugar rings pucker into two envelopes rather than any ring shape, why a *cis* double bond
   kinks a fatty acid and lowers a membrane's melting point, and why a substituted cyclohexane
   sits with the bulky group equatorial. Nothing is attracted anywhere; a volume is forbidden,
   and what is left is the shape you observe.
2. **The proline layer (Q2).** Proline loss subdivided by what the proline was doing, from a
   Kabsch–Sander backbone hydrogen-bond assignment: *cis*-proline / helix N-terminal cap /
   helix-interior kink / strand-or-polyproline-II / coil-turn / below the confidence floor /
   no usable structure. **There is no fatal branch, deliberately.** Q2 measured every class
   contrast and each reduced to substitution type (P→F 13.89% fatal, P→L 7.04%, P→S 3.99%,
   irrespective of geometry), to predicted-structure confidence, to gene composition, or to
   the 84% of rows resting on a single guide. A fatal branch would be the existing baseline's
   side-chain volume feature wearing a geometry costume.
3. **The pre-proline layer.** Two things, kept apart. *Operational, and it changes verdicts:*
   when residue i+1 is a proline, residue i is scored on the pre-proline plot (10.1% favoured
   area against 16.3% general), following cctbx's own category precedence. *Descriptive only,
   and it changes nothing:* Q2 measured that the residue before a proline is 14-fold depleted
   of the alpha basin inside turns and 8.9-fold enriched in the zeta basin, and that axis
   failed four controls, so `pre_proline_context()` reports it and returns no call.

---

## Grounded in

| input | what it is | read method |
|---|---|---|
| six `rama8000-*.data` contour tables | density estimates over the Top8000, Richardson Lab, Duke University, `github.com/rlabduke/rotarama_data`, CC BY 4.0 | **FULL** — every byte parsed; SHA-256 prefixes asserted at load (A1) |
| Williams CJ *et al.* (2018) *Protein Science* 27(1):293–315, [doi:10.1002/pro.3330](https://doi.org/10.1002/pro.3330) | defines the Top8000 library the contours estimate over | **PART** (Methods and the Ramachandran section, verbatim, PubMed Central copy) |
| `cctbx_project/mmtbx/validation/ramalyze.py` | the favoured/allowed/outlier cut-offs (`evalScore`, lines 382–400) and the six-way category precedence (lines 220–234) | **FULL** |
| `features/residue_annotation.csv` | phi, psi, pLDDT, RSA, per (gene, position) — **COMPUTED from AlphaFold PREDICTED models** | FULL (31,272 rows) |
| `features/reference_sequences.json` | the string screen positions count along; second independent numbering witness (A3) | FULL |
| `Q2-proline_classes.csv` | Q2's hydrogen-bond assignment over 46 predicted models, 2,646 rows; **geometry columns only**, label columns refused at load (A8) | FULL |
| Lovell SC *et al.* (2003) *Proteins* 50(3):437–450 | the older four-case contour set | **ABSTRACT only** (no PubMed Central copy; Wiley paywalled; no other copy hunted). No quantitative claim here rests on it. |
| Dunbrack neighbour-dependent distributions (Ting *et al.* 2010) | would turn the two-valued answer into a twenty-one-valued one | **NOT-OPENED** — no public download path; the licence page is a contact form, and we do not submit forms. **One-line decision for Amit; the highest-value unblock in Track 1.** |

**Nothing here is an observed structure.** Every phi, psi, pLDDT and RSA is computed from an
AlphaFold **predicted** model, and `structure_is_predicted` is asserted true on every row used
(A5). The contours are from experimental crystallography; our angles are not; the two are never
mixed in one column.

---

## What it cannot say

The full list is in the module as `WHAT_IT_CANNOT_SAY` and prints with
`--cannot-say`. The fifteen items in short:

1. Predicted, never observed. 2. **It cannot tell the six glycine-loss substitutions apart** —
the general contour pools all non-Gly/Pro/pre-Pro/Ile/Val residues into one density, so G→S,
G→K, G→R, G→N, G→E and G→D get the *same* call at the same position (2,145 of 2,535 table keys
have one call across all sixteen installable residues; 390 have two; in all 390 the dissenter is
isoleucine). 3. G→E and G→D's zero fatal calls are **sample size** (18 and 4 distinct positions
against a 12.6% base rate; binomial 8.9% and 58%). 4. **It cannot say the backbone stays where
it is** — the rule asks whether the *existing* phi/psi suits the *new* residue, and a real
protein relaxes, so an outlier means "this position cannot stay as it is", not "the protein is
destroyed". 5. It cannot predict proline loss. 6. **Nothing at all about proline, glycine,
alanine or valine introduction** — 0 of 19,578 missense rows each; a proline codon is CCN and a
cytosine base editor only destroys cytosines, so it cannot create one. A request for any of the
four raises (A6). 7. No *cis*/*trans* distinction in the contour layer (no omega angle in the
annotation file); the proline layer has omega and still refuses a *cis* call below pLDDT 70.
8. **The pLDDT floor is a burial filter in this dataset** (fraction buried 0.012 / 0.126 / 0.399
/ 0.561 across pLDDT bands 0–50 / 50–70 / 70–90 / 90–100), so a floored rule is *not* orthogonal
to the baseline's RSA feature. 9. The pLDDT calibration is not two independent witnesses —
AlphaFold was trained on the Protein Data Bank and the Top8000 is a filtered subset of it.
10. A missing angle is an abstention, never "tolerated" (2,088 rows). 11. **NF1 and BRCA2 are
blind** and abstain by gene. 12. Rows are not observations. 13. Nothing about conservation
(Track 2), cell line, pathway, essentiality, or whether the edit happened (Track 3; the assay is
one-sided, D-045). 14. Nothing about catalytic loss — 0 of 3,537 measured positions in this panel
touch a UniProt active site (D-015). 15. Nothing about side-chain rotamers, water-mediated
hydrogen bonds, ligands or metals.

---

## How to call it

```
python -P aiscientist/skills/backbone_geometry.py --gene ARNT --position 371 --ref G --alt N
python -P aiscientist/skills/backbone_geometry.py --selftest        # 54 checks
python -P aiscientist/skills/backbone_geometry.py --fixture         # 16 cases
python -P aiscientist/skills/backbone_geometry.py --coverage        # the firing funnel
python -P aiscientist/skills/backbone_geometry.py --cannot-say
python -P aiscientist/skills/adapters/backbone_geometry_adapter.py --selftest
python -P aiscientist/skills/adapters/backbone_geometry_adapter.py --schema
echo '{"changes":[{"gene":"ARNT","position":371,"ref_aa":"G","alt_aa":"N"}]}' \
  | python -P aiscientist/skills/adapters/backbone_geometry_adapter.py
python -P aiscientist/skills/backbone_geometry_score.py
```

In process: `from backbone_geometry import call_change; call_change("ARNT", 371, "G", "N")`.

The contour tables must exist first (3.6 MB, outside the repository because D: has under 4 GB
free): `python aiscientist/track1-firstprinciples/Q1-fetch_contours.py C:\Temp\ffff-track1\rama`.
Set `FFFF_RAMA_DIR` to put them elsewhere. Python standard library only; no network at call time;
no side effects on import.

**Which side of the wall the adapter goes on: the AGENT side**, exactly like
`knowledge/priors/`. It is not mounted inside a scored box. It carries no log fold change, no
fatal label and no guide count — the skill is forbidden to read them (A8) and the adapter's own
selftest greps the serialised response for them — so it cannot leak an answer even if it were
mounted by mistake.

---

## Firing coverage, measured (`--coverage`)

Every cell is **rows / distinct changes / genes**. Rows are not observations: each distinct
change appears about six times, once per editor × cell line, and 80.97% of missense rows rest on
a single guide.

```
  all curated missense                  19578 /  3270 / 47
  glycine loss (G->S/K/R/N/E/D)          3098 /   518 / 45   (15.8% of missense rows)
  proline loss (P->L/F/S)                2646 /   443 / 46   (13.5% of missense rows)
  DECLARED SCOPE (both)                  5744 /   961 / 46   (29.3% of missense rows)

-- the funnel, glycine loss --
   start                                              3098 /   518 / 45
     - gene has no usable predicted structure (NF1, BRCA2)    156 /    26 /  2
     - model residue does not authenticate              36 /     6 /  1
     - no predicted phi/psi                              6 /     1 /  1
     - pLDDT below the floor                          1664 /   279 / 30
       -> remaining                                   1236 /   206 / 40

-- the three-valued call, over ALL curated missense --
   fatal_by_physics                174 /    29 / 17
   physics_has_nothing_to_say    18642 /  3114 / 47
   tolerated_by_physics            762 /   127 / 36
```

The brief's "9 of 28 types, 5,744 of 19,578 rows (29.3%)" is reproduced exactly, and it is the
count **before** the pLDDT floor. `fatal_by_physics` fires on **174 rows / 29 distinct changes /
17 genes**, of which 156 / 26 / 16 are the high-confidence class where the reference residue's
own conformation is favoured — which reproduces Q1's "alt is outlier at pLDDT ≥ 70" (174/29/17)
and "ref favoured → alt outlier at pLDDT ≥ 70" (156/26/16) rows exactly, from an independent
implementation. All 174 are glycine loss; the proline layer has no fatal branch.

**One measured addition to the brief, because it is a real finding.** The same contour comparison
is also non-degenerate on three further types through the isoleucine/valine plot — T→I (1,817
rows / 303 changes / 43 genes), V→M (647 / 108 / 31) and M→I (456 / 76 / 28) — when residue i+1
is not a proline. They are **off by default** (`include_ileval=False`) because no queen
researched them, and the flag exists so the choice is visible rather than silent. Conversely, 16
of the 28 observed types put both residues on the *same* plot, so the two densities are
arithmetically one number; those abstain with that reason stated, which is why abstention is the
majority answer rather than an evasion.

---

## Score

**There is no validation-box score, and the reason is mechanical, not an excuse:** `ffff-val`
does not exist. The scorer checks for it by looking (`starter/sandboxes/ffff-val` and
`sandboxes/ffff-val`, neither present) and says so in its first line of output. Building it is
the top blocker in `BACKLOG.md`.

What was run instead is a **provisional held-out-gene score**: the panel-wide curated files with
`ffff-proto5`'s three held-out target genes removed — BRCA1, HNRNPU and MED12, read from proto5's
**public** `sandbox.json`. **proto5's `private/` was not opened by any file in this skill.**
16,729 rows / 2,794 distinct changes / 44 genes; fatal base rate 2,034 of 16,729 = 12.16%.

| | |
|---|---|
| pooled missense MCC, abstention counted as "not fatal" | **+0.0141** (tp 29, fp 145, fn 2,005, tn 14,550) |
| against the **pooled** ceiling +0.441 (D-030) | 3.2% of achievable |
| against the **measured replicate** ceiling +0.7578 (D-057, be4→be3 in A375, n=3,256) | 1.9% of achievable |
| the physics baseline, for scale | +0.091 mean missense MCC at the 5-fatal / 20-total gate (D-030, D-038) |

**That is a negative result and it is the deliverable.** Both queens predicted it: Q1 declined
to score at all and said the 26-distinct-change basis was thin; Q2 wrote that "the honest
expected contribution of this question to the +0.091 bar is zero or negative". Four controls say
why, and each one is a separate measurement:

| control | result |
|---|---|
| **the two directions are indistinguishable** | `fatal_by_physics` fatal rate 16.67% (29 of 174), lift 1.37×; `tolerated_by_physics` fatal rate **16.81%** (118 of 702), lift 1.38×. A rule whose "fatal" and "tolerated" classes carry the same fatal rate has sorted nothing. This is the decisive finding. |
| **within gene** (D-204, the only composition-free test) | the fired side is the more fatal side in **6 genes** and the less fatal side in **11**. Q2's zeta axis died at 6 against 8. |
| **substitution type** | the whole lift is **one type**: G→K 41.67% fatal (20 of 48 rows, 8 changes, 6 genes) against 13.06% unfired. G→N runs backwards (8.33% fired against 18.92% unfired) and so does G→S (3.03% against 3.98%). Q1 established the rule is residue-**blind** within glycine loss, so a per-type difference *cannot* be chemistry — it can only be which positions the guides reached. The lift is position-set composition. |
| **pLDDT × RSA matched null** (F9) | fired 16.67% against a pLDDT-band × RSA-quartile matched comparison at 14.37%, ratio **1.16×**, down from 1.37×. Most of the modest lift is burial and confidence, which the baseline already has. |
| **guide count** | 1.32× on single-guide rows and 1.65× on rows with two or more guides — the one control it does *not* fail, but the ≥2-guide cell is **5 distinct changes**, so it is a failure to refute rather than a pass. |
| per cell line | consistent across all six (editor, cell line) pairs, which is worth **nothing**: all six measure the same 29 distinct changes. Five readings of one position set is one reading (D-034). |

### Two decisions this scoring settles, which the specs left open

1. **Where `STRAINED_BY_GEOMETRY` collapses: to abstain, not to fatal.** Q1-SPEC handed the
   worker a fourth value (`ref favoured → alt allowed`, 300 rows at pLDDT ≥ 70) and told the
   combiner to choose. Measured with `--strained fatal`: the fatal class grows to 450 rows / 75
   changes / 29 genes and its fatal rate **falls to 9.78%, a lift of 0.80×** — below the base
   rate — the matched-null ratio falls to 0.90×, and within-gene goes to 7 higher against 21
   lower. The strained class is *anti*-correlated with lethality here. Default
   `strained_collapse="abstain"` stands, and the parameter is kept so the next person can
   re-measure rather than inherit.
2. **Q2's tolerated branch stays OFF, but for a different reason than Q2 gave.** Q2 shipped it
   off because its fatal rate was 16.09% against an 8.77% proline base rate — "wrong in the
   direction it claims". Measured four ways, against the **proline** base rate on each row set:

   | row set | branch | fatal rate | base rate | lift |
   |---|---|---|---|---|
   | Q2's conditions exactly (whole panel, no gene withdrawal) | 174 rows / 28 positions / 16 genes | 16.09% | 8.77% | **1.84×** |
   | whole panel, gene withdrawal ON (the skill's default) | 156 / 25 / 15 | 12.18% | 8.77% | 1.39× |
   | held-out split, gene withdrawal ON | 138 / 22 / 13 | 9.42% | 8.91% | **1.06×** |
   | held-out split, no gene withdrawal | 156 / 25 / 14 | 14.10% | 8.91% | 1.58× |

   The first row reproduces Q2's number exactly. The rest show that **about half of the branch's
   apparent wrongness was three NF1 positions inside a withdrawn 593-residue isoform model**, and
   the remainder was the three genes that are now the test box. On the honest split the branch is
   not wrong; it is **uninformative** — 1.06× on 22 positions. The decision does not change, and
   the new reason is better: a lift that moves 1.84 → 1.39 → 1.06 across two row-set choices
   nobody registered in advance is a number fitting the row set.

### One bug the fixture caught, worth recording

Q2's section 2.2 gates proline rows on a **per-row** authentication check, which passes four NF1
proline positions (24 rows) because the model residue there happens to match — while Q2's
section 8 recommends withdrawing NF1's structural columns **project-wide**, since the model on
file is `AF-P21359-5-F1`, a 593-residue isoform, and 19 other positions carry another residue's
geometry. The fixture put an NF1 row through the tolerated branch, which is how it surfaced. The
skill now applies a gene-level withdrawal first (`apply_gene_withdrawal=True`, 210 rows / 35
positions), and the selftest asserts **both** tallies: Q2's published branch counts with the gate
off (198/33, 1,465/223, 809/129, 174/28 — all four exact) and the reduced counts with it on.
**3 of Q2's 28 tolerated-branch positions (10.7%) rested on NF1's withdrawn model.**

### What the score does not cover

The contour layer is genuinely label-blind — Q1 read no log fold change and the contours and
thresholds were fixed by the Richardson laboratory and by cctbx before this project existed. The
**proline layer is not**: Q2's design decisions came from looking at fatal rates on this panel,
so its contribution here is in-sample and its true out-of-sample contribution is at best zero.
The split is by **gene**, not by box, so it shares every panel-level choice a real validation box
would not. And the label is one-sided (D-045: a near-zero log fold change is ambiguous between
tolerated and never edited, at an editing-failure rate of roughly a third), while D-057 measured
that **about a third of this box's fatal labels would flip** if the experiment were rerun with a
different editor (fatal replication 64.8% over 3,256 A375 changes) — so a rule that disagrees
with a label is sometimes right while the label is wrong, in both directions.

### The recommendation, in one line

**Ship it as an abstention-and-reason tool, not as a scorer.** Its value to the agent is that it
abstains honestly on 95.2% of rows, names the geometry in words on the rest, and is independent
of every experiment the agent can run — not that it predicts. Do not sum its output into a score
with the baseline's features: at pLDDT ≥ 70 its fired class is 46–62% buried against 30% for all
missense, so a naive sum double-counts burial.

---

## Tests actually run, 2026-12-02

```
$ python -P aiscientist/skills/backbone_geometry.py --selftest
  ... A1 six checksums verified; F1 bins present for all six tables (27151 / 29072 / 6510 /
      9276 / 17410 / 21272 of 32400); F2 six bin centres; F3 five precedence cases;
      F4 all six favoured areas to within 0.15 percentage points of Q1's; F5 five contour
      densities (0.992821 / 0.145875 / 0.00205041 / 0.53499 / 0.000324969); A4 four
      sequence ids; A6 four refusals; A2 numbering raise; A7 / A8 forbidden inputs;
      ARNT 371 reproduces Q1's row exactly; F10 no-geometry abstains; the same-plot gate;
      Q2's four branch counts exact; the gene-withdrawal gate; F6 the empty phi band ...
ALL CHECKS PASSED (54 of 54)

$ python -P aiscientist/skills/backbone_geometry.py --fixture
FIXTURE PASSED: 16 of 16 cases

$ python -P aiscientist/skills/adapters/backbone_geometry_adapter.py --selftest
ADAPTER SELFTEST PASSED (17 of 17)

$ python -P aiscientist/skills/backbone_geometry.py --gene ARNT --position 371 --ref G --alt N
ARNT G371N   (in the declared scope)
CALL        : FATAL_BY_PHYSICS   (confidence: high, from the contour layer)
REASON      : positive-phi glycine: phi +89, psi +18. Glycine is favoured here (density
              0.5293) and N is an outlier by a factor of 1195 in density, because the beta
              carbon glycine does not have would collide with its own backbone at this rotation
GEOMETRY    : phi +89.4  psi +18.0  pLDDT 91.4  RSA 0.0232  [AlphaFold PREDICTED model]
CONTOURS    : G on the glycine plot -> F (0.5293); N on the general plot -> O (0.0004427)
```

Two checks in that list caught real defects during the build, which is the only reason to
believe the rest: the A7 self-grep failed on its own source until the needle was assembled at
run time, and the fixture surfaced the NF1 gene-withdrawal leak above.

**What the 54 checks do NOT cover.** They verify that this implementation reproduces Q1's and
Q2's measurements and the contour tables' own structure. They do **not** verify that the
contours are the right density for these proteins, that AlphaFold's angles resemble any
experimental structure of these 47 proteins (they are predicted, every one), that the
rigid-backbone assumption holds, or that the rule predicts anything — the scorer answers that
last question, and the answer is no.

**Open item for Amit, one line.** The Dunbrack laboratory's neighbour-dependent Ramachandran
distributions (`NDRD_TCBIG.txt`, CC BY 4.0) would turn this skill's two-valued answer into a
twenty-one-valued one — a separate density per central residue type, which is exactly the
per-substitution resolution the brief asked for and this source cannot give. There is no public
download path; the licence page is a contact form, and no agent here submits a form or acts on
Amit's behalf. Tagged **NOT-OPENED**. It is the highest-value unblock in Track 1.
