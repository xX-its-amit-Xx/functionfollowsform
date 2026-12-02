# `physics_verdict` — Track 1's scored tool

Worker deliverable, 2026-12-02. Files: `physics_verdict.py` (the skill),
`physics_verdict_adapter.py` (the harness entry point), `physics_verdict_score.py`
(the scorer), `physics_verdict_cases.json` (12 regression cases),
`physics_verdict_score.json` (every number below, with its sweep).

**The headline, before anything else.** It beats the bar, and the win is not the physics.
Mean missense Matthews correlation coefficient **+0.1117** against a same-groups
chemistry baseline of **+0.0985** at the 5-fatal / 20-total gate, on the 44 panel genes
that are not test targets: **+0.0132**. Of that, **+0.0134 is the abstention channel and
−0.0002 is the geometry** — the Ramachandran, salt-bridge and helix terms are worth
nothing once the chemistry is already in the model. And on the three held-out test
proteins the tool scores **−0.0433 BELOW** the same baseline. Two of the three
pre-registered falsifiers fired. All of that is below, with the measures.

---

## Words spelled out, because this page is read alone

- **Missense change** — one amino acid swapped for a different one in a protein chain.
  An **amino acid** is one link of that chain: identical *backbone* (nitrogen – central
  carbon – carbonyl carbon) in all twenty, a different *side chain* hanging off the
  central carbon.
- **CBE, cytosine base editor** — a DNA-targeting protein fused to an enzyme that strips
  the amine group off carbon 4 of a cytosine base, turning it into uracil, which the
  cell's replication machinery reads as thymine. So a CBE makes C-to-T changes and
  nothing else. That one chemical fact is why 354 of the 380 possible substitutions are
  outside this assay forever.
- **LFC, log fold change** — how much a cell population carrying one change shrank or
  grew over the screen, on a doubling scale. Strongly negative means those cells died.
  **This tool never reads one.**
- **MCC, Matthews correlation coefficient** — a score for a yes/no prediction computed
  from all four cells of the confusion table (true and false positives and negatives).
  It sits near zero for *any* constant answer, which is why accuracy is never quoted
  here: "nothing is fatal" scores 88% accuracy and discovers nothing.
- **RSA, relative solvent accessibility** — the fraction of a residue's surface still
  touching water once the protein has folded. Below 0.25 this project calls it *buried*.
- **pLDDT, predicted local distance difference test** — AlphaFold's own 0–100 confidence
  in each residue of a **predicted** structure. Below 70 the local geometry is not usable
  (D-020).
- **phi / psi** — the two rotations the backbone can make at one residue: phi about the
  nitrogen-to-central-carbon bond, psi about the central-carbon-to-carbonyl bond. A
  **Ramachandran plot** is the map of which phi/psi pairs real proteins actually occupy;
  most of the map is forbidden because two backbone atoms would have to share a space.
- **Beta carbon (Cβ)** — the first carbon of the side chain. Every amino acid has one
  **except glycine**, whose whole side chain is a single hydrogen atom. That missing atom
  is why glycine can sit where nothing else can, and it is the mechanism behind the
  skill's sharpest term.
- **Salt bridge** — an attraction between two oppositely charged side-chain groups a few
  angstroms apart. A **glutamate** ends in a carboxylate (net −1); a **lysine** ends in an
  ammonium group (net +1).
- **Gate** — a (gene, editor, cell line) group is scored only if it has at least 5 fatal
  changes and at least 20 changes in total. The gate is quoted with every number because
  the same baseline reads 0.057 / 0.091 / 0.097 / 0.075 across gate settings (D-038).

---

## What it does

Given a gene, a residue number, the reference amino acid and the new one, it returns one
of four words plus the reason chain and every input it used:

| verdict | what it means |
|---|---|
| `FATAL_BY_PHYSICS` | the terms sum at or above the cut. A prediction, never an observation. |
| `TOLERATED_BY_PHYSICS` | the terms do not reach the cut. **Not** evidence of tolerance: the assay cannot tell tolerated from never-edited (D-045). |
| `UNDETERMINED` | physics has nothing trustworthy to say here, and the reasons say why. Counted as a negative call, so it cannot consume the agent's budget of fatal calls. |
| `UNFALSIFIABLE_REGION` | a CBE cannot make this substitution at all, so no experiment in this assay could ever check the answer. Declared, not guessed, and not scored. |

**The mechanism of each term, down to the atoms.** The chemistry block reproduces
`features/baseline.py` exactly, so that "what did geometry add" is answerable by
subtraction: bulk shoved into a packed core has nowhere to go, so the backbone must move;
a charge reversal turns an attraction into a repulsion; a greasy side chain on a wet
surface is a sticky patch that binds the wrong thing; a polar group forced into the oily
core must pay the energy price of having its water shell stripped off. On top of that,
four geometry terms:

- **Ramachandran outlier** (+1.0) — the predicted backbone shape at this position is one
  the replacement residue essentially never adopts in real structures, because its beta
  carbon would have to occupy space the backbone already fills. Fires only above pLDDT 70.
  Example from the fixtures: ARNT 371 glycine→asparagine at phi +89°, psi +18°, pLDDT 91.4
  — favoured for glycine (density 0.53), outlier for asparagine (density 4.4 × 10⁻⁴).
- **Ramachandran downgrade** (+0.3) — favoured for the old residue, merely *allowed* for
  the new one: strained rather than forbidden.
- **Salt bridge reversed into repulsion** (+1.0) — the reference side chain's charged
  group sits within 4 Å of an opposite charge, and the replacement carries the *same* sign
  as that partner. The attraction becomes a repulsion in a pocket with no water to screen
  it. Water has a dielectric constant near 80 because its molecules rotate to cancel a
  nearby ion's field; a protein core is nearer 4–10, so the same pair of charges interacts
  roughly ten times more strongly when buried. That is why the term is restricted to
  buried positions.
- **Experimental helix interior** (+0.6) — the position sits at least 2 residues from
  either end of a helix **observed** in a real structure (UniProt evidence ECO:0007829,
  from the Protein Data Bank), at least 6 residues long. A helix interior has no slack.

**Two terms it refuses to carry, each with the number that killed it.** Proline-loss
subdivision (Q2): the five-class split is real as geometry and does not separate fatal
from tolerated — its best class owes all of its 16.1% fatal rate to P→F rows, and P→F is
the most fatal substitution everywhere (13.9% against 4.0% for P→S). Beta-branch
introduction (Q3): increment +0.0024 MCC in gene-split 5-fold cross-validation, and the
apparent enrichment rests on two protein changes (TFRC M436I, BAX M20I). Both are carried
as reason strings at **weight 0.0**, so a reader sees that they were built and refused.

---

## What it is grounded in

**No perturbation data whatsoever**, which is the point: its score is out-of-sample on
every box, including the test box. Its inputs are the standard genetic code; side-chain
charge, volume and hydropathy; AlphaFold **predicted** structures (RSA, pLDDT, phi, psi —
labelled predicted every time); the Richardson laboratory Top8000 Ramachandran densities
(Williams *et al.* 2018, *Protein Science* 27:293–315, read PART, via Q1 which read the
six data tables FULL); a Kabsch–Sander backbone hydrogen-bond assignment **implemented**
from the DSSP paper over 46 predicted models, because there is no DSSP binary on this
machine (via Q2); UniProt **experimental** helix annotations (via Q3); charged-partner
geometry measured in the predicted models (via Q4); MobiDB-lite plus curated disorder and
the numbering witnesses (via Q5).

**How S1 and S2 are actually merged, because the honest answer is not the obvious one.**
The king's plan named `backbone_geometry.py` (S1) and `sidechain_environment.py` (S2).
Both landed from sibling workers *while this file was being written and scored*, so this
file does not import them: it applies the same queens' rules directly from their
row-level tables, and S2 in any case needs the 47 predicted structure files on disk,
which a scoring pass over 19,578 rows cannot depend on.

That turned out to be worth more than an import would have been. S1 reads the six
Richardson contour tables itself; this file reads Q1's already-joined row table. So they
are **two independent implementations of the same contour lookup**, and
`--cross-check-s1` measures it:

```
$ python -P aiscientist/skills/physics_verdict.py --cross-check-s1 400
 "n": 400, "geometry_agree": 400, "geometry_disagree": 0, "geometry_agreement": 1.0
```

**400 of 400.** Two implementations, one answer, which is the only kind of agreement that
counts (D-034) — with the caveat the check prints itself: **both sides read the same
predicted phi and psi**, so this corroborates the lookup and the thresholds, *not* the
angles. The same run reports 44% agreement on *abstaining*, and that number is **not** a
contradiction: S1 abstains when it has no geometry to judge, while this file also abstains
on disorder, on pLDDT below 70 and on the numbering witnesses. They abstain on different
questions, so it is a coverage difference, and the tool says so in its own output rather
than leaving a reader to misread it.

**One mechanical guard, because a shifted residue number returns a confident wrong
answer.** Four genes are not UniProt canonical — BRCA1 is P38398-7, HNRNPU Q00839-2, NF1
P21359-2, PELP1 ENSP00000301396 (D-300) — and the skill refuses to start if the screen's
sequence identifiers disagree. Q5 measured the damage this prevents: of 2,634 rows in
those four genes, **384 disorder calls change** under the shifted lookup. The self-test
corrupts one accession on purpose and checks that the guard fires.

---

## What it cannot say

- **Which cell line.** Essentiality is a property of the cell, not the molecule (D-016).
  There is no cell-line input; the answer is identical for all five lines.
- **Whether the edit occurred.** The assay is one-sided (D-045): a near-zero LFC is
  ambiguous between tolerated and never-edited, at an editing-failure rate of roughly a
  third. Every `TOLERATED_BY_PHYSICS` is therefore a statement about chemistry, not about
  a measured outcome.
- **Whether the residue is conserved** (Track 2), or anything about pathway position,
  partner essentiality or how a broken protein kills a cell (Track 3).
- **Anything about 354 of 380 substitutions.** Our CBEs reach 26. Charge flips exist
  solely as E→K. Proline is never introduced: 0 of 19,578 missense rows, because a proline
  codon is CCN and a C-to-T editor cannot create a cytosine (D-015 and its addendum,
  D-306). "Catalytic loss" is untestable here too: 0 of 3,537 measured positions touch a
  UniProt active site (D-020).
- **Anything residue-specific for 15 of the 16 installable residues at the Ramachandran
  layer.** The reference contours pool all non-Gly/Pro/pre-Pro/Ile/Val residues into one
  density, so the geometry verdict is the same for C, D, E, F, H, K, L, M, N, Q, R, S, T,
  W and Y at a given position. Only isoleucine can differ. Every response carries
  `rama_residue_specific: false`.
- **Side-chain accuracy.** pLDDT is a **backbone** confidence. A predicted side chain's
  rotamer is the least reliable part of a predicted model, and the salt-bridge term leans
  on exactly that.

---

## How to call it

```bash
# the skill
python -P aiscientist/skills/physics_verdict.py --self-test
python -P aiscientist/skills/physics_verdict.py --change CUL3:265:E:K

# the harness adapter: a list of changes in, a list of verdicts out
echo '[{"gene":"CUL3","position":265,"ref_aa":"E","alt_aa":"K"}]' \
  | python -P aiscientist/skills/physics_verdict_adapter.py
python -P aiscientist/skills/physics_verdict_adapter.py --tool-spec
python -P aiscientist/skills/physics_verdict_adapter.py --self-test

# in process
from physics_verdict_adapter import call, TOOL_SPEC
call({"changes": [{"gene": "CUL3", "position": 265, "alt_aa": "K"}]})

# the score
python -P aiscientist/skills/physics_verdict_score.py            # validation only
python -P aiscientist/skills/physics_verdict_score.py --with-test  # the single test read
```

`ref_aa` is optional; when given it is checked against two independent numbering
witnesses (the screen's own sequence and the feature table) and a disagreement returns
`UNDETERMINED` rather than an answer. Every response envelope carries
`meta.what_it_cannot_say` and **both scores**, so the sandbox's agent can weigh the tool
instead of trusting it.

---

## The score

**The measure, stated once and attached to every number.** Mean of per-(gene, base
editor, cell line) **missense** MCC over groups passing the 5-fatal / 20-total gate, at
the equal-budget operating point (the score is cut so the number of changes called fatal
equals the number actually fatal, so nothing wins by being trigger-happy). Fatal = mean
LFC below that editor and cell line's own cut, the 5th percentile of its non-targeting
control guides. **Missense only, never pooled with stop-gains** (D-023). Abstained rows
stay in the denominator, are predicted negative, and cannot consume budget.

**The validation set is a surrogate.** `ffff-val` does not exist — it is the backlog's top
blocker — so the validation set is the **44 panel genes that are not test-box targets**,
and the test number is the **three test-box target proteins**, computed from our own
curated rows. The box was never run and its `private/` was never opened.

| | baseline (chemistry, no abstention) | this skill | delta | groups |
|---|---|---|---|---|
| **validation** (44 genes) | **+0.0985** | **+0.1117** | **+0.0132** | 93 |
| **test** (3 held-out proteins) | **+0.1062** | **+0.0629** | **−0.0433** | 18 |

+0.1117 is **25.3%** of the +0.441 **pooled** ceiling (D-030) and **14.7%** of the
+0.7578 ceiling measured from a true replicate (D-057). Coverage: the skill speaks on
50.1% of validation rows (8,380 of 16,729) and 34.5% of test rows.

**Where the gain comes from, and it is not where the plan said.**

| configuration (validation, same 93 groups) | mean missense MCC |
|---|---|
| chemistry only, no abstention — **the bar** | +0.0985 |
| chemistry + abstention, **geometry weights zeroed** | **+0.1119** |
| chemistry + abstention + geometry (the shipped tool) | +0.1117 |
| geometry alone, chemistry removed | +0.0779 |

**Abstention alone: +0.0134. Geometry at equal abstention: −0.0002.** Knowing when to
say nothing is worth the entire gain; the Ramachandran, salt-bridge and helix terms are
worth nothing on top of four chemistry features.

### A measurement bug caught mid-run, which is part of the result

The first run reported the gain as **+0.0238**. It was wrong, and wrong in the project's
signature way: a group where the skill abstains on *every* row spends no budget, so its
prediction is constant, so its MCC is **undefined** (zero denominator) — and it silently
left the skill's mean while staying in the baseline's. 12 groups dropped out that way, 6
BRCA2 and 6 NFE2L2, for two different reasons worth naming: **all 954 BRCA2 rows carry no
predicted structure model at all**, and **all 282 NFE2L2 rows sit in a region UniProt
curates as experimentally disordered** — so the skill speaks on 0 rows of either. (NF1 and
PELP1 also carry structureless rows: NF1 speaks on 210 of 1,248, PELP1 on none.) The two
means were over 105 and 93 groups. On the **same 93 groups** the baseline
is +0.0985, not +0.0879, and the gain is +0.0132 — **44% of the first number was
composition**. The test box was therefore read twice: once under the broken measure
(delta −0.0433) and once under the fixed one (delta −0.0433, unchanged, because all 18
test groups were defined on both sides). Both reads are recorded with their timestamps,
commands and the reason for the second in **`physics_verdict_test_reads.json`**, so a
second look at the test set is visible rather than hidden (HIERARCHY.md rule 3). No
weight, threshold or abstention rule was changed after a test number was seen, and the
frozen configuration is written into that ledger. `undefined` is never reported as `0`
(D-021).

### The three pre-registered falsifiers: two fired

| falsifier | result | verdict |
|---|---|---|
| **F1** — if the gain is confined to rows below pLDDT 70 it is a structure-prediction artefact, not physics | with abstention off, geometry is **worse** in both tiers: pLDDT ≥ 70 delta **−0.0084** (8,830 rows, 70 groups), pLDDT < 70 delta **−0.0188** (7,899 rows, 35 groups) | **FIRED, in an unexpected direction.** The geometry does not help anywhere, so there is no gain to be an artefact of. |
| **F2** — if the gain disappears when the baseline's four features are in the model, the term is redundant however elegant | increment from geometry at equal abstention **−0.0002** | **FIRED.** The geometry is redundant with burial, bulk and charge. |
| **F3** — if the gain survives pooled but not within gene, it is gene reputation | within-group delta **+0.0132**; **pooled delta −0.0475**. 27 groups improved, 19 worsened, 47 unchanged; 12 genes improved, 10 worsened | **did not fire.** The gain is within-gene and the pooled number is *worse*, which is the opposite of the gene-reputation signature (D-013, D-023). |

### Stratified by substitution type, so a gain cannot hide in one class

Each stratum pools genes, so a gene effect can hide there; `genes` is printed for that
reason. Gate as above.

| substitution | rows | fatal | genes | baseline | skill | delta |
|---|---|---|---|---|---|---|
| V→I | 1,188 | 113 | 36 | −0.0856 | −0.0073 | **+0.0782** |
| L→F | 768 | 144 | 34 | −0.0598 | +0.0171 | **+0.0769** |
| V→M | 569 | 49 | 28 | −0.0942 | −0.0049 | **+0.0893** |
| G→K | 745 | 111 | 35 | +0.0472 | +0.1002 | +0.0529 |
| T→I | 1,577 | 239 | 40 | −0.0997 | −0.0603 | +0.0395 |
| E→K | 1,777 | 256 | 39 | +0.0736 | +0.1101 | +0.0365 |
| P→L | 1,201 | 92 | 36 | −0.0830 | −0.0830 | 0.0000 |
| S→F | 894 | 134 | 33 | +0.0870 | +0.0870 | 0.0000 |
| D→N | 1,266 | 199 | 37 | +0.0997 | +0.0222 | **−0.0775** |
| **G→S** | 1,020 | 40 | 35 | +0.2194 | −0.0408 | **−0.2602** |

The G→S collapse is the single worst number in this file and it is the most instructive.
Glycine loss is the class the whole Ramachandran term was built for, and abstaining on
low-confidence glycine positions **destroys** a baseline score of +0.2194. Glycine loss at
positive phi has mean pLDDT 58.5, so the abstention channel silences most of the class —
and the baseline was doing something real there that this tool throws away.

### Per gene, with each gene's fatal-call count beside it (D-308)

22 validation genes clear the gate. Best and worst, fatal-call counts in the same row,
because YAP1 once scored +0.586 off 3 fatal calls and was withdrawn:

| gene | scorable groups | rows | fatal calls | baseline | skill | delta |
|---|---|---|---|---|---|---|
| SOX10 | 1 | 64 | **7** | +0.1980 | +0.6792 | **+0.4812** — read with its 7 fatal calls, i.e. do not read it |
| ARNT | 6 | 612 | 46 | −0.0446 | +0.0239 | +0.0685 |
| FBXO42 | 6 | 684 | 78 | +0.1877 | +0.2426 | +0.0549 |
| KPNB1 | 6 | 420 | 109 | +0.0783 | +0.1332 | +0.0549 |
| CUL3 | 6 | 270 | 92 | +0.2489 | +0.1794 | −0.0694 |
| BAX | 1 | 29 | **5** | +0.0333 | −0.2083 | −0.2417 — 5 fatal calls, equally unreadable |
| BRCA2, NFE2L2 | 6 each | 954 / 282 | 368 / 68 | +0.0598 / −0.0485 | **undefined** | the skill abstains on every row |

Per test protein: BRCA1 6 groups, delta −0.0026 to −0.1563 (every group worse); HNRNPU
6 groups, three unchanged and three worse (worst −0.1961 on 12 fatal calls); MED12 6
groups, three unchanged, one better (+0.0397) and two worse (−0.0363, −0.0440).

### The sweeps, published with the numbers (D-038)

pLDDT floor 0 / 50 / 70 / 90 → +0.1086 / +0.1098 / **+0.1117** / +0.0864 (coverage 0.653
/ 0.551 / 0.501 / 0.347). Abstention variants: none +0.1001 (coverage 1.000), pLDDT only
+0.0927, **pLDDT + disorder +0.1117 (chosen)**, pLDDT + disorder + rule-class +0.1158 at
coverage 0.358. Geometry weight multiplier ×0 / ×0.5 / ×1 / ×2 → +0.1119 / +0.1167 /
+0.1117 / +0.1289. **That multiplier curve is non-monotonic, which is the signature of
noise, not signal, so no multiplier was chosen from it** — the shipped weights are the
ones written down from the mechanism before any score was computed.

### What these numbers do NOT cover

- **The box's own label.** `ffff-proto5` stage 1 is three-valued (0 tolerated, 1 fatal, 2
  undetermined, D-045); this scorer uses the binary control-derived cut. The two numbers
  are not interchangeable, and no ceiling has been measured for the three-valued label.
- **Editing failure.** Every negative label here is contaminated at a rate of roughly a
  third, so the baseline and the skill are both being scored against a noisy truth.
- **Guide depth.** 81% of panel rows rest on a single guide, and "fatal if and only if one
  guide" alone scores MCC +0.8662 on proto5's scorable rows (D-051). A row-level filter on
  guide count was run as a sensitivity and left only **4 scorable groups**, which is not a
  measurement; Track 3's probably-edited mask does not exist yet, so the agenda's
  "report it twice" is **not satisfied** and is named here rather than faked.
- **Independence.** One distinct change appears in up to five cell lines, so rows are not
  independent and no confidence interval is quoted. With 93 groups and deltas of this
  size, +0.0132 is not distinguishable from noise by any test this data supports.
- **The other 43 genes' isoform choice.** The accession guard checks the four known
  non-canonical genes plus an `is_canonical` flag; it does not re-derive the isoform.

---

## The test I ran

```
$ python -P aiscientist/skills/physics_verdict.py --self-test
accession check PASSED for BRCA1, HNRNPU, NF1, PELP1 - it does NOT check the other 43
genes' isoform choice beyond is_canonical
ok    ARNT       371 G->N   FATAL_BY_PHYSICS       score 2.700   glycine-only backbone ...
ok    CD33       207 G->S   TOLERATED_BY_PHYSICS   score 0.000   the case the positive-phi proxy gets WRONG ...
ok    BAX        192 G->S   UNDETERMINED           score 0.000   NO_GEOMETRY row: pLDDT 66.0 ...
ok    BCL2L1     179 E->K   FATAL_BY_PHYSICS       score 2.003   pre-proline row ...
ok    CUL3       265 E->K   FATAL_BY_PHYSICS       score 3.603   the full chain ...
ok    ARNT       110 T->I   TOLERATED_BY_PHYSICS   score 1.200   experimental helix interior but EXPOSED ...
ok    ARNT       117 P->F   TOLERATED_BY_PHYSICS   score 0.000   proline loss, weight 0.0 by refusal ...
ok    BRCA1       51 L->F   TOLERATED_BY_PHYSICS   score 0.387   non-canonical gene 1 of 4 ...
ok    BRCA1       51 L->P   UNFALSIFIABLE_REGION   score None    L->P needs T->C, which a CBE cannot do ...
ok    HNRNPU       6 V->I   TOLERATED_BY_PHYSICS   score 0.000   non-canonical gene 2 of 4 ...
ok    NF1          6 P->L   TOLERATED_BY_PHYSICS   score 0.000   non-canonical gene 3 of 4 ...
ok    PELP1       10 V->I   UNDETERMINED           score 0.000   non-canonical gene 4 of 4 ...
ok    the D-300 accession guard fires on the canonical BRCA1 accession

0 case(s) failed of 13
```

```
$ python -P aiscientist/skills/physics_verdict_adapter.py --self-test
CUL3        265    K   FATAL_BY_PHYSICS       score 3.603   conf high           chem_buried_bulk
CD33        207    S   TOLERATED_BY_PHYSICS   score 0.000   conf low            -
BAX         192    S   UNDETERMINED           score 0.000   conf none           abstained
BRCA1       51     P   UNFALSIFIABLE_REGION   score None    conf not_applicable unfalsifiable_region
BRCA1       51     F   UNDETERMINED           score None    conf none           numbering_disagreement
NOT_A_GENE  1      K   UNDETERMINED           score 0.000   conf none           abstained
CUL3        None   K   UNDETERMINED           score None    conf none           adapter_error
None        None   None  UNDETERMINED          score None    conf none           adapter_error

verdict counts: {"FATAL_BY_PHYSICS": 1, "TOLERATED_BY_PHYSICS": 1, "UNDETERMINED": 5,
                 "UNFALSIFIABLE_REGION": 1}
verdicts as expected
envelope carries what_it_cannot_say: True
envelope carries both scores       : 0.1117 0.0629
```

The adapter self-test found two real bugs, both fixed: a non-object entry in the change
list crashed the error path, and a Windows shell's UTF-8 byte-order mark made the stdin
JSON unparseable.

`physics_verdict_score.py` prints the full validation block, both falsifier tables and
every sweep; its output is `physics_verdict_score.json` (the numbers in this page come
from there, nothing retyped by hand except the tables' formatting).

---

## What a reader should do with this

**Use the reason chain and the abstentions; do not trust the ranking.** The tool's one
measured contribution is knowing when to shut up, and that is worth +0.013 MCC — real,
small, and not distinguishable from noise at 93 groups. Its geometry is redundant and it
loses out of sample. Two things follow for the track:

1. **The abstention channel should be lifted out and offered to the other tracks.** It is
   score-positive, it is independent of which score it wraps, and it costs no perturbation
   data. It is the one piece of Track 1 worth keeping.
2. **The G→S collapse is the next question, not a footnote.** The baseline scores +0.2194
   on 1,020 glycine→serine rows and this tool throws it away by abstaining on
   low-confidence glycine positions. Either the pLDDT floor is wrong for glycine loss
   specifically, or the baseline's +0.2194 is itself an artefact of something nobody has
   stratified yet. Both are testable on validation, and the second would be the more
   useful answer.

`ffff-val` remains the blocker: every number on this page is a surrogate split of one
panel, so "validation" and "test" here differ by protein identity and nothing else.
