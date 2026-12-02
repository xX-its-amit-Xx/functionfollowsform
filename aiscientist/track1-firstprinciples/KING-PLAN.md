# Track 1 — Data-agnostic first principles: the king's plan

King's decision, 2026-12-02. Track 1 owns the molecule in isolation: what chemistry and geometry say
about putting a different amino acid at a position, using **no perturbation data of any kind**. This
file decomposes the track into six queen questions, names three skills, declares one dead end with its
number, and states the single test by which the track passes or fails.

## How the sources behind this file were read, and what is new in it

- `aiscientist/HIERARCHY.md` FULL, `aiscientist/AGENDA.md` FULL (as relayed in the task brief),
  `aiscientist/BACKLOG.md` FULL.
- `DECISIONS.md` PART — entries D-015 and its addendum, D-020, D-023, D-030, D-034, D-038, D-040,
  D-045, D-051, D-053, D-300, D-306, D-308. Not the other 81.
- `features/annotate.py` PART (lines 130–275, the structure-annotation path) FULL for lines 160–175.
- `features/residue_features.csv` and `features/residue_annotation.csv` FULL, by computation.
- `analysis/codon_reach.py` — **run**, output read FULL.
- **No external record was opened in this unit.** Every number below that is not carried from a
  `DECISIONS.md` entry is **COMPUTED by me in this unit** from our own curated files, with its measure
  stated. Scripts: `aiscientist/track1-firstprinciples/scripts/` (copies of the three counting scripts
  used; they read the two CSVs and write nothing).

**Words used here, plain first, because a document is read alone.**
A *missense change* swaps one amino acid for another; a *stop-gain* cuts the protein short.
*Log fold change* (LFC) is how much a cell population carrying a change shrank or grew over the screen,
on a doubling scale. *Matthews correlation coefficient* (MCC) scores a yes/no prediction using all four
cells of the confusion matrix, so it sits near zero for any constant answer — which is why we never
quote accuracy. *Relative solvent accessibility* (RSA) is the fraction of a residue's surface still
touching water once the protein is folded; below 0.25 we call it buried. *pLDDT* is AlphaFold's own
per-residue confidence in a **predicted** structure, 0 to 100. *Phi* and *psi* are the two rotations
the protein backbone can make at each residue: phi about the bond from the backbone nitrogen to the
central carbon, psi about the bond from that central carbon to the carbonyl carbon. A *Ramachandran
plot* is the map of which phi/psi pairs are sterically possible. *DSSP* (Define Secondary Structure of
Proteins) is the standard program that assigns helices and strands from a structure by finding backbone
hydrogen bonds. *Cytosine base editor* (CBE) is a DNA-targeting protein fused to an enzyme that strips
the amine group off carbon 4 of cytosine, turning it into uracil, which replication reads as thymine —
so a CBE makes C-to-T changes and nothing else.

---

## Depth one: the plan in one line

The existing baseline is blind to backbone geometry, and backbone geometry is where 48% of our missense
rows live — so Track 1 builds a three-valued geometry term over glycine loss, proline loss and
beta-branch introduction, and declares cavity physics dead at 30 rows.

## Depth two: the plan in a paragraph

The physics baseline reaches mean missense MCC **+0.091** against a measured pooled ceiling of
**+0.441** (D-030, D-023), so reproducing charge, side-chain volume, hydrophobicity and burial is
failure by definition. I measured why the headroom is there, and the reason is structural rather than
statistical: **within every one of the 28 observed missense substitution types, the baseline's three
chemistry features each take exactly one value** — 0 of 28 types have more than one distinct
`charge_delta`, `volume_delta_A3` or `hydropathy_delta`, verified directly. Those features depend only
on which amino acid replaces which, so inside a substitution type the baseline's entire power to
separate a fatal change from a tolerated one is RSA, one number. Backbone geometry is a second,
independent geometric axis, it is already computed for **17,490 of 19,578 missense rows (89.3%)** in
`features/residue_annotation.csv`, and nobody has used it. The three classes it speaks to —
glycine lost (3,098 rows), proline lost (2,646), isoleucine introduced (3,659) — are disjoint and total
**9,403 of 19,578 missense rows (48.0%), 12 of the 28 observed substitution types**. Two candidates
from the brief die on contact with the counts and I kill them here rather than let a queen spend a day
on them: cavity creation fires on **30 rows** and extra charge flips on **0**.

---

## What I measured before planning, because a rule with no rows is not a rule

**The measure for every row count below:** rows of `features/residue_features.csv` where
`is_stop_gain == False` and `alt_aa` is not a stop — **19,578 rows**, each one gene × cell line ×
distinct amino-acid change, covering **3,270 distinct missense changes** across **47 genes** and 5 cell
lines (A375 6,526 rows; HA1E, HAP1, MELJUSO and OVCAR8 3,263 each). **80.97% of these rows rest on a
single guide**, which is why nothing here may be scored without the gate that produced it (D-038).
These are our own curated files, so the figures are COMPUTED, not observed.

### The substitution set, stated more precisely than D-015 addendum states it

| fact | number | measure |
|---|---|---|
| distinct missense substitution types present | **28** | ref→alt pairs over the 19,578 rows |
| reachable by one cytosine edit, from the genetic code | **26** | my own recomputation, which reproduces `analysis/codon_reach.py` exactly |
| observed but **not** single-edit reachable | **3 types, 2,058 rows (10.5%)** | G→K 889, P→F 857, G→N 312 |
| single-edit reachable but **never observed** | **1 type: A→V, 0 of 19,578 rows** | curated missense rows |
| amino acids never introduced | **A, G, P, V (0 rows each)** | reproduces D-306 |

Three things follow, and two of them refine entries we already hold.

1. **The 26 is now double-witnessed.** I recomputed the CBE-reachable set from the standard genetic code
   with my own code and got 26, matching `analysis/codon_reach.py`. Two implementations, one answer —
   which is the only kind of agreement that counts (D-034).
2. **"26 reachable" understates what the screen contains.** G→K is GGN→AAN and P→F is CCN→TTN: each
   needs **two** cytosine edits in the same codon. 2,058 rows (10.5%) are two-edit changes. D-015
   counted the first edit per guide only and said so; this is the complement of that caveat, and it
   matters because G→K (889 rows) is a glycine-loss row and P→F (857) is a proline-loss row — both land
   squarely in Track 1's new territory.
3. **A→V is absent, and the zero is a property of the guide library, not of the editor.** A→V is
   GCN→GTN, a single C-to-T at the second codon position, so CBE chemistry allows it. It appears 0 times
   in 19,578 missense rows. The proximate reason is visible in the same table: alanine appears as the
   reference residue in only **12 of 19,578 rows**. So the screen barely targets alanine codons at all.
   This answers the agenda's queen question 2 in the negative and **corrects the shape of the question**:
   valine is never introduced not because the editor cannot make it, but because this guide library does
   not go there. State it that way or the zero will be misread as chemistry.

### Rule applicability: every candidate from the brief, counted

Disjointness note: glycine and proline are never introduced and isoleucine is never a reference
residue, so the first three classes cannot overlap.

| candidate rule | rows | distinct changes | genes | types of 28 | verdict |
|---|---|---|---|---|---|
| glycine lost (any phi) | 3,098 | 518 | 45 | 6 | **build** |
| glycine lost, predicted phi > 0 | 1,381 | 231 | 37 | 6 | **build — the sharp class** |
| ... and pLDDT ≥ 70 | 552 | 92 | 33 | 6 | the honest subset |
| proline lost (any) | 2,646 | 443 | 46 | 3 | **build** |
| ... and pLDDT ≥ 70 | 983 | 164 | 40 | 3 | the honest subset |
| isoleucine introduced (beta-branched) | 3,659 | 610 | 44 | 3 | **build** |
| threonine introduced | 12 | 2 | 2 | 1 | too few; fold into the above |
| valine introduced | **0** | 0 | 0 | 0 | **impossible in this library** |
| buried charge introduced (alt D/E/K/R, RSA<0.25) | 786 | 131 | 32 | 6 | **build, with a partner check** |
| ... of which E→K buried | 336 | 56 | 23 | 1 | the only charge flip we have |
| **cavity: bulk removed ≥40 Å³ AND buried** | **30** | **5** | **5** | — | **DEAD. Declared, not attempted** |
| buried bulk added ≥40 Å³ | 2,304 | 384 | 41 | — | already the baseline's best feature, 2.15× (D-306) |

**The cavity branch of the brief is dead and I am killing it now.** 30 of 19,578 rows, 5 distinct
changes, 5 genes. The mechanism is the editor again: C-to-T editing on this library overwhelmingly
replaces a small or polar residue with a larger, more hydrophobic one (E→K, T→I, D→N, V→I, P→L, G→S,
S→F all raise volume), so "remove bulk and leave a void" barely exists here. The brief named it as a
candidate; the count refuses it. **This is the clearest instance of the rule the project learned the
hard way: a beautiful rule that fires on 30 of 19,578 rows is not a skill**, and a queen spending a day
on cavity thermodynamics would deliver a paper, not a tool. What survives of the idea is that the 2,304
buried-bulk-added rows are *already* the baseline's strongest feature, so Track 1 must beat them, not
rediscover them.

### The physics checks itself, which is the first reason to trust the phi column

Over the 17,490 missense rows that carry a predicted phi, the fraction of positions with **phi > 0**,
by reference residue:

| residue | phi > 0 | fraction |
|---|---|---|
| **G** glycine | 1,381 / 2,900 | **47.6%** |
| D aspartate | 204 / 1,368 | 14.9% |
| S serine | 227 / 1,753 | 12.9% |
| H histidine | 66 / 540 | 12.2% |
| T threonine | 180 / 1,721 | 10.5% |
| E glutamate | 186 / 1,919 | 9.7% |
| R arginine | 120 / 1,572 | 7.6% |
| L leucine | 42 / 804 | 5.2% |
| V valine | 78 / 1,769 | 4.4% |
| **P** proline | **0 / 2,448** | **0.0%** |

Pure sterics makes exactly two predictions here and both appear. Glycine's side chain is a single
hydrogen atom, so glycine has no **beta carbon** — the first side-chain carbon that every other amino
acid except glycine carries. That absence is what lets glycine sit in the left-handed region near
phi ≈ +60°, where any other residue's beta carbon would collide with its own backbone carbonyl.
Glycine is **3.2 times** more likely to be at positive phi than the next residue in the table. Proline's
side chain loops back and bonds to its own backbone nitrogen, locking phi near −60°, and proline's
positive-phi count is **exactly zero in 2,448 positions**. Aspartate and serine coming next is also the
textbook ordering — short polar side chains tolerate the left-handed region better than long or
beta-branched ones.

**What this check does NOT cover.** It shows the phi column is internally consistent with the physics
AlphaFold was trained toward. It says nothing about whether these particular predicted structures match
any experimental structure of these 47 proteins, and it cannot: these are **predicted** models
(`structure_is_predicted` is true throughout), labelled predicted every time per HIERARCHY.md.

### The three confounds, measured before a queen is dispatched

1. **Positive phi is NOT burial in disguise — it points the other way.** Over the 17,490 rows carrying
   both phi and RSA: phi > 0 rows are **10.9% buried** (n=2,532); phi ≤ 0 rows are **33.2% buried**
   (n=14,958). So the geometry term is genuinely orthogonal to the baseline's burial feature. That is
   the good news and the warning in one number: the term will fire preferentially on **exposed**
   positions, exactly where the burial feature says "tolerated", so a naively summed score can cancel.
   The skill must therefore emit a *reason*, not a scalar to be added.
2. **Predicted-structure confidence is the number-one self-deception risk, and it is already visible.**
   Glycine-lost-at-positive-phi has mean pLDDT **58.5**, against 69.1 for all missense rows and 72.3 for
   isoleucine introduction. D-020 records that structural features are unusable below pLDDT 70. A
   positive phi inside a disordered loop is a **prediction artefact, not physics** — AlphaFold places
   low-confidence regions in whatever conformation the model likes, and a left-handed glycine there means
   nothing. Applying the 70 floor takes the class from 1,381 rows to 552. **The floor must be swept, not
   chosen** (D-038: the most load-bearing constant in this project's history was never varied until it
   collapsed).
3. **It is not a protein-length detector, but it must still be reported per gene.** Glycine-lost-at-
   positive-phi rows have mean protein length **902**, against 1,159 for all missense rows — enriched in
   *shorter* proteins, the opposite direction to D-038's confound, where long proteins accumulated the
   measurable signal. That is reassuring and insufficient: D-038's finding was that *every* per-gene
   criterion in this project turned out to be downstream of length, so every Track 1 number is reported
   pooled **and** per gene, with that gene's fatal-call count beside it (the YAP1 trap, D-308: +0.586
   from 3 fatal calls, withdrawn).

### Chain of custody: one input is already reclassified as hearsay

Lens 2 of the agenda demands a chain-of-custody table with **at least one input found to be a retelling
of another input already in the table**. I have it, from a FULL read of `features/annotate.py` lines
160–175:

> `if -160 <= ph <= -20 and -120 <= ps <= 50: ss = "approx_helix"`
> `elif -180 <= ph <= -40 and (90 <= ps <= 180 or -180 <= ps <= -150): ss = "approx_strand"`
> `else: ss = "approx_other"`

**`approx_secondary_structure` is computed from phi and psi by a two-box rule.** It is therefore not an
independent witness to secondary structure; it is phi and psi wearing a different name, and the file's
own documentation says so (line 26: "Approximated from the backbone dihedral angles phi and psi ...
because no DSSP binary"). **Any "helix propensity" feature keyed on that column and any phi/psi term
would be one witness speaking twice**, which is the exact failure D-034 names. Two consequences:

- **The column's name misleads.** `approx_strand` means the *extended* dihedral basin, which includes
  polyproline II — the left-handed extended conformation prolines genuinely prefer — not a
  hydrogen-bonded beta strand. That is why **1,811 of 2,646 proline-loss rows are labelled
  `approx_strand`**, a figure that would otherwise look like a biological absurdity, since proline is
  rare in real beta strands.
- **An independent witness exists and is unused.** UniProt carries experimentally derived `Helix`,
  `Beta strand` and `Turn` annotations, lifted from real X-ray and NMR structures, and they are already
  in `features/residue_features.csv`. Coverage over the 19,578 missense rows: **any experimental
  secondary structure 6,131 rows (31.3%)** — Helix 3,719, Beta strand 2,076, Turn 336. Agreement with
  the derived column: helix **3,077 / 3,719 = 82.7%**, strand **1,608 / 2,076 = 77.5%**, and **246
  experimental beta strands are called `approx_helix`**. Per class: glycine loss 648 / 3,098, proline
  loss 450 / 2,646, isoleucine introduction 1,362 / 3,659 rows carry an experimental annotation. So a
  secondary-structure rule can be built on **measured** structure for a third of the rows and must be
  reported separately there.

**Two operational facts a queen will otherwise waste time discovering.** `features/cache/*.json` holds
the *derived rows*, not the structure files; each cache file's `log.alphafold.pdb_url` gives the model
URL (for example `https://alphafold.ebi.ac.uk/files/AF-P27540-F1-model_v6.pdb`), so any hydrogen-bond or
side-chain-distance work must re-fetch 47 predicted models. **They go to `C:\Temp\ffff-track1\pdb\`, not
the repository**: D: has 4.0 GB free and C: has 26.4 GB. And there is **no DSSP binary on this machine**
(`mkdssp` and `dssp` both absent); Biopython 1.88 is present, so the Kabsch–Sander backbone
hydrogen-bond energy must be implemented directly or an equivalent found, and that choice is itself a
chain-of-custody entry.

**Resource guard at the time of writing: WARN** (ram_free 24.4 GB / 19%, cpu 46%, 57 Claude processes,
D: 4.0 GB free). Under the standing rule, research work proceeds in reduced mode: one unit at a time,
each saved to disk, guard re-checked between units. Nothing in this plan is heavy — the heaviest item is
fetching 47 predicted structure files, about 100–200 MB, which waits for OK.

---

## The six queen questions

Each one ends in a file, not an essay. Each states what fraction of our 28 observed substitution types
and our 19,578 missense rows its rule can even apply to, because that is the brief's bar.

### Q1 — The Ramachandran term: what can this backbone physically do, and what happens when we take the only residue that can do it away?

**The question.** For each measured position, is the predicted backbone conformation one that only
glycine can occupy? Build the residue-specific allowed-region table and the phi-conditioned
glycine-loss rule, with every constant swept.

**What to curate.** (a) The Ramachandran contour set from the **primary record**, not a textbook or a
review: the Richardson laboratory's density-derived contours, which split into exactly four special
cases — general, glycine, proline, and *pre*-proline (the residue immediately before a proline, whose
allowed region is distorted by the proline ring ahead of it) — plus the separate Ile/Val plot. Read
FULL, cite the paper that established the contours, and record which structure set and resolution
cut-off they came from, because a contour is a density estimate over a particular structure library and
that library is part of the claim. (b) Our own phi and psi, already present for 17,490 of 19,578
missense rows, with pLDDT beside each. (c) For the 6,131 rows with a UniProt experimental secondary
structure, that annotation as the independent check.

**Deliverable.**
- `rama_table.csv` — one row per (reference residue, phi bin, psi bin), giving favoured / allowed /
  outlier for that residue and for each of the 16 amino acids our editors actually introduce. The
  second half is the whole point: the question is not "is this position allowed for glycine" but "is it
  allowed for the residue we are putting there".
- `rama_rule.md` — the fired-row count at every setting of the two constants (positive-phi cut-off
  swept over 0, +20, +30, +45; pLDDT floor swept over 0, 50, 70, 90), each with the fraction buried in
  that cell so the burial confound stays visible, and the per-gene counts so no single gene carries the
  class.
- `inputs.md` — this queen's chain-of-custody rows.

**Applicability, stated as the brief demands.** 6 of 28 observed substitution types (G→S, G→K, G→R,
G→N, G→E, G→D); 3,098 of 19,578 missense rows (15.8%) for glycine loss at any phi; **1,381 rows (7.1%)
for the sharp positive-phi class, falling to 552 at pLDDT ≥ 70**.

**Why it matters.** This is the one term the baseline provably cannot express: it has no geometry at all,
and within each of these six substitution types its three chemistry features are constant, so its only
handle is RSA — which points the *wrong way* here, since positive-phi positions are 10.9% buried against
33.2% for the rest.

### Q2 — Proline loss, subdivided by what the proline was actually doing, on real hydrogen bonds rather than a recycled dihedral bin

**The question.** 2,646 rows lose a proline. A proline does three separable things — it cannot donate
the backbone hydrogen bond every other residue donates (its nitrogen has no hydrogen left, because the
side chain took it), it locks phi near −60° so it acts as a rigid kink, and it distorts the residue
before it. Removing it therefore *adds* a hydrogen-bond donor and *frees* a hinge. Which of those
mattered at each position, and does the subdivision separate fatal from tolerated?

**What to curate.** (a) A real backbone hydrogen-bond assignment over the 47 predicted models — the
Kabsch–Sander electrostatic energy criterion, implemented from the primary DSSP paper (read FULL, and
record that we implemented rather than ran it), because `approx_secondary_structure` is a retelling of
phi/psi and cannot be used here. (b) For each of the 2,646 rows: the proline's own phi/psi, the psi of
residue i−1 (**available for 2,442 of 2,646 rows**), the omega angle (the rotation about the peptide bond
itself) to find *cis* prolines, the hydrogen bonds the neighbouring backbone makes, and the position
within any helix — because proline is *favoured* in the first turn of a helix, where there is no
preceding backbone to hydrogen-bond to, and removing it there should be benign. (c) The UniProt
experimental annotation for the 450 of 2,646 rows that have one.

**Deliverable.**
- `proline_classes.csv` — all 2,646 rows classified into: helix N-terminal cap (loss expected benign),
  helix interior kink, strand or polyproline extended, cis-proline, disordered or low confidence; with
  the named hydrogen-bond partners and their distances for each.
- `proline_rule.md` — the class counts, the sweep of the hydrogen-bond energy cut-off, the agreement
  with the 450 experimentally annotated rows, and a **required honest statement**: AlphaFold rarely
  predicts cis-prolines, so if the cis count comes out near zero that is a property of the predictor and
  not of these proteins. Say it with the denominator either way.
- The one-directional caveat, in the file, every time: **proline is never introduced, 0 of 19,578
  missense rows** (measure: curated missense rows), because a proline codon is CCN and a cytosine editor
  only destroys cytosines. The rule can never be checked in reverse in this box.

**Applicability.** 3 of 28 substitution types (P→L, P→F, P→S); **2,646 of 19,578 missense rows (13.5%)**,
falling to 983 at pLDDT ≥ 70; 46 of 47 genes.

**Why it matters.** This is the largest single class in Track 1's territory, and the baseline is nearly
blind to it by construction: P→L changes charge by 0 and volume by +55 Å³, so it reads as an ordinary
bulk increase, with nothing about the hinge that was just freed.

### Q3 — Beta-branch introduction, and the 1,842 rows the volume feature cannot see

**The question.** Valine, isoleucine and threonine branch at the beta carbon, which restricts how the
side chain can rotate when the backbone is in a helix, and are measurably disfavoured in helices. Our
editors introduce isoleucine 3,659 times. Does a helix-interior beta-branch rule separate fatal from
tolerated, over and above the buried-bulk feature it partially overlaps?

**What to curate.** (a) Residue-specific helix propensity free energies from the **primary measurement**,
read FULL and cited with the host system they were measured in — a propensity is host-dependent, and
citing a review that quotes the numbers is the hearsay failure Lens 2 forbids. (b) Beta-sheet propensity
likewise, from its own primary measurement, and recorded as a *different* experiment with a different
host, so the two scales are never averaged. (c) The hydrogen-bonded element assignment from Q2 — not
`approx_secondary_structure` — plus the distance from each end of the element, since a substitution two
residues from a helix terminus is a different physical event from one in the middle.

**Deliverable.**
- `propensity_table.csv` — 20 amino acids × helix ΔG × sheet ΔG × source × read-method tag × host
  system. One row per scale per residue; no blended column.
- `branch_rule.md` — the rule, firing only inside a hydrogen-bonded element and at least two residues
  from either end, with the element-length and distance constants swept; and the **mandatory increment
  analysis**: the score with and without the baseline's buried-bulk feature in the model, because
  isoleucine introduction is 41.5% buried and buried bulk is already the baseline's strongest feature at
  2.15× (D-306). A gain that vanishes when buried bulk is included is not a gain.

**Applicability, with the gap that justifies it.** 3 of 28 substitution types (T→I, V→I, M→I); **3,659 of
19,578 missense rows (18.7%)**; 1,320 rows inside a dihedral-derived helix, of which the subset with an
*experimental* helix annotation is the honest core. The specific gap: **V→I is +25 Å³ and M→I is −4.6
Å³**, both below the baseline's 40 and 60 Å³ bulk thresholds, so **1,842 rows of beta-branch
introduction are invisible to the existing volume feature**. Threonine introduction is 12 rows and
valine introduction is 0 (see above), so this class is isoleucine and the queen should not pretend
otherwise.

### Q4 — Buried charge and the partner: is there actually a salt bridge there, and what did we just do to it?

**The question.** The baseline has `charge_delta`, `charge_flip` and RSA, so it treats every buried E→K
alike. Physically they are not alike. A buried glutamate whose carboxylate sits 3 Å from an arginine's
guanidinium is in a salt bridge: the two opposite charges attract, and that attraction is part of what
holds the fold. Turn it into a lysine and you have replaced an attraction with a **repulsion** between
two positive groups buried away from the water that would otherwise screen them. A buried glutamate with
no partner, turned into a lysine, merely swaps one desolvation penalty for another. One of those should
be far more often fatal, and the baseline cannot distinguish them.

**What to curate.** (a) Every charged side-chain pair within a distance cut-off in the 47 predicted
models, by the actual atom pair (carboxylate oxygens of aspartate and glutamate; NZ of lysine; NE and
NH1/NH2 of arginine), plus hydrogen-bond donors and acceptors within range of each buried polar group.
(b) The salt-bridge distance criterion from its **primary record** (read FULL; the commonly used 4 Å
between charged-group atoms has an origin paper and that is what gets cited, not a review that repeats
it). (c) The number of water molecules that would have to be displaced — i.e. the burial depth, not just
RSA, so "buried" is a continuum rather than a threshold.

**Deliverable.**
- `partner_table.csv` — one row per the 786 buried-charge-introduction rows: the named partner residues
  with their distances, and a three-valued call — *charge pair destroyed*, *charge pair reversed into
  repulsion*, or *no partner found*.
- `charge_rule.md` — the sweep of the 4 Å cut-off and the pLDDT floor with fired-row counts at each, and
  a **required limit statement**: pLDDT is a *backbone* confidence, so it overstates how much we know
  about side-chain positions; a predicted side chain's rotamer is the least reliable part of a predicted
  model. If AlphaFold's predicted aligned error or per-atom confidence is not available in the models we
  hold, say so and tag the claim accordingly rather than quietly relying on pLDDT.

**Applicability.** 6 of 28 substitution types introducing a charge (E→K, G→K, R→K, G→R, G→E, G→D); **786
of 19,578 missense rows (4.0%)** at RSA < 0.25, of which **E→K buried is 336 rows, 56 distinct changes,
23 genes** — the only charge *flip* our data contains, in either direction (D-015). This is the smallest
class I am keeping, and it is on the edge of the brief's own bar. It stays because its precision should
be the highest of the four: a buried charge reversal against a named partner is as close to a
first-principles death sentence as this box allows.

### Q5 — The abstention channel, calibrated: when does physics have nothing to say, and does saying so raise the score?

**The question.** The agenda requires a three-valued output — fatal by physics, tolerated by physics,
and *physics has nothing to say here* — because MCC is scored at a fixed fatal budget, so moving the
budget off rows we cannot speak about and onto rows we can raises the score with no new biology. What
decides the third value, and how much is it worth?

**What to curate.** (a) The pLDDT distribution per rule class — already partly measured: glycine loss at
positive phi has mean pLDDT 58.5, below D-020's usability floor of 70, against 72.3 for isoleucine
introduction. (b) An **independent** calibration of structural usability, because pLDDT alone is one
witness: the `structure_residue_matches_ref_aa` column, which flags positions where the predicted
model's own residue identity disagrees with the reference sequence; the `annotation_usable` flag; and the
four genes whose screen numbering is **not** UniProt canonical — **BRCA1 is P38398-7, HNRNPU Q00839-2,
NF1 P21359-2, PELP1 ENSP00000301396** (D-300). A structure fetched under the canonical accession for
those four silently shifts every residue number, which is the authentication failure Lens 2 names, and
it must be asserted mechanically in the skill rather than remembered.
(c) The disorder calls, since a positive phi in a disordered segment is not a conformation at all.

**Deliverable.**
- `abstain.csv` — the abstain/speak call for all 19,578 missense rows with the reason for each.
- `abstain.md` — a coverage-versus-precision curve, so the harness can choose an operating point, and
  the single headline number: **MCC at a fixed fatal budget over the rows the skill does not abstain on,
  against the same metric over all rows**, on the validation box `ffff-val`, missense only, with the
  5-fatal / 20-total gate named (D-038) and the +0.441 pooled ceiling printed beside it (D-030).
- A mechanical assertion in the skill that the four non-canonical accessions are used, which fails loudly
  rather than returning a shifted answer.

**Why it matters.** This is the only queen whose deliverable is a number rather than a table, and it is
the one that answers the brief's closing question. It is also the only confidence in the whole system
that does not depend on how deeply a change was measured — which matters because measurement depth is
exactly what contaminates the labels (D-051: "fatal if and only if one guide" scores MCC +0.8662 with
zero false positives, a fact about guide counts and no biology at all).

### Q6 — The hand-off to Track 3: why a cytosine with a thymine before it is a better substrate

**The question.** The agenda assigns Track 1 the deaminase's chemical preference as an *input* to Track
3's editing-propensity model, so that Track 3 does not re-derive chemistry and Track 1 does not touch the
guide table. What does the chemistry say about which cytosines a cytidine deaminase actually reaches?

**What to curate.** The rat APOBEC1 catalytic mechanism from the **primary records**, read FULL or PART
with the section named: the zinc-coordinated active site, the water molecule activated to attack carbon 4
of the cytosine ring, the requirement that the target base be flipped out of the duplex and into the
pocket, and whether the reported 5′-nucleotide preference (thymine favoured, guanine disfavoured) is
stated as a structural explanation or only as an observed frequency. **If the primary source does not
state it in the form Track 3 needs, say so**: a source with no field for a fact is silent on it, not
evidence against it.

**Deliverable.** `deaminase_chemistry.md` — a short table of the preference with each row's primary
citation and read-method tag, and an explicit statement of which parts are mechanism and which are
observed frequency. Handed to Track 3 as an input, logged in both tracks' input registers.

**Honest accounting.** **This queen contributes nothing to Track 1's own score.** It is a gift to Track
3 and it is in the plan only because the agenda makes it a named hand-off. It is the smallest unit here
and should be given to whichever queen finishes first, not to a dedicated one if the track is short of
agents.

---

## The three skills

Each is a file under `aiscientist/skills/` that runs, with a harness adapter, a statement of what it
cannot say, and — for the third — a measured score (HIERARCHY.md's four requirements).

### S1 `aiscientist/skills/backbone_geometry.py`

The Ramachandran layer: glycine loss conditioned on predicted phi, proline loss subdivided by what the
proline was doing, and the pre-proline effect on residue i−1. Takes gene, position, reference amino acid
and new amino acid; returns a three-valued call, a reason string naming the geometry, and the phi, psi
and pLDDT it used. Built from Q1 and Q2.

- **Grounded in:** AlphaFold **predicted** structures (labelled predicted, with pLDDT, every time) and a
  published Ramachandran contour set cited to its origin paper.
- **Cannot say:** anything about conservation or other species (Track 2), anything about the cell line,
  pathway or essentiality (Track 3), whether the edit actually happened (Track 3), or anything at all
  about proline *introduction*, glycine introduction, alanine or valine introduction — 0 rows each.
- **Fires on:** 9 of 28 observed substitution types, 5,744 of 19,578 missense rows (29.3%) before the
  pLDDT floor.

### S2 `aiscientist/skills/sidechain_environment.py`

The side-chain layer: a real backbone hydrogen-bond assignment, beta-branch introduction inside a
hydrogen-bonded element, and buried charge introduction checked against a named partner at a measured
distance. Built from Q2's hydrogen-bond assignment, Q3 and Q4.

- **Grounded in:** the same predicted structures, primary propensity measurements with their host
  systems recorded, and a primary salt-bridge distance criterion.
- **Cannot say:** anything about a protein–protein interface as a mechanism class beyond what geometry
  gives it — interfaces are 1.15× enriched among fatal missense changes against 2.29× for a buried polar
  group, over 2,181 fatal and 11,878 non-fatal rows (D-306), and a named partner bought as an assay is
  Track 3's territory. Also silent on side-chain rotamer accuracy, which a predicted model does not
  guarantee.
- **Fires on:** 9 of 28 types, 4,445 of 19,578 missense rows (22.7%) — isoleucine introduction 3,659 plus
  buried charge introduction 786.

### S3 `aiscientist/skills/physics_verdict.py` — the scored tool, with its adapter

The combiner the sandbox's agent calls. Merges S1 and S2, applies Q5's abstention channel, and emits one
three-valued verdict per change with the full reason chain and the inputs used. This is the artefact that
gets a number, and the only one.

- **Adapter:** a harness entry point taking a list of changes and returning verdicts, so the box's agent
  can call it as a tool without reading our files.
- **Grounded in:** no perturbation data whatsoever, which is the point: its score is an honest
  out-of-sample number on every box, including the test box.
- **Cannot say:** which cell line, whether the edit occurred, whether the residue is conserved, or
  anything about the 354 of 380 substitutions our assay can never make (D-015 addendum) — those are
  declared an **unfalsifiable region**, not scored.

---

## The one test that decides whether this track did anything, and the three ways it could be fooling us

**The bar is mean missense MCC +0.091 at the 5-fatal / 20-total gate** (D-038: the same baseline reads
0.057, 0.091, 0.097 and 0.075 across gate settings, so the gate is quoted with the number, always), which
is 20.6% of the measured pooled ceiling of +0.441 (D-030). The test:

1. **On `ffff-val` only.** Nothing is tuned against `ffff-proto5` and its `private/` is not read. The
   validation box is unbuilt and is the backlog's top blocker; until it exists, Q1 through Q4 proceed on
   the already-curated panel-wide files, which is curation and counting, not tuning. Q5's number waits
   for the box.
2. **Missense only, never pooled with stop-gains** (D-023), reported pooled **and** per gene with each
   gene's fatal-call count beside it (D-308).
3. **Stratified by substitution type**, so a gain cannot hide inside one class. A term claiming to be
   geometry must gain on glycine loss, proline loss and isoleucine introduction, not only on one.
4. **Reported twice: over all rows, and over Track 3's probably-edited rows** when that mask exists. The
   difference measures how much of the score was contaminated negatives (the agenda's hand-off).
5. **Both numbers published:** validation score and the single test score. The gap is the finding.

**Three pre-registered falsifiers.** Each one is a way this track most plausibly fools itself, and each
is checkable rather than arguable:

- **If the gain is confined to rows below pLDDT 70, it is a structure-prediction artefact, not physics.**
  The class most at risk is already identified: glycine loss at positive phi, mean pLDDT 58.5.
- **If the gain disappears when the baseline's four features are in the model, the term is redundant**,
  however elegant. This is the test Q3 is explicitly required to run against buried bulk.
- **If the gain survives pooled but not within gene, it is gene reputation**, which is the failure this
  project has now measured twice (D-013 at the gene level, scoring 0.30 by recalling which genes are
  famously essential; D-023 at the label level, where pooled MCC tracked the stop-gain fraction of the
  fatal set at rho +0.567).

And the standing guards, because each has already cost this project a retraction: every constant swept
before any number is reported, and the sweep published with it (D-038); no per-pair maximum quoted
without that pair's fatal-call count (D-308); every zero reported with the measure that produced it and
what that measure would miss (D-040, D-213); every predicted structure labelled predicted (HIERARCHY.md);
and the input register kept, because a disagreement with Track 2 or Track 3 is information only if we do
not share the input that produced it (D-034).

---

## What a reader can now do that they could not before

Tell, for each candidate in Track 1's brief, whether it is a skill or a paper: glycine loss at positive
phi (1,381 rows), proline loss (2,646) and isoleucine introduction (3,659) are skills; cavity creation
(30 rows) and further charge flips (0) are not, and the numbers say so rather than a judgement. Know that
the backbone geometry needed for all three is **already computed for 89.3% of our missense rows** and
unused, so the track's first unit needs no new data. Know that the baseline's apparent chemistry is
constant within every substitution type, so its only within-type handle is burial — which is the precise
reason the five-fold headroom exists. And know, before spending a day on it, that the secondary-structure
column everyone will reach for is phi and psi under another name, while an independent experimental
annotation covering 31.3% of the rows sits unused in the same file.
