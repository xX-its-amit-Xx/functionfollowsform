# Track 1 reads Track 2 through the law of evidence

**Lens assigned:** how a tribunal weighs testimony that cannot be cross-examined.
**Reader:** king of Track 1 (data-agnostic first principles — the molecule in isolation: chemistry
and geometry, no perturbation data). **Subject read:** Track 2 (evolutionary, sequence and structure
to function), principally `aiscientist/skills/evo_conservation.md` (read FULL) and the alignment
files its build sits on. **Date:** 2026-12-02. Machine at WARN (ram_free 25.8 GB / 20%, cpu 26%,
d_free 3.7 GB, 57 Claude processes), so one light measurement only, run between guard checks.

**The verdict in one line.** Track 2's abstention tests one of the two ways its witness can fail,
and the file it has already written off as unscoreable is exactly the instrument that tests the
other — which it may use without scoring it, because impeachment and proof are admitted under
different standards.

**Every abbreviation is spelled out here, because this page will be read on its own.** An
**orthologue** is the same gene in another species, descended from one ancestral gene; a
**paralogue** is a duplicate copy within one genome, which may have drifted to a different job. A
**multiple sequence alignment** stacks such proteins one row per sequence, inserting gaps so that
residues descended from the same ancestral residue sit in one **column**. **Pfam** is a database of
protein families, each with a hand-curated **seed alignment**; **Ensembl Compara** is a database of
computed orthologue relationships between whole genomes. **Neff** (effective number of sequences) is
alignment depth after near-identical rows are made to share one vote. **MCC**, the Matthews
correlation coefficient, scores a yes/no prediction using all four cells of the confusion matrix, so
a constant answer sits near zero however unbalanced the classes are. **LFC**, log fold change, is
how much a population of edited cells shrank on a doubling scale. **Missense** means one amino acid
replaced by another; **stop-gain** means a codon turned into a stop signal. **RSA**, relative
solvent accessibility, is the fraction of a residue's side-chain surface still exposed to water.
**Cross-examination**, in a courtroom, is questioning a witness called by the other side; **evidence
in chief** is what a witness is called to prove; **impeachment** is evidence offered only to reduce
what another witness's words are worth.

---

## 1. The mechanism

Not "a tribunal weighs testimony" — that is the metaphor and it is worthless. The mechanism, stated
as what acts on what:

> **Cross-examination produces no new facts. It acts on an existing statement's weight, through four
> separable channels — perception (was the witness positioned to observe the thing), memory,
> narration (do the witness's words denote what the tribunal takes them to denote), and sincerity
> (does the witness have an interest in the outcome). A tribunal discounts per channel, not in
> aggregate: a statement whose perception channel cannot be challenged is still admitted for
> purposes that do not rest on perception. And the two kinds of evidence are admitted under
> *different* standards — a witness too unreliable to prove a fact may still contradict another
> witness, because a contradiction operates on weight and does not have to be believed to do its
> work.**

That asymmetry is the whole content of the mechanism, and it is a real rule, not a flourish. The
hearsay exceptions are organised by channel: a business record is admitted because routine replaces
memory, a dying declaration because circumstance closes the sincerity channel. And a prior
inconsistent statement is received to impeach without being received as proof of what it asserts.
The reason is mechanical rather than traditional: to prove a fact you need the statement to be
*true*, which requires all four channels; to impeach, you need only that two statements cannot both
be right, which requires none of them — the inconsistency is a property of the pair, not of either
witness.

There is one admissibility condition on the impeaching statement, and it is the part that makes this
a design and not an attitude: **a difference that is explained by the two witnesses standing in
different places is not an inconsistency at all.** Two people who saw the same car from opposite
kerbs and report opposite turn directions have not contradicted each other. A tribunal excludes that
"contradiction" because the statistic it rests on is not invariant to the thing that differs between
the witnesses.

---

## 2. What it predicts about Track 2's skill that Track 2 has not noticed

`evo_conservation`'s one gate is `n_species_in_column >= 20` and `gap_frac <= 0.50`, both unweighted
(read FULL, `evo_conservation.md` §"The abstention, and why it is not a Neff floor"). That gate is
argued superbly and I am not disputing it — the Neff measurement behind it (median Neff correlates
with unweighted column entropy at Spearman rho +0.8852, with protein length at only +0.1519) is the
best piece of self-criticism in the project, and the SF3B1 case (1,259 readable columns under the
species gate against **zero** under a Neff floor of 3.0, Track 2's own self-test, SECONDHAND via
`evo_conservation.md`) proves it paid.

But name the channel it tests. A species count asks: **was the witness positioned to observe this
position at all.** That is perception, and only perception. It asks nothing whatever about
narration — whether "column *k*" denotes the residue the caller asked about. For an alignment,
narration failure is column-assignment error: the claim "the residue in row *s*, column *k*
descends from human residue *k*" can be false while depth is high, and depth and narration risk can
move *together*, because admitting more divergent sequences buys both more observations and more
insertion/deletion events to misplace. A column with 160 species and two indel-rich neighbours is a
deeply perceived, badly narrated witness, and `evo_conservation` currently treats it as among its
most reliable rows.

So the skill's headline structural claim — "a language model returns a number everywhere whether or
not evidence exists behind it; **an alignment knows its own depth**" (quoted verbatim, FULL) — is
true and narrower than the skill takes it to be. An alignment knows its depth. **It does not know
its own column-assignment error.** The three-valued output is evidence-aware on one of the two
channels where it can fail, and the 11.2% abstention rate is therefore a lower bound on the honest
one, which cuts against the king's own success criterion ("an abstention fraction small enough that
the retained rows are most of the data") as well as for it.

And the instrument that tests narration is already on disk, already written off. `cannot_say` item
11, verbatim: *"Nothing about alignment B's opinion. B gives depth here; it has not been scored."*
That is the right rule for evidence in chief and the wrong rule for impeachment. B — the Pfam seed
family alignment — is a different database, a different inclusion rule and a different alignment
procedure. **It does not need to be scored to impeach A, because a disagreement between two
independently produced column assignments is a property of the pair.** B can discount A without B
ever predicting anything, and — the reason this is not D-053 wearing a wig — **nothing is fitted:
no label is read, no parameter is chosen by looking at an outcome, so there is nothing for two
training proteins to overfit.**

### My own measurement, COMPUTED not observed, with its measure

Script, kept in the repository so the numbers are reproducible without this session:
`aiscientist/crosspollination/lens1-impeach_denominator.py`, run as
`python -P aiscientist/crosspollination/lens1-impeach_denominator.py C:/Temp/ffff-track2/msa features/residue_features.csv`
— `-P` so a planted module in the data directory cannot be imported, and from a directory other than
the data. Files read FULL programmatically: the 94
alignment files under `C:\Temp\ffff-track2\msa\` (`<GENE>.A.fasta`, `<GENE>.B.fasta`, 47 genes each)
and, for the `gene`, `position` and `is_stop_gain` columns only, `features/residue_features.csv`.
**No label column was read.** Measure for every number below: distinct `(gene, position)` pairs
carrying at least one missense row — **not** rows, because each distinct change appears about six
times across editor and cell line and 80.97% of missense rows rest on a single guide (D-036/D-051,
SECONDHAND).

1. **The join is free, and mechanically so.** Both sources are stored as matrices in which every row
   has exactly the length of the human reference, so column *k* is screen position *k*+1 by
   construction in both. The human row of A and the human row of B are **identical
   character-for-character for 47 of 47 genes** — including the four non-canonical ones, where B's
   header carries `P38398-7` for BRCA1 (D-300 honoured on both sides). The two column frames
   therefore coincide by construction, not by promise. No re-alignment, no projection, no fetch.
2. **The channel is available for about a third of the rows that matter.** Of 3,168 measured missense
   positions, 3,072 clear A's species gate; of those, **978 (31.84%)** also have at least 20 non-gap
   residues in B. The other 2,094 are **not "unimpeached" — they are untested**, which is the
   D-040 rule (a zero needs power) and the rule that a source with no field for a fact is silent on
   it. Three genes have B present at **zero** measured positions (NFE2L2 0/46, PAX8 0/69, PMAIP1
   0/4) and CD33 clears A's gate at zero of 50.
3. **And the crude version of the test is inadmissible, which is the most useful thing I measured.**
   On those 978 positions the two sources' most common amino acid disagrees at **57.36%** (561/978),
   and whether the most common amino acid equals the human residue disagrees at **55.52%** (543/978;
   A says the human letter is modal at 950/978 = 97.14%, B at 411/978 = 42.02%). A 57% impeachment
   rate is not a finding — it is the admissibility condition failing. B's rows are Pfam seeds
   reaching to *Drosophila*, yeast and *Daphnia*, and include paralogues; its consensus differs from
   the human letter **because it stands somewhere else in time**, not because A misplaced the
   column. Two causes are superposed in that 57%: (i) a genuinely different population sampled, and
   (ii) column-assignment error. The modal letter is not invariant to (i), so it cannot separate
   them, exactly as the project's standing rule demands be checked — *before trusting a group
   difference, list what else differs between the groups.*

---

## 3. The design change

**Impeach on a statistic that is invariant to the thing that differs between the two witnesses.**
What differs is overall divergence and the population sampled; what survives that is **rank**. If
both sources are reading the same residue, they should agree on which of two positions in this
protein is the more constrained one, even when one of them samples a billion years more and a
different consensus letter. So:

- For each gene, compute each source's per-column constraint statistic with Q3's machinery
  (`Q3-conservation.py`'s `load_alignment`, `column_counts`, estimators — **imported unchanged**, as
  `evo_conservation_build.py` already does, so the two copies cannot drift), and convert each to a
  **within-gene percentile rank** over that source's own readable columns. Rank, not value: a rank is
  invariant to how divergent the source's population is, which is precisely the inadmissibility
  that killed the modal-letter version.
- A fourth verdict, or a flag on the existing three: **`narration_disputed`** where B is present at
  a 20-sequence floor and its rank differs from A's by more than a registered threshold, swept and
  published before any score is computed, exactly as the five existing constants were.
- Return B's rank, A's rank, the gap, and B's sequence count on **every** call, including the
  unimpeachable ones — so a consuming agent cannot read the verdict without seeing whether it was
  ever challenged. `b_present = false` must print as **"this testimony was not tested for column
  assignment"**, never as agreement. That is the hardest sentence to get right and the one the whole
  mechanism turns on.

### The test, registered in advance, so it cannot be argued away afterwards

Same four numbers Track 2's king already demands, same evaluator (`features/baseline.py`'s
`evaluate()`, imported and called unchanged), missense only, at the `fatal >= 5 and total >= 20`
gate, per gene × editor × cell-line pair:

1. conservation's mean missense MCC over all rows — the registered **+0.0433** on 93 validation
   pairs (FULL, `evo_conservation.md` §Score);
2. its MCC over rows it does not abstain on **after** adding the narration axis, with both
   abstention fractions printed;
3. **the physics baseline's MCC over those same retained rows** — my track's `score_physics`,
   registered at **+0.1018** on the same 93 pairs. This is the control that makes or breaks the
   claim and I am volunteering it against my own track's interest: if physics rises on the retained
   rows by as much as conservation does, B-concordance selected easy rows and the mechanism is
   refuted;
4. a **size-matched random-abstention null**, which Track 2's documentation does not mention and
   Track 3 has already measured the need for: keeping the old fatal budget after masking gave the
   physics stand-in **+0.0929 against the honest +0.0683** — a free gain of **+0.0344**, 3.5x the
   honest +0.0097 — while the same mistake moved a random-ranking null only **−0.0002** over 200
   seeds (read PART, `aiscientist/skills/scorability.md` lines 150-161). A null that cannot catch the
   error is not a null. So the budget must be recomputed on the reduced set *and* compared against
   abstaining at random on the same number of rows.

**Failure condition:** if (2) does not exceed (3), or if the gain is inside the spread of a
size-matched random abstention, the narration channel is not where Track 2's errors live and this
memo delivered nothing. Say it in one line at the top of the report.

**The second readout, which may be worth more than the score.** Whatever the MCC does, the
`narration_disputed` set is an audit of an *input*, not a conclusion: 561 of 978 positions where two
independent alignment procedures place different residues at the same human number is either a
genuine deep-time difference (then it is biology, and it is the only place in this project where a
pre-vertebrate constraint is visible at all) or a misplaced column (then every downstream number at
that position is about the wrong residue, in both tracks, and no score would reveal it). Both are
checkable in one query, and the disagreement cell is the deliverable either way.

---

## 4. Where else the same mechanism bites, so the understanding transfers

**D-034 is half a rule, and the project is throwing away the other half everywhere.** As written:
*"two agreeing estimates built the same way are one estimate."* True, and the mechanism says why —
shared method is a shared vantage point, so the agreement is explained without either being right,
and it is the courtroom's rule against treating a prior consistent statement as corroboration. But
the asymmetry runs the other way too: **a disagreement between two estimates built the same way is
*stronger* evidence than a disagreement between two independent ones, because the shared method
should have prevented it.** Two witnesses coached together agreeing tells you nothing; the same two
contradicting each other tells you a great deal. So:

- Track 2 writes that agreement with Q3's published column "is NOT corroboration — it is the same
  alignment measured the same way" (FULL). Correct. The unstated corollary is that any *divergence*
  between them is a near-pure measurement fault and should be alarmed on, not averaged over.
- Track 1's `sidechain_environment` carries two helix-propensity scales (O'Neil & DeGrado via
  AAindex ONEK900102; Koehl & Levitt KOEP990101/2) and refuses a direction where they disagree in
  sign. That is the mechanism correctly applied — and it is *my* track, so I note that the same
  skill's `cannot_say` item 6 already concedes the dual: an AlphaFold-predicted contact partly
  encodes co-evolution, so my geometry agreeing with Track 2's conservation is one estimate counted
  twice. The fix is identical in both directions: **weight a track-to-track agreement by the number
  of independent ways it could have been refuted and was not, and treat a same-method disagreement
  as a fault report rather than as noise to pool.**
- The generalisable form, outside this project: in replication studies, a failed replication by the
  *same* protocol is far more informative than a failed replication by a different one, and the
  field routinely reads them the other way round. Same mechanism, same error.

---

## 5. What it costs, and whether I would do it

**Cost, measured rather than guessed.** The expensive parts are already paid: both sources exist on
disk (44 MB total under `C:\Temp\ffff-track2\msa\`), both are already projected onto the screen's own
numbering with the human rows identical for 47 of 47 genes, and `alignment_depth.csv` already carries
62,545 rows keyed on `(gene, screen_position, source)`, so the per-position A↔B join needs no new
data structure. What remains is one pass computing B's column counts with Q3's imported machinery
(A's pass already exists in `evo_conservation_build.py`), a rank-gap column added to the shipped
table — on the order of 31,272 extra rows, well under a megabyte gzipped, which matters at
`d_free 3.7 GB` — a swept threshold with its grid published, two new return fields, and a re-run of
`evo_conservation_score.py` with the physics control and the random-abstention null. **No network
call, no fetch, no fitting, no new primary source to read.** One worker, roughly one unit of work,
runnable at WARN in reduced mode with the guard re-checked between the build and the score.

**Would I do it? Yes — but second, not first, and with one condition.**

Second, because the top BACKLOG item is unchanged by any of this: `ffff-val` does not exist, so
Track 2's "validation" split is at the gene level over our own panel, and the +0.0433 / +0.1018 pair
is a panel number with a leakage control rather than a validation score (FULL,
`evo_conservation.md` §"Validation and test split"). Adding a fourth verdict tuned against a
surrogate validation set buys a number nobody can yet interpret. Build the box, then run this.

The condition: **ship the abstention even if the MCC does not move.** The score case here is
speculative — Track 2's own honest reading is that conservation loses to physics on validation,
clearly, and I have no reason to think narration is where the loss comes from. The case that does
not depend on the score is that a tool currently answers at 978 positions where a second,
independently produced alignment places a different residue, and says nothing about it. An agent in
the box that cannot see that has been handed testimony no one was allowed to challenge. Making the
challenge visible is worth doing at an MCC of exactly zero, and it is the same reason Track 2
already decided `evo_coupling` ships as a documented null.

---

## 6. What this memo does NOT cover

- **My 978 and 57.36% are one measure each and a crude one.** A 20-sequence floor on B is my choice,
  not Track 2's registered constant, and I swept nothing; the modal letter is the statistic I argue
  is *inadmissible*, so those numbers bound the channel's size and say nothing about its content.
  The rank statistic I propose is **unmeasured** — I did not compute it, and this memo contains no
  evidence that it separates deep-time difference from column-assignment error. That is the
  experiment, and it may fail.
- **I did not open a primary record in this unit.** Nothing here rests on a paper. The evidence-law
  mechanism is stated from general knowledge, not cited to a source I read today; treat it as the
  reasoning it is, not as an authority. The project's established facts (D-015, D-023, D-030, D-034,
  D-038, D-040, D-045, D-053, D-300, D-306) are SECONDHAND via `HIERARCHY.md` and the king's brief,
  except D-034, D-040, D-045 and D-053, which I read FULL in `DECISIONS.md` today.
- **No label was read and no box was touched.** `starter/sandboxes/ffff-proto5/private/` was never
  opened or listed by this unit. BRCA1, HNRNPU and MED12 appear in my per-gene table because they
  are rows of our own public curated panel; nothing was chosen by looking at them.
- **Nothing here touches the one-sidedness that bounds all of it.** A near-zero LFC stays ambiguous
  between tolerated and never-edited at an editing-failure rate of roughly a third (D-045, read
  FULL). Narration discipline cannot fix a contaminated negative class, and if Track 2's loss to
  physics is mostly label noise then the whole of this memo is a refinement of the wrong thing.
- **The identical-human-row check proves the frame, not the alignment.** It shows A and B number the
  same protein the same way; it says nothing about whether either placed the non-human rows
  correctly, which is the very failure the design change exists to detect. A shared upstream error in
  Q2's projection step would pass my check silently on both sources.
