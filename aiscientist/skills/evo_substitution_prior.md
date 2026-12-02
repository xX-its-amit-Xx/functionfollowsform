# `evo_substitution_prior` — the family-derived prior over all 380 substitutions, with a falsifiability flag

Track 2 (evolutionary; sequence and structure to function), Queen 5's question. Built 2026-12-02.
Code: `aiscientist/skills/evo_substitution_prior.py`. Harness adapter:
`aiscientist/skills/evo_substitution_prior_adapter.py`. Data: `aiscientist/track2-evolutionary/prior/`.

**Every abbreviation is spelled out at first use, in this document, including ones that appear
elsewhere in the project.** A document is read alone.

---

## 1. What it does

`call(gene, position, ref_aa, alt_aa)` answers, for one amino-acid substitution at one residue of
one protein: **how much does this protein's own evolutionary family avoid that amino acid at that
position**, and **can this box ever test the answer**.

- `ref_aa` is the reference amino acid (the one the protein normally has there), `alt_aa` the
  substituted one, each as a single letter.
- The number is a **log2 odds**: the base-2 logarithm of a ratio. A score of −2 means the family
  uses that amino acid at that position at one quarter of the rate its overall abundance across all
  proteins would predict. 0 means "exactly as often as expected by chance". Positive means more
  often than expected.
- It answers for **all 380 ordered substitutions** (20 reference amino acids × 19 alternatives), not
  only the ones the experiment can make.

**The thing only this track can give.** Our screen uses **cytosine base editors** — enzymes that
chemically convert one DNA letter, cytosine (C), into another, thymine (T), at a targeted spot
without cutting the DNA. Because the only chemistry available is C→T (and, read on the opposite
strand, G→A), most amino-acid substitutions are simply unmakeable. The clearest case: **proline is
never introduced, in 0 of 19,578 measured missense rows**, because every codon that encodes proline
is CCN (cytosine, cytosine, any letter) and an editor that destroys cytosines cannot create one.
That is a property of the instrument, not of biology. The screen is therefore permanently silent
about "what if this residue became a proline" — and an evolutionary alignment is not. This skill
answers, and then **declares the answer unfalsifiable in this box**, which is the honest form of the
answer and the one the screen can never give.

### How to call it

```
# build the compact prior once (reads the alignments, writes ~3.8 MB)
python aiscientist/skills/evo_substitution_prior.py --build

# one query
python aiscientist/skills/evo_substitution_prior.py --query KRAS 12 G D
python aiscientist/skills/evo_substitution_prior.py --query KRAS 12 G P    # unfalsifiable here

# the specification's acceptance tests
python aiscientist/skills/evo_substitution_prior.py --selftest

# score, on the validation split only
python aiscientist/skills/evo_substitution_prior.py --score

# the whole constant grid
python aiscientist/skills/evo_substitution_prior.py --sweep

# as a tool, for an agent
python aiscientist/skills/evo_substitution_prior_adapter.py --tool-spec
python aiscientist/skills/evo_substitution_prior_adapter.py --gene KRAS --position 12 \
    --ref-aa G --alt-aa P
echo '[{"gene":"KRAS","position":12,"ref_aa":"G","alt_aa":"D"}]' | \
    python aiscientist/skills/evo_substitution_prior_adapter.py
```

From Python: `from evo_substitution_prior import call; call("KRAS", 12, "G", "D")`.

---

## 2. How it works, down to the operation on the data

### 2.1 The alignment column

For each residue of each of the 47 panel proteins we have a **multiple sequence alignment**: the
same protein from many other species, written one per line, with gaps inserted so that residues
descended from the same ancestral residue sit in the same column. Reading **down** a column tells
you which amino acids evolution has tolerated at that one spot over hundreds of millions of years.

Two alignments, used as two separate witnesses:

| source | what it is | coverage |
|---|---|---|
| **A** | Ensembl Compara one-to-one orthologue sets — the same gene in other vertebrates | 31,182 of 31,200 screened positions, **99.94%** |
| **B** | Pfam domain family seed alignments — distant relatives that share a structural domain | 13,586 of 31,200, **43.54%**; a Pfam alignment exists only inside a domain, so this is a fact about where domains are, not about data quality |

Sequences are **reweighted** before counting, by the Henikoff rule: a sequence that is at least 80%
identical to *k* others in the file contributes 1/*k*, not 1. Without this, 160 near-identical
mammal sequences would make every column look invariant, and the statistic would measure *which
species have been sequenced* rather than *which residues the protein cannot afford to lose*. The sum
of the weights in a column is **n_eff**, the effective number of independent sequences.

### 2.2 From counts to a probability, and why a pseudocount is not optional

Let `c[x]` be the reweighted count of amino acid `x` in the column and `f[x] = c[x]/Σc` its
frequency. The stored vector is

```
g[x] = Σ_y f[y] · P(x | y)                        what the published matrix expects
p[x] = (α·f[x] + β·g[x]) / (α + β)                the mixture that is stored
α    = max(n_eff − 1, 0)      β = 10 (swept)
score = log2( p[alt] / π[alt] )                   the default score
```

`P(x|y)` is the probability that, given one substitution event starting from amino acid `y`, the
result is `x`. It comes from the **LG matrix** — a substitution model fitted by Le and Gascuel to
3,912 published protein alignments, which encodes which amino-acid swaps evolution makes often
(leucine↔isoleucine, both greasy and similarly shaped) and which rarely (tryptophan↔glycine, a huge
flat aromatic ring for the smallest possible side chain). `π[x]` is amino acid `x`'s overall
equilibrium frequency.

**Why the mixture and not raw frequencies.** A column with 4 effective sequences showing only
alanine would otherwise assign every other amino acid probability exactly 0 and a score of minus
infinity — an infinitely confident claim resting on four sequences. Mixing in `g[x]` makes the claim
fall back toward "evolution at large" exactly in proportion to how little that column holds. It is
the same idea as a Bayesian prior, and the same idea as a doctor who, having seen one patient
respond to a drug, does not conclude the drug always works.

**The generalisable principle, and where else it shows up.** *Shrink an estimate toward a
population mean in proportion to how little data stands behind it.* This is the James–Stein
estimator in statistics, the Laplace rule of succession in probability, the Elo provisional rating
for a new chess player, and the reason a streaming service does not put a film with one five-star
review above one with ten thousand four-star reviews. Anywhere you form an estimate per unit from
few observations per unit, this is the move.

### 2.3 Where the directional information actually comes from — stated because it is easy to oversell

Under any **time-reversible** substitution model (and LG, WAG and Dayhoff all are),
`log2(q(i→j) / q(j→i)) = log2(π(j) / π(i))` **exactly**. So the published matrices order a
substitution against its own reverse *only* by how rare the target amino acid is overall — a median
of 0.695 bits under LG. Every genuinely position-specific and direction-specific piece of
information in this skill comes from `f[x]`, that position's own alignment column, and therefore
inherits that column's `n_eff`. Any document that quotes this prior must say so, or it will be read
as claiming more than it has.

### 2.4 Why a compact object and never a table

A dense table of 31,200 screened positions × 380 ordered substitutions is **11,856,000 rows**. The
D: drive has about 3.7 GB free and this project forbids large files. So the stored object is **one
twenty-number probability vector per position** (31,200 × 20 = 624,000 numbers, 1.2 MB as 16-bit
floats) and any of the 380 is computed on demand. `prior_vectors.npy` holds **probabilities, never
scores**: a score depends on the reference amino acid and on constants that must stay swept, so
storing scores would freeze a choice.

### 2.5 The residue-numbering assertion — the highest-cost failure available here

A prior over 380 substitutions at the wrong residue number is 380 wrong answers at that position.
Four of the 47 panel genes do **not** count along the UniProt canonical sequence (`DECISIONS.md`
D-300): BRCA1 uses isoform P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396.

This is **asserted at build time, not documented**. For each gene and each alignment the build reads
the alignment's own human row at `index − 1` and requires it to equal the screen's reference residue
at **every** screened residue, for each candidate index column; the column that matches 1.0000 is
used and the build exits non-zero if neither does. Measured, this build: `position` matches 1.0000
for all four non-canonical genes, and the crossed pairing against `canonical_position` fails at
**BRCA1 0.7927, HNRNPU 0.3329, NF1 0.5177, PELP1 0.1239** — so the passing test is visibly able to
fail, which is the only kind of passing test worth anything.

72 screened residues (50 in PELP1, 22 in BRCA1) have **no** canonical position at all: they are
isoform-specific residues absent from the canonical sequence. They are kept and answered for, with
`canonical_position = −1`, because the screen measures them and alignment A is indexed by screen
position. Dropping them would have made the skill report `POSITION_NOT_SCREENED` for 72 positions
that *are* screened — a false statement about the data rather than a missing one.

---

## 3. What it is grounded in

| input | what it is | how it was read |
|---|---|---|
| `C:\Temp\ffff-track2\msa\<gene>.A.fasta`, 47 of 47 genes | Ensembl Compara one-to-one orthologue sets, projected character-for-character onto the screen's own residue numbering, built by `aiscientist/track1-firstprinciples/Q2-*.py` | **FULL** (the FASTA files) |
| `…<gene>.B.fasta`, 47 of 47 | Pfam domain family seed alignments, same projection | **FULL** |
| `aiscientist/track2-evolutionary/alignment_depth.csv` | Q2's published per-position depth: `n_seqs`, `n_eff`, `gap_frac`, `n_clades`, `detection_floor` | **FULL** |
| `Q5-exchangeability_380.csv`, `Q5-exchangeability_meta.json` | LG, WAG and Dayhoff(PAML) substitution models as ordered 380-entry quantities, plus each model's equilibrium frequencies | **FULL** |
| `Q5-falsifiability_classes.csv`, `Q5-reachability_summary.json` | all 380 substitutions with editor reachability, panel row counts and a falsifiability class | **FULL** |
| `Q5-calibration_denominators.csv` | the 28 measured substitutions with distinct-change and two-guide-change counts | **FULL** |
| `features/residue_annotation.csv`, `features/reference_sequences.json` | the screen's residue identities, both numbering columns, and the reference sequence per gene | **FULL** |
| `features/residue_features.csv`, `C:\Temp\ffff\curated\guide_lfc.csv` | labels, for calibration only, through `features/baseline.py`'s own functions | **FULL** |

All `Q5-*` files are in `aiscientist/track1-firstprinciples/` because the assignment that produced
them named that directory; see `aiscientist/track2-evolutionary/Q5-POINTER-substitution-prior.md`.

**Two conventions copied from Q2 rather than chosen here**, because a second quantity also called
`n_eff` circulating in the project would be worse than either choice: (1) the alignment's own human
row is **excluded** from the counts, since including the query sequence biases every column toward
the residue being asked about; (2) source B is computed **within each Pfam family** and each column
credited to the family with the most residues in it, since a gene's B file packs several families
side by side and pooling them reports an occupied domain column as mostly gaps. The build
**asserts** that these reproduce Q2's published `n_eff` and exits non-zero otherwise. Measured:
source A max|difference| **5e-05** over 31,182 positions, source B **4.8e-05** over 13,603 — which
is the 4-decimal rounding in the published file. **That agreement confirms the implementation and
nothing more.** It is the same method on the same files, so it is one estimate, not two agreeing
ones (`DECISIONS.md` D-034).

Every score this skill returns is **computed**, never observed. The relative solvent accessibility
it reads for the burial confound check is derived from **predicted** AlphaFold structures and is
labelled predicted in `features/residue_annotation.csv`.

---

## 4. The score, measured

**PLACEHOLDER_SCORE_SECTION**

---

## 5. What it cannot say

Each item is a limit of the measurement, with the measure that establishes it.

1. **Nothing calibrated about 352 of 380 ordered substitutions.** Measure: substitutions with at
   least one measured row in this panel; 28 have one. Three different measures of "reachable" give
   three different complements, and the skill returns all three rather than picking one:
   - **26** of 380 reachable by a single C→T or G→A edit (`DECISIONS.md` D-015), so **354** are not;
   - **32** reachable by cytosine chemistry allowing bystander edits inside one codon, so **348** are not;
   - **28** actually measured in this panel, so **352** are not.
   Of the 352 unmeasured, 348 are chemically unreachable and 4 are reachable but absent from this
   guide library. A two-sided calibration — needing at least 11 distinct measured changes *and* at
   least one change resting on two or more guides — exists for only **23**.
2. **Nothing about which cell line.** The alignment never saw HAP1, MELJUSO, OVCAR8, A375 or HA1E.
   Essentiality is a property of the cell (D-016): a gene is only lethal to break if the cell has no
   other route around it, and which genes those are differs between a near-haploid leukaemia line
   and a melanoma line. This score is the same number in every line, which is itself a statement
   about its limits.
3. **Nothing directional** beyond the target amino acid's overall rarity, as far as the published
   matrix is concerned — §2.3, median 0.695 bits under LG.
4. **Nothing about mechanism.** A strongly negative score says the family avoids this amino acid
   here. It does not say whether the protein would misfold, lose a binding partner, or end up in the
   wrong part of the cell.
5. **Nothing about catalytic loss.** 0 of 3,537 measured positions in this panel touch a UniProt
   active-site feature (D-020), so that mechanism class is untestable in this box whatever the prior
   says. This is a property of which residues the guide library reaches, not evidence that catalytic
   residues do not matter.
6. **No score where there is no alignment column.** `score` is `None`, never 0.0 — 0.0 is a real
   score meaning "as often as the background expects", and silently substituting it for missing data
   is the mistake this project already made in label space (D-040).
7. **Nothing about stop gains.** `alt_aa == "*"` raises. A stop codon removes everything downstream;
   that is not a substitution prior question.
8. **No confidence that a "tolerated" label means tolerated.** The assay is **one-sided**: a
   near-zero log fold change is ambiguous between "the change was tolerated" and "the cell was never
   edited", at an editing-failure rate of roughly a third (D-045). Every negative in the calibration
   below inherits that ambiguity, which flattens any true gradient toward zero by an amount nobody
   in this project has yet bounded.
9. **No per-box ceiling.** Both ceilings quoted below were measured elsewhere — one pooled over the
   whole panel, one in A375 only — not on this split.

### The declaration, to be copied verbatim into any report that uses this skill

> This prior answers for all 380 ordered amino-acid substitutions. Calibration is measured on the 28
> that appear in this screen at all (measure: at least one measured panel row), and a two-sided
> calibration is possible for only 23 (measure: at least 11 distinct changes and at least one change
> resting on two or more guides). **The measured calibration does not transfer to the other 352.**
> Of those 352, 348 are chemically unreachable by a cytosine base editor even allowing bystander
> editing within one codon, and 4 are reachable but absent from this guide library. By the stricter
> single-edit measure of D-015, only 26 of 380 are reachable and 354 are not: 26, 28 and 32 are
> three different measures and this skill returns all three rather than picking one. Six of the
> eight possible charge reversals and every introduction of proline fall in the unreachable set —
> proline is introduced in 0 of 19,578 missense rows because every proline codon begins with a
> cytosine and a cytosine-to-thymine editor cannot create a cytosine, which is a property of the
> instrument and not of biology. Where this prior and Track 1's physics disagree on an unreachable
> substitution, the disagreement is **permanently unresolved in this box**. Those substitutions are
> declared an unfalsifiable region of the prediction space and are excluded from every scored total
> rather than quietly scored.

`--declaration` prints it; the adapter attaches it to every answer.

---

## 6. The harness adapter

`aiscientist/skills/evo_substitution_prior_adapter.py` is transport-free on purpose. `harness/run_agent.py`
wires an agent to the sandbox over MCP (the Model Context Protocol, the convention by which an agent
discovers and calls tools over HTTP), so the adapter exposes:

- `TOOL_SPEC` — an MCP tool definition with name, description and JSON input schema, printable with
  `--tool-spec`, ready to mount in any MCP server;
- `handle(payload)` — dict in, dict out, the whole tool in one function;
- `handle_batch(list)` — many at once, **with the scored-total rule enforced across the set**.

Every answer carries `score`, `score_direction`, `reachability` (all three measures),
`falsifiable_in_this_box`, `confidence` (one of four named classes, never a probability),
`confidence_detail` (the row counts, `n_eff` and detection floor that define the class),
`could_not_evaluate` (a list, always at least four entries), `measured_predictive_value` (§4's
number, so an agent cannot use the score without seeing how well it scores), `measure`, and the
declaration.

**The one rule enforced in code rather than prose.** An answer with
`falsifiable_in_this_box = False` is returned to the agent with its flag and carries
`counted_in_scored_total: false` plus `score_is_unfalsifiable_in_this_box: true`. `handle_batch`
reports `n_counted_in_scored_total` and `n_excluded_from_scored_total` with a reason for each
exclusion — because the rule matters precisely when an agent is summing many answers and would
otherwise not notice that most of them do not belong in the sum.

**Errors are returned as data, never raised.** A wrong reference residue, a stop gain, a missing
field: each comes back as `{"ok": false, "error": ..., "error_kind": "refused_rather_than_guessed"}`,
with the input schema attached when a field is missing. An exception across a tool boundary tells an
agent nothing it can act on.

---

## 7. The tests I ran, and their real output

**PLACEHOLDER_TESTS_SECTION**

---

## 8. Which box it was tuned on

- **Tuned and scored on**: the **validation split** only — the 44 panel genes that are not
  ffff-proto5's three held-out targets (BRCA1, HNRNPU, MED12, from the public
  `sandboxes/ffff-proto5/sandbox.json` key `held_out`). Disjointness is **asserted in code**
  (`assert not set(val_genes) & set(TEST_BOX_TARGETS)`), not promised.
- **Never read**: `sandboxes/ffff-proto5/private/`. No code path in the skill or the adapter opens a
  file under any sandbox directory; `--selftest` greps both deliverables for any line that names
  proto5 *and* opens a file, and requires the list to be empty. It is.
- **`ffff-val` as a built box does not exist yet** (`aiscientist/BACKLOG.md`). This split is the
  mechanically disjoint substitute, and the difference matters: a built `ffff-val` would have **its
  own** label-reliability ceiling, while this split borrows the panel-pooled one.
- **The test box has not been touched.** There is therefore no test score to report, and the
  validation-to-test gap — the quantity `aiscientist/HIERARCHY.md` says is the most useful result
  this structure can produce — is not yet measurable for this skill.
