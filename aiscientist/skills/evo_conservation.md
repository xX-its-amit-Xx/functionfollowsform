# `evo_conservation` — what the protein's own history says about one amino-acid change

Track 2 (evolutionary, sequence and structure to function) of the FunctionFollowsForm
AI scientist. Worker deliverable, 2026-12-02.

**Every abbreviation is spelled out here, because this page is read on its own.**
An **orthologue** is the same gene in another species, inherited from a shared
ancestor (as opposed to a **paralogue**, a duplicate copy inside one genome). A
**multiple sequence alignment** stacks those proteins one row per species, with gaps
inserted so that residues descended from the same ancestral residue sit in the same
**column**; a column is therefore one position's history. **Neff**, the effective
number of sequences, is that depth after near-identical rows are made to share one
vote — two hundred primate sequences are nearly one sequence repeated, and Neff is
the number that says so. **Jensen-Shannon divergence (JSD)** measures, in **bits**,
how far one probability distribution sits from another; here, how far a column's
amino-acid mixture sits from the background mixture of these 47 proteins, so HIGH
means the column is picky. **Entropy** is the average number of bits needed to name
the letter at a column, so LOW means conserved. **Substitution log-odds** is log2 of
how often the replacement letter appears in this column divided by how often it
appears in the background, so STRONGLY NEGATIVE means the family avoids that exact
change there. A **pseudocount** adds a small prior number of background-drawn
observations, so a letter never seen in fifty sequences gets a small probability
instead of zero, whose logarithm would be minus infinity. **Missense** means one
amino acid replaced by another; **stop-gain** means a codon turned into a stop
signal. **LFC**, log fold change, is how much a population of edited cells shrank on
a doubling scale, so strongly negative means those cells died. **MCC**, the Matthews
correlation coefficient, scores a yes/no prediction using all four cells of the
confusion matrix, so a constant answer sits near zero however unbalanced the classes
are — plain accuracy does not, which is why this project never quotes it. **Abstain**
means returning "I have no evidence" instead of a guess.

---

## What it does

```python
call(gene, position, ref_aa, alt_aa) -> {verdict, score, n_eff, reason, measure, ...}
```

`verdict` is one of exactly three strings:

| verdict | what it means |
|---|---|
| `fatal_by_evolution` | the column is among the most constrained third of this protein's readable columns **and** this particular replacement is one the family avoids there |
| `tolerated_by_evolution` | the column is readable and does not meet that bar |
| `no_evolutionary_evidence` | the alignment is too shallow or absent here — returned **with** the species count and Neff that caused it, never as a quiet neutral score |

Over this screen's 21,900 rows: 19.5% `fatal_by_evolution`, 69.2%
`tolerated_by_evolution`, 11.2% `no_evolutionary_evidence` (2,419 of those from the
depth gate, 42 from positions past the end of the protein).

**The mechanism, down to the molecules.** A base editor swaps one letter in the
protein. Whether the cell survives depends on whether the new side chain can still do
the job the old one did — hold a fold together, present a charge to a partner, fill a
pocket. Evolution has already run that experiment, for hundreds of millions of years,
in hundreds of species: at a position where the wrong side chain killed the animal,
only one letter survives in every genome we can read. So a column that is nearly
invariant across 177 vertebrates is a column where variation was removed by
selection, and the alignment is a record of that removal. The score asks two
questions of the record. First, how far is this column's letter mixture from the
mixture you would expect by chance given the composition of these 47 proteins — that
is the Jensen-Shannon divergence, and a high value says the column is picky. Second,
how rare is **this specific replacement** in **this specific column** relative to how
common that letter is generally — that is the substitution log-odds, and -2.0 bits
means about four times rarer than the background predicts. Pickiness alone would
flag every conserved position against every change; the second term is what makes the
answer about the change and not only about the position.

**The same principle in a different subject**, so the understanding transfers: this is
exactly how a linguist dates a sound change, or how a code-breaker finds a cipher's
fixed positions. Wherever many independent copies of a system have been free to drift
and one slot did not, that slot is load-bearing, and you learn which slots matter
without ever disassembling the machine. The general form is: **variation that could
have happened and did not is evidence about constraint, and its strength is set by
how much variation you actually sampled** — which is why depth has to travel with
every such claim.

---

## What it is grounded in

- **Alignment A, the statistic.** 6,861 one-to-one vertebrate orthologue sequences
  from **Ensembl Compara**, fetched 2026-12-02, projected onto the **screen's own
  residue numbering** and authenticated **character for character** against
  `features/reference_sequences.json` for **all 47 genes** (checked again at build
  time and in the self-test: 47/47 genes, 0 mismatched residues). Four genes are not
  UniProt canonical and the numbering honours that: BRCA1 is P38398-7, HNRNPU
  Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396 (D-300). Read method: FULL,
  programmatically.
- **Alignment B, depth only.** **InterPro/Pfam** seed family alignments, fetched
  2026-12-02, an **independently sourced** second witness — different database,
  different inclusion rule, deeper time (B's median Neff is 46.2 where it exists
  against A's 6.7). Every answer carries B's sequence count and detection floor. **B
  does not vote on the verdict**, because B has not been scored here. B is absent at
  56.5% of panel positions (it covers 13,603 of 31,272), and that is **absence, not
  disagreement**.
- **The statistic and its constants.** Q3's registered default grid point
  (`Q3-sweep.md`, `Q3-SPEC-worker.md`): identity threshold 0.80, gap cut 0.50,
  pseudocount 1.0, background = the amino-acid composition of the 47 human reference
  sequences themselves. Each value was argued from a property of the alignment
  **before** any score was computed, and the whole 1,280-point sweep is published in
  `Q3-sweep_grid.csv`. The machinery is imported from `Q3-conservation.py` unchanged
  rather than re-implemented, so the two copies cannot drift.
- **Nothing else.** No label enters the skill or its table. No `lfc_mean`, no fatal
  column, no truth file, nothing inside any sandbox's `private/`. The shipped table
  is a function of the alignments and the reference sequences only.

The authentication is not ceremony: Ensembl's symbol endpoint silently returned
**FASN for FAS** and **SF3B2 for SF3B1**, and only the character-for-character check
on the human row caught it (`Q3-sources.md` §1b).

---

## The abstention, and why it is not a Neff floor

This is the one place the skill departs from the obvious implementation, on a
measurement, and the departure is the point.

The natural depth gate is "require Neff above some floor". Q3 measured what that does
over the 47 genes: median Neff correlates with median **unweighted** column entropy —
an independent measure of conservation that does not use the weights at all — at
Spearman **rho +0.8852**, while correlating with protein length at only +0.1519 and
with the number of orthologues fetched at +0.0562, so the two obvious alternative
explanations are ruled out. The mechanism: identity reweighting divides each
orthologue's vote by the number of orthologues that resemble it, assuming resemblance
means redundant sampling. **In a conserved protein the orthologues resemble each other
because the protein is conserved** — which is the signal, not redundancy.

So a Neff floor deletes the conserved proteins. At Neff >= 3, every measured column of
KRAS (Neff 1.00), NRAS (1.01), MED12 (1.90), PIK3CA (1.99), SNRPD1 (2.22), RPS20
(2.20) and SF3B1 (2.46) is declared unreadable — two small GTPases, a ribosomal
protein, a spliceosome subunit — while the fast-evolving genes sail through: FAS
(99.4), BRCA2 (63.3), BRCA1 (50.6). Measured in this skill's own self-test: of SF3B1's
1,304 positions the species gate finds **1,259 readable and a Neff floor of 3.0 finds
ZERO**.

**The gate is therefore `n_species_in_column >= 20` and `gap_frac <= 0.50`**, both
unweighted. Measured rho of the species count with that same conservation measure:
**-0.1701**. Coverage of measured changes goes from 67.2% under the Neff gate to
97.8%. **Neff is still returned in every answer** — the caller is entitled to know how
much independent evidence sits behind a number — it just does not decide whether to
speak. The same reasoning removed a first draft of the adapter's `confidence` label,
which was derived from the Neff-based detection floor and called SF3B1 "low
confidence" for precisely the reason SF3B1 is interesting; it is now derived from the
unweighted species count, with the detection floor reported beside it and the confound
spelled out.

**The general principle, worth carrying out of this project:** a redundancy correction
is valid only where redundancy and signal have **different causes**, and that
condition has to be measured, not assumed. The identical trap sits in survey weighting
that down-weights an over-represented group which is also genuinely uniform in its
answers, and in any importance weighting applied to correlated data. It is D-038's
protein-length confound reappearing in a new quantity.

---

## Score

**Measure, stated with the numbers:** mean MCC over gene × editor × cell-line pairs,
**missense only** (stop-gains never pooled with missense, D-023), gate **fatal >= 5
and total >= 20** (the gate that produced the +0.091 physics figure, D-038),
`features/baseline.py`'s `evaluate()` imported and called **unchanged**, and every
predictor restricted to the pairs where **all** of them are defined. Within a pair,
`evaluate()` ranks the changes and calls the top *n_fatal* of them fatal, so every
predictor gets the same budget of positive calls.

**Commensurability anchor, which gates every comparison below:** through this harness
the physics baseline returns **exactly +0.0906 on 123 pairs**, matching the registered
figure to four decimals on the same pair count. So these numbers are comparable with
+0.091 by construction, not by argument.

| split | pairs | `evo_conservation` score | physics baseline | Q3's published JSD |
|---|---|---|---|---|
| **VALIDATION — the 44 non-test genes** | 93 | **+0.0433** | **+0.1018** | +0.0499 |
| TEST — BRCA1 + HNRNPU + MED12, computed once | 12 | +0.1758 | +0.0808 | +0.1758 |
| all 47 genes | 105 | +0.0584 | +0.0994 | +0.0643 |

Against the **+0.441 POOLED** ceiling (D-030 — pooled over the whole panel, **not** a
per-pair ceiling), the validation score is **9.8%** of the ceiling and physics is
23.1%. A later replicate-based measurement put the ceiling at **+0.7578** (D-057),
against which the validation score is 5.7%; both are shown so the anchor is not
changed silently.

**The three-valued verdict scored as a predictor**, on the rows it committed to
(abstentions dropped from the pair, not filled with a middle rank): **+0.0344** over
the 89 validation pairs it shares with physics, where physics scores +0.1069. That
number is a **floor**, not a ceiling: a 0/1 call is a poor ranker inside an evaluator
that ranks and takes the top *n_fatal*, so ties are broken by row order.

### Read the score honestly

1. **It loses to physics on validation, clearly and on the same 93 pairs.** +0.0433
   against +0.1018. This is the headline and it is a negative result.
2. **The test-gene number is higher, and that is a warning, not a win.** +0.1758 on 12
   pairs beats physics there, but Q3 measured why: HNRNPU supplies six of the ten best
   conservation pairs on the whole panel. Conservation leans on these three genes
   harder than physics does. **Nothing was fitted on either side** — there is no
   fitting step anywhere in this skill — so the asymmetry is composition, not
   memorisation. That distinction is exactly what HIERARCHY.md's two-box design exists
   to make visible, and it would be invisible with one box.
3. **The gate swap has a price, and here it is.** Q3's own published JSD column,
   read straight out of `Q3-conservation_score.csv`, reproduces through this harness to
   the digit: +0.0643 on 105 pairs and +0.0499 on validation, exactly its published
   figures. This skill scores ~0.006 MCC lower because the species gate admits more
   rows than Q3's Neff floor did. That buys coverage from 67.2% to 97.8% and keeps the
   seven conserved genes a Neff floor would have deleted. The trade was decided on the
   rho measurement before any score existed, and it is reported as a cost.
4. **Agreement between this skill and Q3's column is NOT corroboration** (D-034). It
   is the same alignment measured the same way; agreement proves the table was built
   correctly and nothing else.
5. **It is a different witness, measurably, and that is the case for keeping it.**
   Per-pair physics MCC tracks the stop-gain fraction of the fatal set at rho +0.5665 —
   a good part of the physics baseline is a truncation detector. The conservation
   estimators track it at +0.201 and +0.137. A weaker predictor that is **not** partly
   a truncation detector disagrees with physics for reasons that are not gene
   reputation, and that disagreement is the information three tracks exist to produce.
6. **This is a SECOND negative on the sequence side, not a corroboration of the
   first.** D-053's ESM-2 log-likelihood-ratio feature also lost (-0.055 and -0.016).
   Both negatives share the same label set, so they are **not independent with respect
   to a defect in the labels.**

### Why it is not that ESM-2 feature

A **protein language model** is a neural network trained to predict masked amino acids
from sequence context; its **log-likelihood ratio** for a change is how much less
probable it thinks the new letter is. One was added to a fitted rule search on this
project's data and made the rule worse twice (D-053). Three structural differences,
and only the third is a claim about being better:

1. **Nothing is fitted.** No search, no weights learned from labels, no model. Every
   constant was registered from a property of the alignment before any score existed,
   and the whole grid is published so a reader can see the dependence rather than the
   best point.
2. **It abstains.** A language model returns a number at every position whether or not
   evidence exists behind it; **an alignment knows its own depth.** The third verdict
   is that knowledge made explicit, with the numbers that caused it attached.
3. **It is a different witness**, by the rho +0.5665 / +0.201 measurement above.

---

## What it cannot say

Every answer carries this list in its `cannot_say` and `could_not_evaluate` fields, so
the agent never has to infer silence from a missing field.

- **Nothing about which cell line.** The alignment is identical in A375, HAP1, HA1E,
  MELJUSO and OVCAR8, so a context-dependent essentiality is invisible to it.
- **Nothing about whether the change was actually edited.** The assay is **one-sided**:
  a near-zero log fold change is ambiguous between "tolerated" and "never edited", at
  an editing-failure rate of roughly a third (D-045). A cytosine base editor must be
  delivered and expressed, and its deaminase must then catch the target cytosine inside
  the single-stranded bubble that opens when the guide RNA pairs with the opposite
  strand, within a narrow window a few bases from the protospacer adjacent motif. If
  the cytosine sits badly in that window, the cell keeps two wild-type copies and grows
  normally — and the measurement records LFC ≈ 0 for a change **that was never made**.
  So `tolerated_by_evolution` is a statement about vertebrate sequence variation and
  **not** a prediction that the cells live.
- **Nothing about chemistry or geometry.** No charge, side-chain volume,
  hydrophobicity, burial, relative solvent accessibility, pLDDT, hydrogen bond, salt
  bridge or backbone torsion. Those are Track 1, and the two must not be described as
  agreeing — they are deliberately separate witnesses.
- **Nothing at all below the depth floor.** `no_evolutionary_evidence` plus the species
  count and Neff. "This position is not conserved" is never written without its depth
  beside it.
- **Nothing about catalysis.** 0 of 3,537 measured positions in this panel touch a
  UniProt active site (D-015, D-020), so "catalytic loss" is untestable here.
- **Nothing outside the 47-gene panel**, and nothing past the end of a reference
  sequence. Seven panel rows sit one position past the end at the natural stop codon;
  they are refused, never clamped onto the last residue.
- **No hidden operating points.** Both cuts (JSD top third of the gene's readable
  columns; substitution log-odds < -2.0 bits) are printed in every answer as
  `operating_points`. They are operating points, not findings.
- **Nothing about a stop-gain with any measured backing.** The substitution log-odds is
  `None` for `alt_aa = "*"` — never 0 — and the measured score is missense only, so a
  stop-gain verdict rests on the column alone and is flagged unvalidated.
- **Nothing about alignment B's opinion.** B gives depth here; it has not been scored.

---

## How to call it

```bash
# one change
python -P aiscientist/skills/evo_conservation.py \
    --gene SF3B1 --position 625 --ref R --alt H

# the eight self-checks, with what they do not cover printed at the end
python -P aiscientist/skills/evo_conservation.py --self-test

# the grounding statement and the refusal list, alone
python -P aiscientist/skills/evo_conservation.py --grounding
```

```python
import sys; sys.path.insert(0, "aiscientist/skills")
from evo_conservation import call
a = call("SF3B1", 625, "R", "H")     # -> dict with verdict, score, n_eff, reason, …
```

### As a tool for the sandbox's agent

`evo_conservation_adapter.py` serves the skill over the **Model Context Protocol
(MCP)** — a JSON-RPC conversation on standard input and output, in which the client
asks `tools/list` for what exists and then `tools/call` to run one. It has **no
third-party dependency**: the `mcp` package is not installed on this machine, and a
tool that needs an install is a tool that fails inside a sandbox.

```bash
# print the wiring to merge into harness/run_agent.py's --mcp-config
python -P aiscientist/skills/evo_conservation_adapter.py --mcp-config-snippet

# run as the server
python -P aiscientist/skills/evo_conservation_adapter.py --serve-mcp

# one-shot, for a harness that shells out
python -P aiscientist/skills/evo_conservation_adapter.py \
    --json '{"gene":"SF3B1","position":625,"ref_aa":"R","alt_aa":"H"}'

# the tool description the agent will be shown, word for word
python -P aiscientist/skills/evo_conservation_adapter.py --spec
```

`run_agent.py` already starts the agent with one MCP server called `lab` (the sandbox).
Merge the `evo` entry into that object and add `"mcp__evo__*"` to `--allowedTools`; the
tool then appears to the agent as `mcp__evo__evo_conservation`. The adapter adds three
fields to the skill's answer and changes nothing else: `confidence` (a three-level
label from the unweighted species count, with its formula and the detection-floor
confound attached), `could_not_evaluate` (an explicit list for this change), and
`how_to_read_this`.

---

## Files

| file | what it is |
|---|---|
| `evo_conservation.py` | the skill. `call()`, a command-line entry point, and 8 self-checks |
| `evo_conservation_adapter.py` | the harness adapter: tool spec, one-shot CLI, and a dependency-free stdio MCP server. 7 self-checks |
| `evo_conservation_table.csv.gz` | the shipped lookup table: 31,272 positions over 47 genes, 1.03 MB, sha256 in the sidecar. Deterministic, no network needed inside the box |
| `evo_conservation_cuts.json` | the grid point, the background composition, and each gene's JSD top-third cut and readable-column count |
| `evo_conservation_build.py` | rebuilds the table from the alignments. Refuses any gene whose human row fails authentication |
| `evo_conservation_score.py` | the scoring harness. Holds every label and path; the skill holds none |
| `evo_conservation_score.json` | the raw per-pair numbers behind the table above |

## Tests actually run

`evo_conservation.py --self-test`: **ALL 8 PASS** (2026-12-02, python 3.14.2, numpy
2.5.3). `evo_conservation_adapter.py --self-test`: **ALL 7 PASS**, including a real
JSON-RPC conversation against the server in a subprocess. Real output is pasted in each
file's docstring.

**What those 15 checks do NOT cover**, stated because a passing check that is silent
about its blind spots is worse than no check: they do not prove the statistic predicts
lethality (it does not, on validation — that is the score above); no agent has run
inside a real BroadBox session with this adapter attached; the adapter's stdio
transport is tested but `run_agent.py`'s `lab` server uses HTTP, a different code path;
alignment B is never exercised beyond depth; the authentication check would catch a
wrong gene only because the human row disagrees, so a wrong gene whose human row
happened to match would pass; nothing is said about the seven genes whose Ensembl human
protein is a different isoform beyond the positions `difflib` could map; and **no check
here can detect a defect in the screen's labels, which this negative result and
D-053's share.**

## Validation and test split: what was actually done

`HIERARCHY.md` asks for a validation box `ffff-val` with targets disjoint from
`ffff-proto5` (BRCA1, HNRNPU, MED12). **CORRECTED 2026-12-09 (D-546): ffff-val EXISTS and has since tick 9 - it is the box this project is scored on, with targets EEF2, NF1 and FBXO42. The sentence below was true when written and stale for 450 ticks; what survives is the narrower point that this skill's own table covers none of ffff-val's three genes (D-105), so it was never tuned on them.** The claim as written was: **`ffff-val` does not exist yet** — it is an open
item in `BACKLOG.md` ("Blocks all skill tuning") and `starter/sandboxes/` holds
ffff-proto, proto2, proto3, proto4, proto5 and two skeletons, with no ffff-val among
them. The split was therefore applied at the **gene** level over
`features/residue_features.csv`, the project's own curated table built from the public
Hanna 2021 screen — the same public data proto5 was built from.

**What that does not cover.** It is **not** the box's own score. `ffff-proto5`'s
`private/` was **never opened**; the three gene names are known from the **file names**
in that directory. The box holds out particular residues, applies a three-valued label
(0 tolerated / 1 fatal / 2 undetermined, D-045) and scores only the rows the agent
commits to — none of which is reproduced here. So "test score" means "score on the test
box's three target genes, from public data", a weaker claim than the box's own number.
It is reported because the validation-to-test gap is the finding HIERARCHY.md asks for,
and a weaker version of that gap is worth more than none. **Nothing was tuned on
either side; there is no fitting step in this skill at all.**
