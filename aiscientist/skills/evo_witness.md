# `evo_witness` — the two-witness audit

**THE HEADLINE, IN ONE LINE, BECAUSE THE FAILURE CONDITION WAS MET: on the rows where
the evolutionary witness does not abstain it scores mean missense Matthews correlation
coefficient +0.0685 against the physics baseline's +0.0942 on THOSE SAME ROWS, so
this track delivered NO SCORE GAIN.** The abstention does not make conservation
competitive; it makes it honest. What the track did deliver is the second readout,
which is in §5 and §6 and is the part worth reading.

Track 2 (evolutionary, sequence and structure to function). Written 2026-12-02.
Every number below was produced by `evo_witness_score.py` from
`features/baseline.py`'s own evaluator, and is in `evo_witness_score.json`.

**Terms, spelled out, because this page is read alone.** *Missense*: one amino acid
replaced by a different one. *Stop-gain*: a codon turned into a stop signal,
truncating the protein from there on. *MCC*, the **Matthews correlation
coefficient**: a correlation between two yes/no columns that uses all four cells of
the confusion matrix, so a constant answer scores about zero however unbalanced the
classes are — plain accuracy does not have that property and is useless here, because
fatal changes are a 12–15% minority. *Orthologue*: the same gene in another species,
descended from one ancestral gene; *one-to-one* means neither lineage duplicated it.
*Alignment column*: one residue position of the human protein together with whatever
letter each orthologue carries there, so a column is one position's history.
*Entropy* (bits): how unpredictable the letter in a column is — 0 bits when every
species carries the same residue, up to log2(20) = 4.32 bits when all twenty are
equally likely, so LOW means conserved. *Jensen-Shannon divergence*, **JSD** (bits):
how far the column's letter mixture sits from the background mixture of these 47
proteins, so HIGH means the column is picky. *Substitution log-odds* (bits): log2 of
(how often the NEW letter appears in this column ÷ how often it appears in the
background), so −2.0 bits means about four-fold rarer than expected and strongly
negative means the family avoids exactly this change here. *Neff*, the **effective
number of sequences**: the orthologue count after each orthologue's vote is divided
by how many others resemble it. *RSA*, **relative solvent accessibility**: the
fraction of a residue's surface a water molecule can reach, so low means buried in
the core. *pLDDT*: AlphaFold's own per-residue confidence in its PREDICTED structure,
0–100. *LFC*, **log fold change**: how much a population of edited cells shrank over
the screen, on a logarithmic scale, so strongly negative means those cells died.
*Abstain*: returning "I have no evidence" instead of a guess.

---

## 1. What it does

`audit(gene, position, ref_aa, alt_aa)` asks **vertebrate evolution and the physics
baseline about the same amino-acid change** and reports whether they agree, which of
them has evidence behind its answer, and **how often a change in that exact situation
was actually fatal in this screen, with the denominator**.

The evolutionary verdict is three-valued:

| verdict | meaning |
|---|---|
| `fatal_by_evolution` | the column is among the most constrained third of this protein's readable columns **and** this particular replacement is at least four-fold rarer there than background predicts |
| `tolerated_by_evolution` | the column is readable and does not meet that bar |
| `no_evolutionary_evidence` | **the alignment is too shallow here**, or absent. Returned with the species count that caused it. 11.4% of missense rows land here |

**Why this and not a fourth conservation score.** The conservation verdict itself is a
sibling deliverable (`aiscientist/skills/evo_conservation.py`, same registered grid
point, same species depth gate). Duplicating it would produce two numbers from one
alignment and walk straight into the rule `HIERARCHY.md` states explicitly: *two
agreeing estimates built the same way are one estimate*. What had **not** been built
is the thing that reads the two witnesses together and prices their disagreement.

## 2. What it is grounded in

- **The evolutionary side**: one-to-one vertebrate orthologue protein alignments from
  **Ensembl Compara**, fetched 2026-12-02 by
  `aiscientist/track1-firstprinciples/Q3-fetch_orthologs.py`, projected onto the
  screen's own residue numbering and authenticated character-for-character against
  `features/reference_sequences.json` for **47 of 47 genes**. 3,658 distinct measured
  changes have a column; **3,246 (88.7%) clear the depth gate**. Lookup table
  `data/evo_witness_table.csv`, sha256
  `09f823f6b9363fd2d156f3b701123170a043f382a42b9bbfb04a436f907c8ec8`, built by
  `evo_witness_build_table.py`. Read method for the alignments: FULL (the files
  themselves). Read method for the Compara and Pfam runtime facts quoted in §7:
  PART, from `aiscientist/track2-evolutionary/RUNTIME-VERDICT.md`.
- **The physics side**: `features/baseline.py`'s `score_physics`, **imported and
  called unchanged**, over `features/residue_features.csv`. Nothing is
  re-implemented, so the two sides of the audit cannot drift apart.
- **The grid point**: identity threshold 0.80, gap cut 0.50, pseudocount 1.0,
  background = the amino-acid composition of the 47 human reference sequences. Four
  of Q3's five registered defaults, each argued from the alignment's own properties
  rather than chosen by score (`Q3-sweep.md`).
- **The one change to that grid point, and why.** Q3's fifth default is a floor on
  the *effective* sequence count. Across the 47 genes that quantity correlates
  **+0.8852** with an independent measure of conservation and only +0.1519 with
  protein length, so a floor of 3 declares every measured column of KRAS (Neff 1.00),
  NRAS (1.01), MED12 (1.90), PIK3CA (1.99), SF3B1 (2.46), RPS20 (2.20) and SNRPD1
  (2.22) too shallow — small GTPases, a ribosomal protein, a spliceosome subunit —
  while the fast-evolving genes pass easily. **The mechanism:** identity reweighting
  divides each orthologue's vote by the number of orthologues similar to it, *assuming*
  similarity means redundant sampling; in a conserved protein the orthologues are
  similar *because* the protein is conserved, which is the signal. That is D-038's
  protein-length confound in a new quantity — **a gate introduced as a safeguard
  became a selector on the property under study**. The gate here is the
  **unweighted count of distinct species in the column, floor 20** (rho −0.1701 with
  the same conservation measure), plus gap fraction ≤ 0.50.
  *The general principle, worth carrying out of this project:* a redundancy
  correction is valid only where redundancy and signal have **different causes**, and
  that condition must be measured, not assumed. The same trap sits in survey
  weighting that down-weights an over-represented group which is also genuinely
  uniform in its answers, and in any importance weighting applied to correlated data.
  (Measurement: `Q3-SPEC-worker.md` §3, read FULL.)

## 3. The score — four numbers from one evaluator

`features/baseline.py`'s `evaluate` / `mcc` / `confusion` / `control_thresholds` /
`score_physics`, imported unchanged. **Missense only.** Gate **fatal ≥ 5 and total ≥
20**. One pair = one gene × editor × cell line. Success and failure were registered
before the run and are printed by the script above its own results.

| # | predictor | mean MCC | pairs | % of the POOLED ceiling |
|---|---|---|---|---|
| **(1)** | evolution, **ALL rows**, abstentions filled at the pair median | **+0.0670** | 123 | 15.2% |
| (1b) | physics on those same ALL rows | +0.0906 | 123 | 20.5% |
| **(2)** | evolution, **NON-ABSTAINED rows only** | **+0.0685** | 119 | 15.5% |
| **(3)** | **PHYSICS ON THOSE SAME NON-ABSTAINED ROWS — the control** | **+0.0942** | 119 | 21.4% |
| **(4)** | the two as an **UNFITTED equal-weight rank sum** | **+0.1003** | 119 | 22.7% |

- **Abstention fraction: 11.4%** of missense rows (2,232 of 19,578). Inside the
  scored pairs, 11,427 of 13,505 rows are retained, so the retained rows are most of
  the data — the one clause of the success criterion that passed.
- **(2) − (3), paired per pair: −0.0257**, per-pair spread sd **0.1794**, standard
  error 0.0164, 95% CI [−0.0580, +0.0065]. Sign test: physics better on **60** pairs,
  evolution better on **36**, tied 23.
- **(4) − (3), paired: +0.0061**, better on 42 pairs and worse on 45 — indistinguishable
  from no effect, exactly as a rank sum of a weaker and a stronger witness should be.
- The **+0.441 ceiling is POOLED over the whole panel** (D-030) and is **not** a
  per-pair ceiling, so the percentages are orientation, not a matched fraction.
  D-057 later measured **+0.7578** from a true replicate; against that, (3) is 12.4%.

**Verdict: (2) DOES NOT EXCEED (3). The registered failure condition is met and this
track delivered no score gain.** (1b) is also the commensurability check: physics
scores +0.0906 through this wrapper on 123 pairs, which is the number
`features/constant_sweep.md` records at the same gate, to four decimal places — so
these numbers are comparable with +0.091 by construction and not by argument.

## 4. The four confound checks, and what each does not cover

**1 — variant type. It is NOT a stop-gain detector.** rho(per-pair MCC, stop-gain
fraction of the **fatal set**) over 132 pairs: **evolution +0.1792, physics +0.5627**.
The physics figure independently reproduces D-023's +0.567 (different code, same
data), which is evidence the check is implemented correctly rather than merely
running. So the weaker witness is the one less contaminated by recognising which
genes' truncations are lethal — which is gene reputation, not residue reasoning.
*Does not cover*: whether the missense signal itself is positional rather than
chemical.

**2 — protein length. It is not a length proxy.** rho(evolution MCC, log10 length)
**−0.0594**, physics +0.0362, rho(delta, length) −0.0327, on 119 pairs. Terciles
(218–760 / 760–1068 / 1068–3418 aa, 39/39/41 pairs): evolution +0.0308 / +0.1283 /
+0.0475, physics +0.0786 / +0.1209 / +0.0837. The middle tercile is highest for both,
which with ~39 pairs per cell is within noise and is **not** claimed as a finding.
*Does not cover*: within-gene position. A score could still be reading *where* in a
protein a change sits in a way that correlates with whether the edit was made at all.

**3 — RSA band. It is NOT burial re-expressed, and this is where it wins.** Inside a
band burial cannot vary, so anything the score still achieves is not burial.

| band | missense rows | pairs | evolution | physics | paired delta |
|---|---|---|---|---|---|
| buried, RSA < 0.25 at pLDDT ≥ 70 | 4,853 | 47 | +0.0679 | **+0.1280** | −0.0601 |
| **exposed, RSA ≥ 0.25 at pLDDT ≥ 70** | 4,732 | 24 | **+0.1004** | **−0.0141** | **+0.1145** |
| no confident structure (pLDDT < 70 or missing) | 7,761 | 49 | +0.0686 | +0.1043 | −0.0357 |

Evolution is **not flat** across bands and is **near-identical in the two bands where
physics differs most**, so the two tracks are not one witness. The interesting cell is
the surface: **physics is at −0.0141 there, because its terms are burial terms**, and
evolution is at +0.1004. *Does not cover*: 24 pairs is a lead, not a result. Q3
declared the same band UNDETERMINED on 11 pairs and was right to; 24 pairs with a
residual spread near 0.18 cannot separate "evolution works on the surface" from
"this band is noisy in evolution's favour this time". It is one label set and one
alignment source. **It is the single most testable thing this track produced.**

**4 — per protein. The result is not pooled-only in either direction.** Evolution
beats physics on **10 of 24** genes, so neither the loss nor the band win is one
gene's reputation. Fatal counts are printed first, because a high MCC on few fatal
calls is noise wearing a result's clothes.

| gene | pairs | rows | **fatal** | evolution | physics | delta |
|---|---|---|---|---|---|---|
| HNRNPU | 6 | 378 | **94** | +0.2720 | +0.0178 | **+0.2542** |
| ARNT | 6 | 564 | **39** | +0.1978 | −0.0517 | +0.2495 |
| SF3B1 | 6 | 569 | **152** | +0.2739 | +0.0449 | +0.2289 |
| PAX8 | 1 | 75 | **5** | +0.1429 | −0.0714 | +0.2143 |
| ERBB2 | 1 | 188 | **11** | +0.0344 | −0.0621 | +0.0965 |
| NF2 | 4 | 212 | **25** | +0.0483 | −0.0457 | +0.0940 |
| PIK3CA | 6 | 444 | **109** | −0.0108 | −0.0730 | +0.0623 |
| HPRT1 | 5 | 100 | **30** | +0.1310 | +0.0927 | +0.0382 |
| NFE2L2 | 6 | 276 | **68** | −0.0192 | −0.0559 | +0.0367 |
| KPNB1 | 6 | 420 | **109** | +0.1027 | +0.0783 | +0.0244 |
| TNFSF10 | 2 | 42 | **10** | +0.2125 | +0.2125 | +0.0000 |
| BRCA1 | 6 | 473 | **106** | +0.0367 | +0.0690 | −0.0323 |
| NF1 | 6 | 858 | **151** | −0.0316 | +0.0263 | −0.0578 |
| SLC25A28 | 4 | 188 | **39** | +0.1540 | +0.2214 | −0.0674 |
| MED12 | 6 | 1,619 | **140** | +0.0891 | +0.1609 | −0.0718 |
| BRCA2 | 6 | 876 | **338** | −0.0279 | +0.0820 | −0.1099 |
| TFRC | 6 | 276 | **67** | +0.1091 | +0.2265 | −0.1174 |
| POLR1C | 6 | 258 | **45** | −0.1658 | −0.0333 | −0.1326 |
| CUL3 | 6 | 270 | **92** | +0.1106 | +0.2489 | −0.1383 |
| SOX10 | 1 | 62 | **7** | +0.0338 | +0.1948 | −0.1610 |
| PEX6 | 6 | 969 | **35** | +0.1099 | +0.2917 | −0.1818 |
| EEF2 | 5 | 600 | **119** | −0.0238 | +0.1729 | −0.1967 |
| FBXO42 | 6 | 606 | **75** | −0.0218 | +0.1783 | −0.2001 |
| PELP1 | 6 | 1,104 | **64** | +0.0036 | +0.2387 | −0.2351 |

Note **SF3B1 at +0.2739 on 152 fatal calls across 6 pairs**. Under Q3's effective-count
floor, `Q3-scoring.md`'s per-pair table (read FULL) shows coverage **0.0** for every
SF3B1 pair — all 120 of its measured columns failed that floor, so the gene had no
conservation score at all. Changing the gate from the effective count to the species
count turned a gene that was unscorable into the track's third-best. That is the §2
argument paying off, measured.

**Leakage control.** With `ffff-proto5`'s three target genes (BRCA1, HNRNPU, MED12)
removed: evolution **+0.0571**, physics **+0.0963**, delta **−0.0392** on 101 pairs.
Evolution leans on those three harder than physics does — HNRNPU is its best gene — so
the gap *widens* when they go. The three names are known from the **file names** in
that directory; **no file in `private/` was opened and the box was never run**.

## 5. Second readout — the agreement grid, with denominators

11,427 missense rows inside the 119 scored pairs, 1,930 fatal, **base rate 16.89%**.
The physics call is the pair's own budget-matched cut, which is `baseline.py`'s
operating point, so no new cut is invented.

| physics | evolution | rows | % of rows | fatal | fatal rate | vs base |
|---|---|---|---|---|---|---|
| tolerated | tolerated | 7,880 | 69.0% | 1,091 | 13.85% | 0.82× |
| tolerated | **fatal** | 1,617 | 14.2% | 235 | **14.53%** | **0.86×** |
| **fatal** | tolerated | 1,478 | 12.9% | 435 | 29.43% | 1.74× |
| **fatal** | **fatal** | 452 | 4.0% | 169 | **37.39%** | **2.21×** |

Two things an agent needs, and the second is the one that costs this track something:

1. **Agreement is worth something.** Both-fatal reaches **2.21×** the base rate
   against physics-alone at 1.74×. On 452 rows, that is the one place the second
   witness earns its keep as a *confirmer*.
2. **Where physics says tolerated, an evolution "fatal" call is worthless.** 1,617
   rows at **14.53%**, which is **below** the 16.89% base rate (0.86×). Evolution
   cannot rescue a row physics has passed over. That is the measured version of the
   score result, and it is a sharper statement than the MCC.

## 6. Second readout — cell 1 of the agenda, which audits an INPUT

The agenda asked about one cell specifically: **physics says fatal from a buried polar
introduction** (a polar group forced into the greasy core; 2.29× enriched among fatal
missense over 14,059 rows, D-306) **while evolution says tolerated**. Two causes were
proposed, and both are checkable in one query: either the burial call is wrong because
the structure is PREDICTED with low pLDDT or sits in a disordered stretch, or the
alignment is shallow or has pulled in paralogues with different packing.

Among the 11,427 scored non-abstained missense rows there are **379** buried polar
introductions with a confident structure, and 398 if pLDDT is ignored — so only **19**
burial calls would ever rest on a structure the model is not confident in.

| | rows | fatal | fatal rate | pLDDT median (min) | species in column, median (min) | gap fraction median | alignment rows median |
|---|---|---|---|---|---|---|---|
| **CELL 1**: buried polar, evolution says **tolerated** | **238** | 81 | **34.03%** | 91.6 (72.8) | 168 (109) | 0.0413 | 173 |
| agreement: buried polar, evolution says **fatal** | 141 | 42 | 29.79% | 91.6 (73.5) | 162 (104) | 0.0275 | 169 |
| all scored non-abstained missense rows (yardstick) | 11,427 | 1,930 | 16.89% | 81.7 (20.1) | 162 (68) | 0.0708 | 173 |

**Both proposed explanations fail, and the failure is the finding.**

1. **The low-pLDDT route is closed by construction.** `features/baseline.py` already
   requires pLDDT ≥ 70 before it will call any residue buried, and in cell 1 the median
   is **91.6** with a minimum of **72.8** — higher than the panel's 81.7. The structure
   is not the weak link. (It is still a *predicted* structure, and "buried" is still a
   **computed** label; the point is only that the model is confident.)
2. **The shallow-alignment route fails too, in the opposite direction.** Cell 1's
   columns are **deeper and cleaner** than the panel's: 168 species against 162, gap
   fraction 0.0413 against 0.0708. A paralogue-contamination story would have to
   explain why the *better* alignments are the ones that get it wrong.
3. **So the honest reading is that evolution's "tolerated" call is simply wrong here.**
   Cell 1's fatal rate, **34.03% on 238 rows**, is *higher* than the agreement cell's
   **29.79% on 141 rows**, and both are about twice the base rate. When the two
   witnesses disagree about a buried polar introduction, **follow physics**. The
   adapter tells the agent exactly that.

*What §6 does not cover.* Both cells rest on the same contaminated negative class: at
an editing-failure rate near a third (D-045), a large minority of the non-fatal rows
are changes that were never made, so every rate here is a **lower bound** on the fatal
fraction of rows that were actually edited. Cell 1 is also 54 MED12, 40 EEF2 and 36
PIK3CA rows out of 238, so three genes carry over half of it and a per-gene check of
this cell has not been run. And "buried polar introduction" is `baseline.py`'s own
operationalisation (RSA < 0.25 at pLDDT ≥ 70 with hydropathy delta < −3), not a
measurement of a polar group's position.

## 7. What it cannot say

1. **It is not a better predictor.** See §3. Use it for the disagreement, not the score.
2. **It cannot distinguish a tolerated change from one that was never made.** The assay
   is one-sided (D-045). Every "tolerated" on either side, and every fatal rate in §5
   and §6, inherits that.
3. **Nothing about a cell line, on either side.** Essentiality is a property of the
   cell (D-016); only the *labels* are per cell line.
4. **One alignment source, measured three ways — not three witnesses** (D-034). It
   samples only vertebrate time and carries no chemistry or geometry of its own.
   53.65% median Pfam domain coverage means a family-based second alignment would be
   silent for about half the panel's positions, so the second sequence witness this
   track needs does not exist yet.
5. **Every structure is PREDICTED**, every "buried" is a COMPUTED label, every time.
6. **`subst_logodds` is undefined for a stop-gain** (a stop signal is not an amino acid
   and has no column frequency): None, never 0. The score is missense-only on purpose
   (D-023).
7. **There is no held-out box number.** `ffff-proto5` was never run and its `private/`
   never read. **CORRECTED 2026-12-10 (D-559): ffff-val EXISTS and has since tick 9 (targets EEF2, NF1, FBXO42). The sentence below was true when written and stale for over 450
   ticks; what survives is that THIS skill was never scored on it.** The claim as written
   was: ~~`ffff-val` does not exist yet (`aiscientist/BACKLOG.md`)~~, which is why §3 is a
   panel number with a leakage control rather than a validation score. Per `HIERARCHY.md`
   rule 1, a test score must be reported beside it now that a box exists.
8. **Nothing here tests the alignment itself** — only the statistic *given* the
   alignment.

## 8. How to call it

```
# the skill
python -P aiscientist/skills/evo_witness.py --gene MED12 --position 261 --ref C --alt Y
python -P aiscientist/skills/evo_witness.py --selftest          # 7 tests, all pass

# the harness adapter: one JSON object in, one JSON object out
echo '{"gene":"MED12","position":261,"ref_aa":"C","alt_aa":"Y"}' \
  | python -P aiscientist/skills/adapters/evo_witness_adapter.py

# rebuild the lookup table from the alignments (needs C:\Temp\ffff-track2\msa)
python -P aiscientist/skills/evo_witness_build_table.py

# re-measure everything in this document
python -P aiscientist/skills/evo_witness_score.py
```

The adapter also exposes `TOOL_SCHEMA` (the JSON-schema tool definition the Anthropic
tool-use API and a Model Context Protocol server both take), `call(**kwargs)` and
`tool_card()`. Running it on a terminal with no standard input prints the card instead
of hanging.

`position` is numbered along the sequence **this screen** counts along, which is not
always the UniProt canonical isoform: BRCA1 is `P38398-7`, HNRNPU `Q00839-2`, NF1
`P21359-2`, PELP1 `ENSP00000301396` (D-300). `ref_aa` is required and keys the lookup,
so a wrong reference residue returns "no row" rather than a wrong number.

## 9. Files

| file | what it is |
|---|---|
| `aiscientist/skills/evo_witness.py` | the skill; `audit()` plus a CLI and a 7-test self-test |
| `aiscientist/skills/adapters/evo_witness_adapter.py` | the harness adapter: `TOOL_SCHEMA`, `call()`, stdin/stdout bridge |
| `aiscientist/skills/evo_witness_build_table.py` | rebuilds the alignment lookup table at the §2 grid point |
| `aiscientist/skills/data/evo_witness_table.csv` | 3,658 changes × 47 genes, sha256 `09f823f6…` |
| `aiscientist/skills/evo_witness_score.py` | the four numbers, the four confound checks, both second readouts |
| `aiscientist/skills/evo_witness_score.json` | every number in this document, including all 119 per-pair rows |
| `aiscientist/skills/data/evo_witness_cells.json` | the cell calibration the skill serves at call time |

**Self-test output, 2026-12-02** (`python -P aiscientist/skills/evo_witness.py --selftest`):

```
[1/7] lookup table integrity............. PASS  3658 changes, 47 genes, sha256 09f823f6...
[2/7] sign convention.................... PASS  most-conserved column: entropy 0.145 bits (low), jsd 0.810 bits (high)
[3/7] stop-gain log-odds is None......... PASS  388 stop-gain rows, 0 with a numeric subst_logodds
[4/7] gate is species, not neff.......... PASS  SF3B1 120/120 columns pass the species gate, 0/120 pass neff>=3
[5/7] abstention actually fires.......... PASS  412 of 3658 changes abstain (11.3%)
[6/7] physics is imported unchanged...... PASS  score_physics on a known stop-gain returns 3.0
[7/7] no label leakage in this file...... PASS  0 reads of lfc/fatal/truth
all 7 passed
```

**What the self-test does not cover.** It checks the table, the signs, the gate, that
the abstention fires, that the physics function is the imported one, and that this file
reads no label. It does **not** check that the alignments are the right proteins — that
is asserted inside the builder, which raises rather than warns if a human alignment row
disagrees with `features/reference_sequences.json`, and it is the only reason a
gene-symbol lookup returning FASN for FAS and SF3B2 for SF3B1 was ever caught. It does
not check accuracy; §3 does that, and §3's answer is that this witness is the weaker
one.
