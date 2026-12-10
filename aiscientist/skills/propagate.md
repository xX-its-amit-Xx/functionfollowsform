# `propagate` — residue → sub-interactome → line-specific route

Track 3, question 4. Worker build, 2026-12-02. Files:
`aiscientist/skills/propagate.py`, `aiscientist/skills/adapters/propagate_adapter.py`,
`aiscientist/skills/propagate_eval.py`, `aiscientist/skills/propagate_eval.json`.

---

## Terms, before anything else

A document is read alone, so every abbreviation is spelled out here even if an earlier
report expanded it.

- **LFC**, *log fold change*. The screen puts a library of guide RNAs into a population of
  cells, lets it grow, and sequences the barcodes before and after. LFC is log₂(after /
  before) for one guide. A guide whose cells died or stopped dividing loses barcode share,
  so **fatal means LOW (negative) LFC**. Every sign in this document follows that.
- **MCC**, *Matthews correlation coefficient*. A yes/no prediction score built from all four
  cells of the confusion matrix (true and false positives, true and false negatives). +1 is
  perfect, 0 is chance, −1 is inverted. Unlike accuracy it cannot be gamed by always saying
  "not fatal" when most rows are not fatal.
- **Spearman correlation**. Pearson's correlation computed on *ranks* instead of raw values.
  It asks "do these two rise together", without assuming a straight line.
- **Partial correlation**. The correlation between two things after removing the part of
  each that a third thing explains. Used here to take **protein length** out, because D-038
  measured every per-gene criterion this project built as downstream of length at Spearman
  +0.844, and nine confident conclusions were retracted as that artefact.
- **Chronos gene effect** (DepMap). How much CRISPR-knocking-out one whole gene slows one
  cell line. 0 = no effect, about −1 = typical for a gene essential in nearly every cell,
  more negative = more essential.
- **RSA**, *relative solvent accessibility*. The side chain's exposed surface area divided
  by the area the same amino acid exposes when the chain is unfolded. Near 0 = buried in the
  protein's oily core; near 1 = sitting on the surface in water.
- **pLDDT**, *predicted local-distance difference test*. AlphaFold's own 0–100 confidence
  that it placed this residue correctly. A long low-pLDDT stretch usually means the protein
  is disordered there — no fixed shape at all.
- **PDBe**, *Protein Data Bank in Europe*: the archive of experimentally determined protein
  structures. **UniProt**: the reference protein-sequence database; an *accession* such as
  `P27540` names one protein from one species. **taxid**: NCBI taxonomy identifier; `9606`
  is *Homo sapiens*.
- **Read method**: how a source was actually consulted — FULL, PART, SCAN, ABSTRACT,
  SUMMARY, SECONDHAND, NOT-OPENED. Every claim the tool emits carries one.

---

## What it does

Given **one amino-acid change in one named cell line** (`HAP1`, `MELJUSO`, `OVCAR8`, `HA1E`,
`A375`), it answers four questions in a chain and refuses loudly wherever a link is missing:

1. **Which observed contacts sit at this residue?** From deposited PDBe structures, via
   `features/interface_residues.csv`.
2. **Which partner proteins do those contacts serve?** Admitted only if the *accession*
   resolves at UniProt **and** taxid is 9606 **and** there is a primary gene name mapping to
   a single Ensembl gene **and** a dependency value exists for the requested line. Matching
   is on the accession, never the name: "Aryl hydrocarbon receptor" appears in this data as
   pig `I3LF82` (23 ARNT residues), mouse `P30561` (6) and human `P35869` (5), and matching
   on the name would score 23 ARNT residues against *human* AHR dependency.
3. **Does this line depend on those partners?** `dependency = max(0, −gene_effect)`. Source:
   our own base-editing screen's nonsense-minus-silent contrast for the six partners that
   are also panel genes (BAK1, BAX, BCL2L1, KRAS, MCL1, NF1), otherwise DepMap Chronos via
   Open Targets. Three of the six rest on 1, 2 and 3 stop-gain guides and are returned with
   `low_n_do_not_quote: true`.
4. **What route connects them?** Provisional, from the partner's own identity only.

**Mechanistically, in one sentence:** a residue buried in the contact patch between two
proteins contributes side-chain atoms that pack against the partner's surface — a charge
pairing, a hydrogen bond, a shape that fits. Substituting it can remove that contribution,
the two proteins bind more weakly, the complex spends less time assembled, and whatever the
complex does happens less. The chain this tool states is **residue → contact → partner →
does this line need that partner**. The arrow it *cannot* state is the one in the middle:
whether the substitution actually broke the contact. The same principle is why a single
amino-acid change in haemoglobin's β chain (Glu6 → Val) is enough to cause sickle-cell
disease: one surface residue's charge swapped for an oily one creates a sticky patch, the
molecules polymerise, and the cell deforms. One residue, one contact, a whole phenotype —
and knowing the residue sits in a contact never tells you the contact failed.

---

## What it is grounded in

| source | what is taken | read method |
|---|---|---|
| `aiscientist/track3-network/data/propagation.csv` (16,322 rows) | the chain precomputed, gene-line means, proto5 flags | FULL by script |
| `aiscientist/track1-firstprinciples/T3-Q4-partner_essentiality.csv` (206 partners) | partner class, species, Ensembl gene, Chronos effect, our-screen effect, guide counts | FULL by script |
| `features/interface_residues.csv` (3,552 residues, 406 with a partner) | which partners sit at which residue | FULL by script, **one hop SECONDHAND** — no PDB entry was opened, the PDBe Graph API was not called in this unit |
| `aiscientist/track3-network/data/cell_line_switch.csv` (Q2, 5 rows) | per-line p53 and BAX/BAK route permission, quoted verbatim | FULL by script |
| `aiscientist/track3-network/data/scorability.csv` (Q1, 21,000 rows) | whether the instrument could attribute this change at all | FULL by script |
| `features/reference_sequences.json` | protein length; four genes are **not** UniProt canonical (BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396; D-300) | FULL by script |
| `features/residue_annotation.csv` | RSA and pLDDT, **evaluation only**, from AlphaFold **PREDICTED** structures | FULL by script |

No network call at run time. The skill is pure standard library and works offline inside
the box. DepMap's own portal was **NOT-OPENED**: it served a Cloudflare bot check on
2026-12-02 and the standing rule is to stop there, so no DepMap release version can be
stated. Cite Pacini et al. 2021, *Nature Communications*.

---

## How to call it

```bash
# the skill
python -P aiscientist/skills/propagate.py --gene ARNT --position 136 --ref V --alt I --cell-line A375
python -P aiscientist/skills/propagate.py --gene BAX --position 20 --ref M --alt T --cell-line HAP1 --brief
python -P aiscientist/skills/propagate.py --selftest

# the harness adapter: three ways
python -P aiscientist/skills/adapters/propagate_adapter.py --describe
python -P aiscientist/skills/adapters/propagate_adapter.py --selftest
echo '{"gene":"BAX","position":20,"ref_aa":"M","alt_aa":"T","cell_line":"HAP1"}' \
  | python -P aiscientist/skills/adapters/propagate_adapter.py
```

In Python: `from propagate import propagate` → a dict with the specification's keys
(`abstain`, `abstain_reason`, `partners`, `partner_essentiality_in_line`,
`partner_essentiality_source`, `propagation_score`, `score_minus_gene_mean`, `route_id`,
`route_bank_status`, `cell_line_switch_measured`, `evidence`, `cannot_say`) plus named
extras. **`cannot_say` is non-empty on every call, including successful ones** — 15 to 17
clauses depending on the row.

For a tool registry: `from propagate_adapter import TOOL` gives
`{name, description, input_schema, handler}`. For a FastMCP-style server:
`register(server)`.

---

## Its score, and why there is no validation number

**It is not a predictor, and that is a measurement.** All five prespecified tests are in
`propagate_eval.py`, re-runnable in about 90 seconds:

```
python -P aiscientist/skills/propagate_eval.py --perms 500 --out aiscientist/skills/propagate_eval.json
```

Scored set: the 44 non-test genes of our own panel, 13,946 rows, **1,297 reached (9.3%)**,
217 of those fatal (16.73%). Fatal threshold is the 5th percentile of non-targeting control
guides per line (HAP1 −0.836, MELJUSO −0.832, OVCAR8 −0.892, HA1E −0.640, A375 −0.930).

| test | measured | bar | verdict |
|---|---|---|---|
| **T1** partial Spearman(`score_minus_gene_mean`, LFC \| protein length), n 1,297 | **+0.0403** | negative and \|rho\| > 0.0777 | **FAIL** — wrong sign *and* below the limit detectable at 80% power |
| **T2** shuffled-partner null, 500 perms, seed 20261202 | real +0.0403, null mean +0.0027, 2.5/97.5 = −0.0470/+0.0524, real at **percentile 0.936** | outside the 2.5–97.5% band | **FAIL** |
| **T3** within-(gene, line) fixed-budget MCC vs a **random-ranking** null | real **+0.0380** (tp 57 fp 160 tn 552 fn 160); null mean **+0.0769**, 97.5th +0.1342; real at **percentile 0.102** | above the null's 97.5th | **FAIL** — random ranking beats it |
| **T4** per-pair rho, each with its fatal count | 100 pairs with n ≥ 4, **19** with ≥ 5 fatal calls; mean rho −0.0634 (−0.0669 on the ≥5-fatal pairs) | no bare maximum | reported; the largest \|rho\| is **SNRPD1/OVCAR8 −0.8944 on 4 rows with ZERO fatal calls**, which is the trap |
| **T5** partial Spearman(centred partner count, LFC \| RSA, pLDDT) — **the queen specified it and did not run it** | see below | decides network vs burial | **ran; answer below** |

T1, T3 and T4 reproduce the queen's figures to four decimals (+0.0403, +0.0380, −0.0669,
SNRPD1/OVCAR8 −0.894 on 4 rows), which is the check that this build implements the rule the
curated table was built with. T2's null band is **narrower** than the queen's
(−0.0470/+0.0524 against her −0.1332/+0.0833) because this file's shuffle is a different,
tighter null: it keeps every marginal (gene, cell line, LFC, partner pool) and permutes only
which row gets which admitted-partner list. Both nulls give the same verdict. The percentile
differs (0.936 here, 0.868 hers) and the two numbers are not interchangeable.

**So the kill criterion fired, and `propagate` ships as a task-3 mechanism annotator and the
cell-2 veto, not as a predictor.**

**There is no validation score and no test score for this skill.** CORRECTED 2026-12-10 (D-559): ffff-val EXISTS and has since tick 9 (targets EEF2, NF1, FBXO42). The reason given here - that the box did not exist - was true when written and stale for over
450 ticks. The true statement is narrower: this skill was never scored against it.
The scored set above is our own panel minus BRCA1, HNRNPU and MED12 — it shares instrument,
library and cell lines with the test box, so it is a *weaker* check than a held-out box, in
the direction that flatters the skill. Nothing was tuned on `ffff-proto5`; its 2,376 rows
are quarantined by assertion and its `private/` was never opened.

**No number here may be compared with the +0.091 physics baseline or the pooled ceiling**
(+0.7578 measured from a true replicate, commit 675fd99, superseding the brief's +0.441).
T3's +0.0380 is a *within-group fixed-budget* MCC on 1,297 reached rows; the baseline and
the ceiling are whole-panel missense MCCs. They are different measurements and putting them
in one sentence would be the tenth retraction.

### T5, the new result

On the 1,297 reached rows, the gene-and-line-centred count of named human partner mentions
at the residue:

| controls | rho |
|---|---|
| none | **−0.0847** |
| protein length | −0.0733 |
| RSA alone | −0.0888 |
| pLDDT alone | −0.1036 |
| **RSA and pLDDT (the test)** | **−0.1019**, n 1,232 |

**Burial does not explain it.** The association does not shrink when predicted burial and
disorder are partialled out — it grows slightly. That is the *opposite* of what D-306 made
the favourite (buried polar group 2.29×, buried bulk 2.15×, protein-protein interface only
1.15×).

Three reasons that is still not a feature, and the reason it does not ship:

1. **The same count fails the fixed budget.** MCC **+0.1041** (tp 68 fp 149 tn 563 fn 149)
   against a random-ranking null of mean **+0.0769** and 97.5th +0.1342, real at percentile
   **0.748**. It has the right sign on a rank correlation and still cannot pick which rows
   die.
2. **The sign flips with the set.** Over all 13,946 scored rows the same statistic is
   **+0.0473** — the opposite sign. The reached set is selected on *having an admitted human
   partner*, which is selection on the variable itself, so the negative value holds only
   inside that selection.
3. **The measure moves the number.** Counting *all* named partner mentions (human or not)
   gives −0.1234 on the same rows instead of −0.0847. Three count measures, three numbers;
   the measure belongs beside the number every time.

**What T5 does not cover.** RSA and pLDDT come from AlphaFold **PREDICTED** structures, so
this partials out *predicted* burial, not measured burial. A partial correlation removes only
the monotone-in-ranks part, so a non-monotone burial effect survives it and would be misread
as network. And neither RSA nor pLDDT is the quantity D-306 actually measured — this is a
proxy for the rival explanation, not the rival explanation itself.

---

## What it cannot say

Ordered by how badly a reader could be misled. The full 14-clause version is section 6 of
`T3-Q4-DATA-PROVENANCE.md`; these are the ones this build enforces in code.

1. **It cannot say network propagation predicts lethality** — three measures say no (above).
2. **It equally cannot say propagation does NOT predict lethality.** 1,297 rows, on a
   one-sided assay where a near-zero reading is ambiguous between tolerated and never
   edited at an editing-failure rate of roughly a third (D-045), and where 28.4% of
   mutation-bearing guides make more than one predicted edit. The honest statement is *no
   demonstrable within-gene association at |rho| ≥ 0.078, on 1,297 rows, by three measures*.
3. **It says nothing about 90.7% of scorable rows and 94.5% of test-box rows, and nothing at
   all about HNRNPU** — 0 of 87 measured positions there carry an observed biological
   interface. Six panel genes have no partner structure data at all: HNRNPU, PAX8, PEX10,
   PEX6, SLC25A28, SOX10. **An abstention is not evidence of tolerance.**
4. **A zero in the partner count is not an absence of partners.** It means no deposited
   structure places a partner there — a property of what has been crystallised. And 24.7% of
   the partner mentions that *do* exist point at a non-human orthologue, a nucleic acid, a
   synthetic ligand or a bucket called "Other".
5. **It does not show a contact was LOST.** It shows the residue participates in one.
   Co-participation is not causation, and the arrow from "this residue changed" to "this step
   fails" is exactly the claim no database supplies.
6. **It cannot assign a route.** Q3's route bank does not exist. Every `route_id` is
   provisional, derived from the partner's own identity, and `R-UNASSIGNED` for 1,322 of the
   1,427 reached rows.
7. **It cannot distinguish death from arrest, senescence, differentiation or slower
   division.** A pooled screen counts barcodes (D-018). Nothing licenses the word
   "apoptosis" about any row, *including* the rows whose provisional route id contains it.
8. **It cannot claim independence from DepMap.** 158 of 164 partners and 1,375 of 1,427
   reached rows are DepMap, and Q2's cell-line switch comes from the *same* DepMap source —
   so Q2 agreeing with this tool is one estimate stated twice, not corroboration (D-034).
   Our screen's stop-gain-minus-silent measure is a *different quantity* from a knockout gene
   effect, and for BCL2L1 the two disagree in 2 of 5 lines, unexplained.
9. **The cell-line switch is recorded, not applied, and it is CITED.** It filters nothing
   here. Q2 reports every line as "PRIMED (cited) … NOT ESTABLISHED by our own screen",
   because once each line's dynamic range is divided out the between-line intervals all
   overlap. **The specification's key name `cell_line_switch_measured` is therefore wrong,
   and this build fills it with Q2's own verdict text (which says so) rather than the stale
   propagation-table column — that column is kept under
   `cell_line_switch_deprecated_propagation_column` so the change is visible.**
10. **MELJUSO's p53 status is a database being silent, not a wild-type call.** The tool
    quotes Q2's refusal to veto there and never converts the silence into permission.
11. **Three partner dependencies may not be quoted as measurements** — MCL1, KRAS and BAK1
    rest on 1, 2 and 3 stop-gain guides. D-308 withdrew a +0.586 result built on 3 fatal
    calls. Those rows return `low_n_do_not_quote: true`.
12. **`propagation_score` must never be scored.** Spearman +0.1332 with protein length and
    −0.1315 with LFC — almost the same size, so its whole apparent signal is the gene.
13. **`score_minus_gene_mean` is withheld where it is constant inside a (gene, cell line)
    group** — 63 of the 155 (gene, cell line) groups on the scored set, which is 169 of its
    1,297 reached rows (63 of 165 groups table-wide). A value constant within a gene is
    gene essentiality wearing a residue's clothes (D-013, D-023). This is stricter than the
    curated table, which writes 0.0 there.
14. **The partner evidence is one hop SECONDHAND** and whether a deposited contact is a
    functional interface or a crystal-lattice artefact is inherited from D-305's
    tool-partner flag, not tested here. D-305's own unexplained result stands: self-interfaces
    are *depleted* among fatal missense at 0.76×.
15. **`lfc_mean` pools both base editors**, so for A375 cell line and editor are partly
    confounded, and any A375-versus-other-line statement inherits that.
16. **The scored set is not `ffff-val`**, which does not exist, so this skill has neither a
    validation score nor a test score — only a same-instrument check (point above).

### What the checks that passed do NOT cover

The self-test asserts the rule, not the biology. It confirms: 52 rows sourced to our own
screen (so the `'BE3'`-versus-`'be3'` bug has not returned), partner-class counts
164/35/3/4, every admitted taxid 9606, abstention 90.70% on the scored set, a non-zero
protein length for all 47 genes, 2,376 proto5 rows quarantined, HNRNPU abstaining on
400 of 400 rows, and a recomputed score identical to the curated table's on 1,427 of 1,427
reached rows.

It does **not** check: that any deposited contact is real biology rather than a crystal
artefact; that DepMap's numbers are right (one intermediary, Open Targets, no second route);
that the residue numbering is correct beyond the 3,545 triples already verified; that a
contact is actually lost by the substitution; or anything at all about the 90.7% of rows the
tool abstains on. The score agreement with the curated table proves the *rule* is the same —
it is not independent evidence that the rule is right.

---

## One-line summary for the write-up

> Track 3's propagation chain can be stated for 1,427 of 16,322 missense rows (8.7%), and for
> 130 of 2,376 test-box rows (5.5%). Its within-gene score shows no association with lethality
> at adequate power by three measures, does not beat a shuffled-partner null, and sits below a
> random-ranking null at the fixed budget, so it ships as a mechanism annotator and a veto, not
> as a predictor. The one quantity with the right sign is the *count* of observed partners at a
> residue (−0.0847, and −0.1019 after predicted burial and disorder are partialled out, so
> burial is **not** the explanation) — but that count still fails the fixed budget at +0.1041
> against a random null of +0.0769, and its sign flips to +0.0473 when the abstained rows are
> included, so it is a lead for one more measurement and nothing in this build uses it.
