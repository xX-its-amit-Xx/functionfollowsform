# T3-Q4-SPEC — worker specification for `propagate`

Queen of Track 3 question 4, 2026-12-02. This is the file a worker implements from. It assumes the worker
did none of the research. Evidence and counts behind every rule are in
`aiscientist/track1-firstprinciples/T3-Q4-DATA-PROVENANCE.md`; read section 5 and section 6 of that file
before writing code, because **the research already decided that this skill does not ship as a
predictor**, and building it as one would be wasted work.

## 0. What you are building, in one sentence

A tool that, given one amino-acid change in one named cell line, says which experimentally observed
protein contacts that residue sits in, which partner proteins those contacts serve, how much that cell
line depends on those partners, and **abstains loudly** on the roughly 91% of rows where it cannot say
anything — and which reports a mechanism annotation and a veto, **not** a lethality score.

## 1. Terms, spelled out

- **LFC**, log fold change: how much the population carrying a change shrank over the screen, on a
  doubling scale. **Fatal means LOW (negative) LFC.** Every sign in this spec follows that.
- **MCC**, Matthews correlation coefficient: a yes/no prediction score using all four cells of the
  confusion matrix, so a constant answer scores about zero.
- **Chronos gene effect**: DepMap's measure of how much CRISPR-knocking-out one gene slows one cell line.
  0 = no effect; about -1 = typical for a gene essential in nearly every cell; more negative = more
  essential.
- **Abstain**: return "I cannot state this chain", as a first-class answer, never a zero or a default.
- **Read method**: how a source was actually consulted — FULL, PART, SCAN, ABSTRACT, SUMMARY, SECONDHAND,
  NOT-OPENED. Every claim the tool emits carries one.

## 2. Inputs (exact paths; all already exist)

| input | path | what you take from it |
|---|---|---|
| curated propagation table (this unit's output) | `aiscientist/track1-firstprinciples/T3-Q4-propagation.csv` | the whole chain, precomputed, 16,322 rows |
| partner essentiality table | `aiscientist/track1-firstprinciples/T3-Q4-partner_essentiality.csv` | 206 rows: partner class, species, panel membership, Chronos gene effect and our own screen's gene effect per line |
| non-human partner audit | `aiscientist/track1-firstprinciples/T3-Q4-partners-nonhuman.csv` | the species trap, for the tool's own explanation text |
| observed interfaces | `features/interface_residues.csv` | if you rebuild rather than read the precomputed table |
| residue annotation | `features/residue_annotation.csv` | relative solvent accessibility, pLDDT, UniProt feature types — needed only for test T5 below |
| reference sequences | `features/reference_sequences.json` | `genes.<gene>.length` for protein length |
| our screen | `C:\Temp\ffff\curated\guide_lfc.csv` | LFC, guide counts, categories. **The editor column is lowercase: `be3`, `be4`. A filter on `'BE3'` matches nothing and fails silently — this bug already happened once in this unit.** |
| **Q2's cell-line switch** | `aiscientist/track3-network/data/cell_line_switch.csv` | 5 rows. **Join to this, not to the `cell_line_switch_measured` column of the propagation table**, which predates it. Take `routes_vetoed`, `p53_route_permitted`, `bax_bak_route_permitted` and `primed_verdict`. Note that Q2's verdict is "PRIMED (**cited**) ... **NOT ESTABLISHED**" for all five lines, and that its `depmap_*_gene_effect` columns come from **the same DepMap Chronos source as this unit's partner essentiality** — so Q2 agreeing with this tool is one estimate stated twice, not corroboration (D-034) |
| Q1's scorability verdict | `aiscientist/track3-network/data/scorability.csv` | if present, use it to mask rows the instrument did not measure **before** evaluating, and report the abstention rate with and without that mask |

**Do not open `sandboxes/ffff-proto5/private/`.** Rows with `is_proto5_test_target == True` are carried in
the table for completeness and must be excluded from every number the tool or its evaluation reports.

## 3. Output: the tool's call signature and return

```
propagate(gene, position, ref_aa, alt_aa, cell_line) -> dict
```

`cell_line` is one of `HAP1`, `MELJUSO`, `OVCAR8`, `HA1E`, `A375`.

Return, with these exact keys:

```json
{
  "abstain": true,
  "abstain_reason": "no_interface_annotation_at_this_residue",
  "partners": [],
  "partner_essentiality_in_line": null,
  "partner_essentiality_source": null,
  "propagation_score": null,
  "score_minus_gene_mean": null,
  "route_id": null,
  "route_bank_status": "PROVISIONAL_Q3_ROUTE_BANK_NOT_YET_BUILT",
  "cell_line_switch_measured": "primed_by_BCL2L1_dependency_measured",
  "evidence": [],
  "cannot_say": ["..."]
}
```

- `partners` is a list of objects, one per partner at that residue, each with `name`, `accession`,
  `gene_symbol`, `partner_class`, `organism`, `essentiality_in_line`, `essentiality_source`,
  `read_method`.
- `cannot_say` is **mandatory and non-empty on every call**, including successful ones. Its contents are
  specified in section 7.
- `route_id` is `null` unless the partner is itself an apoptosis-machinery component (section 6), and
  carries the literal suffix `(provisional)` when non-null.

## 4. The rule, precisely

### 4.1 Partner admission

A partner at the residue is **admitted** only if all three hold:

1. its accession resolves at UniProt **and** its taxid is `9606` (*Homo sapiens*);
2. its UniProt primary gene name is non-empty and maps to a single Ensembl gene;
3. a dependency value exists for the requested cell line.

Match on the **accession**, never on the partner name. The partner name "Aryl hydrocarbon receptor"
occurs with three accessions in this data — pig `I3LF82` (23 ARNT residues), mouse `P30561` (6) and human
`P35869` (5) — and the same collision exists for PIK3R1 (`P23727`, cattle), BAK1 (`O08734`, mouse) and
GEMIN2 (`Q9VVX0`, fly). Matching on the name scores non-human orthologues against human dependency.

Reject, with these exact `partner_class` values recorded: `not_a_named_protein` (the literal partner
strings `Other`, `RNA`, `DNA`), `non_human_orthologue_or_pathogen`, `accession_not_in_uniprot` (the two
`PRD_*` synthetic ligands and the two T-cell-receptor chain placeholders).

### 4.2 Dependency value

```
dependency(partner, line) = max(0, -gene_effect(partner, line))
```

Source precedence, and record which was used on every row:

1. if the partner's gene symbol is one of the 6 in our 47-gene panel (`BAK1`, `BAX`, `BCL2L1`, `KRAS`,
   `MCL1`, `NF1`) **and** our own screen has a value for that line, use
   `our_own_BE3_screen_nonsense_minus_silent` = mean LFC of that gene's `Nonsense` guides minus mean LFC
   of its `Silent` guides, same gene, same line, `editor == 'be3'`; fall back to the gene's
   `No Mutation` guides if it has fewer than 5 silent guides;
2. otherwise `DepMap_CRISPR_gene_effect_via_OpenTargets`.

**Hard requirement: emit the stop-gain guide count alongside any value from route 1.** Per line those
counts are MCL1 1, KRAS 2, BAK1 3, BAX 10, BCL2L1 11, NF1 20. **A value resting on fewer than 5 guides
must be returned with `"low_n_do_not_quote": true`**, because D-308 withdrew a +0.586 result built on 3
fatal calls.

### 4.3 Score and centring

```
propagation_score      = max over admitted partners of dependency(partner, line)
gene_line_mean_score   = mean of propagation_score over the REACHED rows of that (gene, cell_line)
score_minus_gene_mean  = propagation_score - gene_line_mean_score
```

Three things that are easy to get wrong and both matter:
- the maximum, not the sum and not the count — a sum or a count grows with how crowded the residue is and
  with how much of the gene has been crystallised, which is protein length in disguise;
- the gene-line mean is over **reached rows only**. Abstained rows are **not** counted as zeros. Counting
  them as zeros makes the mean a coverage statistic and reintroduces the gene-level leak;
- **`score_minus_gene_mean` is the only field that may ever be scored.** `propagation_score` correlates
  with protein length at Spearman +0.1332 and with LFC at -0.1315 — almost the same size, i.e. its whole
  apparent signal is the gene. Reporting the uncentred score would be reporting protein length (D-038,
  rho +0.844).

### 4.4 Abstention

`abstain = true` whenever no partner is admitted. Set `abstain_reason` to one of:

| reason | rows in the curated table |
|---|---|
| `no_interface_annotation_at_this_residue` | 14,572 |
| `partners_present_but_not_a_named_protein=<n>` | 170 |
| `partners_present_but_non_human_orthologue_or_pathogen=<n>` | 100 |
| mixed non-human and bucket | 25 |
| `partners_present_but_human_protein_no_essentiality=<n>` | 28 |

Expected abstention rate: **90.7% of scorable rows, 94.5% of `ffff-proto5`-target rows.** If your
implementation abstains on materially less than that, you have admitted a partner you should not have —
check the species filter first.

## 5. Evaluation the worker must run, and the number each must beat

Run on the **panel minus BRCA1, HNRNPU and MED12** — 13,946 rows, 1,297 reached. Fatal threshold: the 5th
percentile of non-targeting control guides per cell line, as `features/baseline.py` computes it
(HAP1 -0.836, MELJUSO -0.832, OVCAR8 -0.892, HA1E -0.640, A375 -0.930). This set is **not `ffff-val`** —
that box does not exist yet. When it does, re-run T1 to T4 on it and report both.

| id | test | this unit's result | the bar |
|---|---|---|---|
| **T1** | partial Spearman(`score_minus_gene_mean`, LFC) controlling protein length, missense only | **+0.0403**, n 1,297; detectable \|rho\| at 80% power is **0.0777**; wrong sign | must be **negative** and \|rho\| > 0.0777 to ship as a predictor |
| **T2** | shuffled-partner null, 500 permutations, seed 20261202 | real +0.0383 at **percentile 0.868**; null 2.5/97.5 = -0.1332/+0.0833 | must fall outside the null's 2.5–97.5% band |
| **T3** | within-(gene, cell line) fixed-budget MCC, against a **random-ranking** null | real **+0.038**, null mean **+0.0731**, real at percentile **0.188** | must exceed the null's 97.5th percentile (+0.1462). **Never report a fixed-budget MCC without this null: random ranking scores +0.073 here** |
| **T4** | per-pair numbers, each with its fatal-call count | 19 of 155 pairs have ≥5 fatal calls; mean rho -0.0669 | **no per-pair maximum may be printed without its fatal count on the same line.** The largest \|rho\| in the file is SNRPD1/OVCAR8 -0.894 on 4 rows with **0** fatal calls |
| **T5** | **new, not yet run**: partial correlation of the gene-and-line-centred *partner count* with LFC, controlling relative solvent accessibility and pLDDT from `features/residue_annotation.csv` | partner count alone gives rho **-0.0847** (beats its shuffle null at percentile 0.002) but fixed-budget MCC +0.1041 at percentile **0.854** of its null, and no top/bottom-half separation | **this decides whether the count is a network feature or a burial proxy.** D-306 measured burial at 2.29x against interfaces at 1.15x, so burial is the favourite. Run it before any contact-count feature ships |

**Expected outcome, stated in advance so it is not a surprise: T1, T2 and T3 all fail.** That is not a bug
in the implementation. It is the measured result of this unit, confirmed three ways.

## 6. What ships, given that the kill criterion fired

The kill criterion in the Track 3 king's plan reads: if `score_minus_gene_mean` shows no within-gene
association at adequate power, the skill does not ship as a predictor; it ships as a task-3 mechanism
annotator and as the cell-2 veto, **and the write-up says which**. It fired. So build these two and not a
predictor:

### 6a. Mechanism annotator (the task-3 use)

On a reached row, return a sentence of the form, with each link carrying its own evidence and read method:

> `<gene> <ref><pos><alt>` sits at a contact observed in deposited structures with `<partner name>`
> (`<accession>`, *Homo sapiens*), and `<cell_line>` depends on `<partner symbol>` at a Chronos gene
> effect of `<value>` (DepMap via Open Targets Platform, read FULL by script, 2026-12-02; no DepMap
> release version is available because the portal served a bot check). This is a **candidate** lost
> contact, not a measured one: nothing here shows the contact was lost, only that the residue participates
> in one.

On an abstained row, return the reason and nothing else. **Never a default score.**

### 6b. The cell-2 veto (the disagreement-matrix use)

Cell 2 of the agenda's matrix is "an invariant residue with a mild substitution and no route to death in
*this* line". The veto fires only when **all** of these hold, and the tool states which clause fired:

1. the residue has at least one admitted human partner (so the tool is not speaking from ignorance);
2. **every** admitted partner's dependency in this line is 0 after the clip, i.e. every gene effect is
   >= 0, meaning knocking the partner out does not slow this line;
3. the row is not on a test-box target;
4. **and, where the provisional route id is `R-P53-DEPENDENT(provisional)`, Q2's veto for that line is
   consulted and quoted.** Q2 vetoes p53-dependent arrest and p53-dependent NOXA/PUMA routes in HAP1
   (TP53 p.Ser215Gly, hemizygous), OVCAR8 (TP53 c.376-1G>A splice acceptor, homozygous) and HA1E (SV40
   large T antigen blocking the protein, provisional); it vetoes nothing on p53 grounds in A375; and it
   explicitly **refuses** to veto in MELJUSO because that line's TP53 status rests on a database being
   silent rather than on a record of wild type. **Do not convert MELJUSO's silence into a wild-type
   call.**

The veto's claim is narrow and must be worded narrowly: *no partner this residue is known to contact is
one this cell line needs.* It is **not** "this change is tolerated".

### 6c. What must NOT be built

No predictor, no blended score with Tracks 1 or 2, no domain-level widening (measured: +4.2 points of
coverage, and the score goes constant in 29 of 110 gene-line groups, rho falls to +0.0209), and no
predicted-complex widening without an external interaction resource whose licence has been checked and
whose every contact is labelled **predicted** with its confidence.

## 7. Mandatory `cannot_say` contents

Every call returns at least the clauses that apply. Copy them verbatim:

- `"This tool says nothing about 90.7% of scorable rows and 94.5% of test-box rows, and nothing at all about HNRNPU, where 0 of 87 measured positions carry an observed biological interface."`
- `"It does not show that a contact was lost. It shows the residue participates in an observed contact."`
- `"It cannot distinguish death from arrest, senescence, differentiation or slower division: a pooled screen counts barcodes (D-018)."`
- `"No route is curated. Q3's route bank does not exist; every route_id is provisional and derived from the partner's own identity."`
- `"Partner essentiality is DepMap Chronos for 158 of 164 partners, with no release version available (the DepMap portal served a Cloudflare bot check on 2026-12-02 and was tagged NOT-OPENED). Cite Pacini et al. 2021, Nature Communications."`
- `"The partner contact evidence is one hop secondhand: features/interface_residues.csv was read FULL by script; the PDBe Graph API was not called in this unit and no PDB entry was opened."`
- `"The cell-line switch is recorded, not applied. It filters nothing, because Q2 has not normalised it against per-line screen sensitivity (EEF2, the positive control, runs -0.331 in HAP1 to -0.078 in A375)."`
- when a route-1 (our own screen) value is used: `"This dependency rests on <n> stop-gain guides in this line."`
- when the row is on a test-box target: `"This row is on an ffff-proto5 target and must not be scored."`

## 8. Failure modes to code against

| failure | how it shows | the guard |
|---|---|---|
| editor filter spelled `'BE3'` | our-own-screen column silently all-empty; every row says DepMap | assert `set(editors) == {'be3','be4'}` at load; assert the count of rows sourced to our own screen is **52** on the curated table |
| partner matched on name | 23 ARNT residues scored against human AHR | assert every admitted partner's taxid is `'9606'`; assert `partner_class` counts are 164 / 35 / 3 / 4 |
| abstained rows treated as score 0 | abstention rate drops; the gene mean becomes a coverage statistic | assert abstention is 90.7% on the scored set; assert `score_minus_gene_mean` is null wherever `abstain` is true |
| uncentred score reported | looks three times better, is protein length | assert `abs(spearman(propagation_score, protein_length))` is reported next to any score claim |
| fixed-budget MCC reported with no null | +0.04 reads as a positive result | the random-ranking null is not optional; T3 fails without it |
| a per-pair maximum printed bare | the YAP1 and SNRPD1 traps | the printer refuses a per-pair number unless a fatal count is passed with it |
| widening tried without the variance check | the score goes flat inside the gene | compute within-(gene, line) standard deviation before and after; refuse any widening that drives more than 0 groups to SD = 0 without an explicit override |
| `ffff-proto5` rows leaking into a score | the one thing that voids the skill | assert no row with `is_proto5_test_target == True` enters any evaluation |
| protein length missing | silent zero in the partial correlation | four genes are not UniProt canonical (BRCA1 P38398-7, HNRNPU Q00839-2, NF1 P21359-2, PELP1 ENSP00000301396; D-300); assert a non-zero length for all 47 |

## 9. The honest one-line summary the write-up must carry

> Track 3's propagation chain can be stated for 1,427 of 16,322 missense rows (8.7%) and for 130 of 2,376
> test-box rows (5.5%). Its within-gene score shows no association with lethality at adequate power by
> three measures, does not beat a shuffled-partner null, and is below a random-ranking null at the fixed
> budget. It therefore ships as a mechanism annotator and a veto, not as a predictor. The only quantity
> with the right sign is the *count* of observed partners at a residue, and the untested rival explanation
> for that is burial, which D-306 already measured as the dominant route.
