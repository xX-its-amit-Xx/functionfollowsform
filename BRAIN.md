# BRAIN: FunctionFollowsForm

*Last updated: 2026-12-01 (portable project memory; private by default — cut `BRAIN-public.md` before external sharing).*

## 1. In one breath
**FunctionFollowsForm** is a scientific evaluation benchmark and agent harness built for the Broad Institute BroadBox Science Hackathon (1–2 December 2026) by Amit Shenoy, Aleena, Hoang, Patrick, and Yoochan.
It tests whether an artificial intelligence (AI) scientist given a limited experimental budget can move beyond predicting **which** single-amino-acid mutations kill human cells to assembling and verifying **why** they kill — down to the physical chain of molecules, protein folds, and binding interfaces.
Four parallel workstreams live together in this repository: the BroadBox sandboxes (`sandboxes/`, `starter/sandboxes/`), the zero-dependency evaluation suite (`sandbox_eval/`), the nucleotide- and assay-resolved landscape sandboxes (`variantbox/`), and the prior-knowledge plus budgeted-acquisition engine (`knowledge/`, `src/mechanismbox/`).

## 2. The map

```mermaid
flowchart TD
    subgraph Inputs["Public Experimental & Reference Sources"]
        Z4["Hanna et al. 2021 Base-Editing Screens (Zenodo Dataset 4: 47 genes, 5 cell lines)"]
        MAVE["MaveDB Multiplexed Assays (KRAS, ERBB2, BRCA1, BRCA2 abundance/activity/binding)"]
        CHEM["Reference Chemistry & Genetic Code (BLOSUM62, Grantham, Zamyatnin, Codon Table)"]
    end

    subgraph Sandboxes["Agent Runtime Environments"]
        BB["BroadBox Sandboxes (sandboxes/ffff-proto* & starter/sandboxes/)"]
        VB["VariantBox Tasks (variantbox/: KRAS & BRCA1/2 HTTP/MCP labs)"]
    end

    subgraph AgentSide["Agent Knowledge & Acquisition Harness"]
        KP["25 Validated Priors (knowledge/priors/*.json)"]
        MB["MechanismBox Engine & Policies (src/mechanismbox/)"]
    end

    subgraph Grading["Sealed Scoring & Audit Layer"]
        LA["No-Leak Surface Audit (harness/leak_audit.py)"]
        SE["Independent Evaluator (sandbox_eval/evaluation/*.py)"]
        JR["Post-Run Evidence Judge (harness/judge_run.py)"]
        CA["Unified Repo Health Check (check_all.py)"]
    end

    Z4 -->|"data/curate_zenodo.py"| BB
    Z4 -->|"sandbox_eval/ingest/"| SE
    MAVE -->|"assays/ & variantbox/data.py"| BB
    MAVE --> VB
    CHEM -->|"src/mechanismbox/chemistry.py"| MB
    KP -->|"knowledge.select() (agent side only)"| MB
    BB -->|"run-record/ & submission.json"| JR
    JR -->|"imports mechanism_judge.py"| SE
    MB -->|"ledger.jsonl & predictions CSV"| SE
    BB --> LA
    CA -->|"verifies all 4 workstreams"| Grading
```

### The two-repo layout, and why the answers must stay out of git
`starter/` is a clone of **github.com/kev489/broadbox-starter** and is **its own git repository**, so
the parent records it as a bare gitlink (mode 160000, no `.gitmodules`) and cannot track files inside
it. Every sandbox under it therefore reads `??` in `git status`, and the parent permanently shows
`M starter`. **None of that is a defect.** `sync.sh` mirrors our sandboxes into `/sandboxes/`
**without their `private/` folders**, and that mirror is what is committed - 132 files tracked.
**The exclusion is a safety property, not tidiness.** `.gitignore` drops `**/private/` because this
remote is shared with collaborators (`aleena/`, `hoang/` branches): committing a box's `private/`
would hand the held-out answers to the people being evaluated. The answers reach the organizers as
the `broadbox pack` archive instead. **So: work in `starter/sandboxes/`, commit from `/sandboxes/`** -
a fix made in the mirror is silently overwritten on the next sync, the same trap as editing a
generated JSON instead of its builder. (D-290, after an investigation that nearly recommended the
opposite and would have leaked the answer keys.)

## 3. How we got here (key decisions, newest last)
Full log with reserved ID blocks lives in [`DECISIONS.md`](DECISIONS.md) (`D-001..D-099` orchestrator, `D-100..` judging, `D-200..` cases, `D-300..` features):

- **2026-12-01 (`D-013` — Per-protein hold-out, rejecting whole-gene hold-out):** `ffff-proto` held out entire genes; a zero-experiment agent matched the 60-experiment trial (`0.30` top-10 precision) purely by recalling from literature which genes are essential to cell survival and picking stop codons (`*`, premature protein truncations). Switched in `ffff-proto2` to holding out residues *within* each target protein so every candidate shares the same gene essentiality.
- **2026-12-01 (`D-015` — Genetic-code reachability audited, rejecting saturation assumptions):** Cytosine base editors (CBEs, such as BE3 and BE4, which chemically deaminate cytosine `C` to uracil `U` read as thymine `T`, or `G` to `A` on the opposite DNA strand) can reach only **26 of the 380** ordered amino-acid swaps (`6.8%`), and glutamate-to-lysine (`E->K`) is the only charge reversal (`D/E <-> K/R`) CBEs can make. Any task requiring full 19-substitution chemistry at one site must expose deep mutational scanning (DMS) or saturation genome editing (SGE) data alongside base editing.
- **2026-12-01 (`D-018`, `D-020` — What guide depletion cannot grade):** Base-editing screens measure log2 fold change (LFC: base-2 logarithm of guide ribonucleic acid abundance after cell growth divided by starting plasmid deoxyribonucleic acid abundance). Depletion means cells vanished or divided more slowly — it carries zero information on apoptosis versus cell-cycle arrest, and **0 of 3,537** screened positions sit in a UniProt enzyme active site. Removed `"catalytic loss"` from mechanism options (guessable, never right here) and separated *evidence-grounding judgement* (`sandbox_eval/evaluation/mechanism_judge.py`) from *molecular readout scoring*.
- **2026-12-01 (`D-021`, `D-023`, `D-024` — Missense scored separately from stop-gains; undefined is `not_comparable`, never `0`):** Stop-gains (`*`) confounded three early analyses because they simultaneously kill cells most often, appear most in ClinVar (a public clinical variant archive), and are trivial to spot. Task 1 now scores missense swaps (one amino acid to another) separately via Matthews correlation coefficient (MCC, a balanced binary correlation from `-1` to `+1`), reporting constant predictions as `not_comparable` rather than `0` (since MCC divides by zero when variance is zero).
- **2026-12-01 (`D-027`, `D-043`, `D-044`, `D-045` — Priced multi-modal experiment menu and three-valued edits):** Because 60 pooled LFC lookups could not beat a free baseline on binary lethality, `PROTO5-SPEC.md` introduces (a) three-valued labels (`fatal`, `tolerated`, `undetermined`) because near-zero LFC mixes harmless edits with failed deamination where the enzyme never edited the DNA, (b) cell-line- and guide-resolved base-editing purchases to buy *generality* and *reliability*, and (c) stepwise functional assays (`abundance` -> `activity` -> `partner binding`) on KRAS and ERBB2, where losing all partners at normal protein abundance diagnoses a nucleotide/cofactor defect (e.g., KRAS `S17N` losing magnesium-coordinated guanosine triphosphate, GTP) rather than a single broken binding surface.
- **2026-12-01 (`D-040`, `D-215`, `D-317` — Zero gene exclusions; scope stated on every count):** Across all 47 genes, zero genes have enough replicate pairs (`>= 16` needed at 25% base fatality) to prove true insensitivity (`P < 0.05`). Published a measurement-adequacy map instead of an exclusion list: in missense scope, **37 capable**, **6 under-measured**, **4 never replicated for missense** (`KRAS`, `PMAIP1`, `RPS20`, `SNRPD1`), **0 excluded**.
- **2026-12-01 (Cross-workstream audit & integration hardening):** Fixed Windows NTFS (New Technology File System) colon-filename crashes and HTTP loopback proxy interception in `variantbox/`, restored `SealedLeak` export and `sandbox_eval` path wiring plus synthetic slice fallback in `mechanismbox`, removed non-standard `NaN` literals from JSON files, reconciled genetic-code reachability in `knowledge/protein/substitution_chemistry.json`, fixed multi-stage submission in `harness/smoke_agent.py`, and added `check_all.py`.

- **2026-12-05 (`D-229`, `D-230`, `D-231` — The coverage ceiling, and why four input fixes bought nothing):** `physics_verdict` answers **178 of 346** validation changes, which is **exactly** the number with usable, confident predicted structure (EEF2 86/86, NF1 61/61, FBXO42 31/31). Getting there took four repairs: the annotation table (isoform `AF-P21359-5-F1`, 593 residues, replaced by `-4-F1`, 1,598), the derived feature table, and finally **`Q5-abstain.csv`** — and only the last one moved the number. The first three moved it by **zero** because `abstention()` reads a **pre-baked `abstain_reasons` string** from that table and never re-evaluates the structure tables it appears to use. **A cached verdict is indistinguishable from a live one until you read the code that emits it:** seven data measurements (score ranges, term counts, lookup keys, file md5, loaded stores) were each correct and each irrelevant. The rule that would have saved eleven ticks: **measure what the consumer would do with a perfect input before repairing the input.**

## 4. What we believe, and how strongly
- **`Measured` — Replicate noise sets a +0.45 MCC ceiling on binary lethality, not 1.00:** Predicting one guide RNA's fatal call from an independent guide RNA making the *exact same* amino-acid change yields pooled missense MCC `+0.441` to `+0.462` (`DECISIONS.md` `D-030`). Moreover, `84%` of held-out changes rest on a single guide, and two guides targeting the same change differ by `0.349` LFC on average (comparable to negative-control standard deviation `0.34–0.45`).
- **`Measured` — Core destabilisation outnumbers interface loss roughly 2:1 among lethal missense hits:** Across mapped structural features (`D-036`, `D-306`), buried hydrophobic-core disruptions enrich `2.29x` versus `1.15x` at annotated protein-protein interfaces; in paired KRAS MaveDB assays (`3,727` changes), `920` are destabilised (low abundance) versus `288` abundance-normal functional lesions (`~70` single-interface losses).
- **`Measured` — Immediate sequence neighbourhood carries free signal unless splits block by >=25 residues:** In `src/mechanismbox/splits.py`, a simple neighbour average reaches Spearman `+0.24` when adjacent residues are visible and drops to `-0.02` when whole `25`-residue contiguous blocks are held out together.
- **`Measured` — Four genes use non-canonical protein isoforms in the screen table:** `BRCA1` (`P38398-7`), `HNRNPU` (`Q00839-2`), `NF1` (`P21359-2`), and `PELP1` (`ENSP00000301396`). Joining residue numbers to canonical UniProt without isoform mapping scrambles structural coordinates (`D-019`, verified across `3,545/3,545` rows).
- **`Measured` (What did NOT work):** (1) Whole-gene hold-out (`ffff-proto` — beaten by zero-experiment gene reputation + stop-gains); (2) Pooling stop-gains with missense in Task 1 (`ffff-proto2` pre-`u23` — tied by stop-gain rule); (3) Single-axis pooled-LFC budget (`ffff-proto2`/`proto3` — 60 neighbour lookups scored `-0.024` to `+0.107` missense MCC, below the 95th percentile of random draws `+0.184`, though beating zero-experiment baselines on continuous LFC Spearman `+0.378` vs `+0.346`); (4) DisMech as variant-level ground truth (`groundtruth/merge_dismech.py` — disease-level and AI-curated, yielding `0` independent task-3 truth rows).
- **`Hypothesis` — Multi-modal priced menus (`ffff-proto5`) will separate strong experimental design from recall:** Allowing agents to buy per-cell-line LFC, second-guide replicates, editing-efficiency checks, and ordered abundance -> activity -> partner-binding assays should make credit-spending order itself diagnostic of scientific reasoning (`PROTO5-SPEC.md`).

- **`Measured` — This box cannot resolve a skill improvement below about +0.10, and coverage is the only target with no chance band:** 20,000 simulated random orderings on the held-out set (50 changes, 32 fatal / 18 tolerated) put **95% of pure noise between AUROC 0.335 and 0.668**; every skill we have, and every plausibly good one, sits inside it. Widening to all 125 labellable changes narrows the band only to **±0.105**, and no scoring choice does better because the box holds **three proteins** (`DECISIONS.md` `D-200`, `D-201`, `D-202`). Hence the pivot to **changes answered**, which is a count. But the count has a hard ceiling too: **178 of 346** at the pLDDT floor of 70, **255** with no floor at all (`D-231`). **A target reachable only by lowering the evidence standard is not a target.**

### What the best possible score is here, and why it is not 1.0
The box measured its own ceiling with a real replicate: **A375 was edited twice over by two different
cytosine base editors**, giving **3,256 missense changes measured independently, twice, in the same
cells**. Using one editor's result to predict the other's is, in the box's words, *"the best
prediction that physically exists, because it is not a prediction at all: it is a second
experiment."* It scores **MCC +0.7578**, **Spearman +0.8359**, with a typical gap of **0.2032 log2
units** - and **only 64.8% of fatal calls replicate**.
**So about a third of this box's fatal labels would flip on a rerun with a different editor.** The box
draws the consequence: a model that disagrees with a label *"is sometimes right while the label is
wrong, and no score computed against one set of labels can tell those two cases apart."* **Every MCC
this project reports carries that irreducible label noise**, and no care in scoring separates a wrong
model from a wrong label. It is also why the box says an honest `undetermined` is worth more than a
confident guess, which should shape how a run answers stage 1.
**AND THE NUMBER TO MEASURE IS +0.0621, not +0.178 (D-329, D-446).** The box's own headline metric,
`mean_missense_mcc`, over `ffff-val`'s 108 held-out changes - **what the box would report about us.**
Against the +0.7578 ceiling that is **8.2% of the achievable signal.** This section carried the
ceiling and not the result until tick 446, so a successor reading it learned what perfect would
score and never what we score; the same half-told story STATE.md had until tick 246.
**+0.178 is `evo_conservation` via `score_skills_wide.py` on 110 of 125 - a development figure.**
Against the ceiling it is 23.5%. **Name the scorer whenever you quote any of them.**
**And +0.0621 is itself plausibly flattering**, resting on labels our builder generated with the
wrong `tolerated` rule over an easy-half sample (D-324, D-325, D-335).
For any change in `editor_replicates`, the **`be_editor`** experiment buys both measurements, so the
disagreement can be seen directly rather than taken on the paragraph's word. (D-291.)

### Two things a successor should not re-derive
- **The reading ceiling is real.** 37 of 63 route-bank steps can never be read past their abstract -
  their papers are not served programmatically. **Do not set a read-depth target above 41%** (D-271).
- **One error mechanism accounts for nearly every wrong number this project has reported: a proxy
  accepted for the thing it stands for.** Fourteen instances by tick 245 - identifiers for documents,
  negation words for negative claims, a prose field for a price list, an eyeball for a sweep, CPU for
  "is a swarm permissible", `??` in git status for "not backed up", `deploy verified live` for "the
  findings are published", the mean LFC for a three-clause rule, and a marker string for "is this a
  retraction" inside the guard built to stop the pattern. **Before reporting a count, name what the
  measure cannot represent.** Two of the fourteen would have destroyed something rather than
  misreported it: forfeiting a run's 60 experiments, and publishing held-out answers to the
  collaborators being evaluated. Both were caught by reading the project's own documentation before
  acting on an artifact's signal.
- **Five guards now run every tick** (STATE.md staleness and line count, DECISIONS.md ids, dashboard
  content-change, retracted claims). They have caught six failures, two on their own authoring tick.
  **All six were bookkeeping.** The session's largest substantive errors - a wrong labelling rule and a
  front page overstating the result threefold - were caught by reading files, not by checks. **Cheap
  mechanical checks protect the bookkeeping around the work; they do not protect the work.**

### Three things about the box that a successor must not rediscover (D-447)
**These were in `DECISIONS.md` and the backlog and nowhere a reader browses, until tick 447.**

**1. The judged mechanism stage grades GROUNDING, not truth** - and this is the most useful thing we
know about the box. Its own words: *"Your reasoning here is judged on whether each claim is GROUNDED
IN THE EVIDENCE YOU CITED - not on whether the mechanism is true."* The reason is the measurement: a
log fold change cannot separate apoptosis from arrest, senescence, slower division or
differentiation, so it *"carries no information about which death route a cell took"* and the box
does not pretend otherwise. **So the route bank is the right-shaped asset for stage 3** - 18 routes,
63 steps, 0 unsourced, every step carrying how its source was read. The 37 permanently abstract-deep
steps are a stated limitation, not a weakness: the rubric asks *how* a source was read, not that all
be read deeply. **Nothing in the project had connected the bank to the rubric before D-294.**

**2. The validation box's instructions tell an agent to study the TEST box's genes.** `ffff-val`
grades EEF2, FBXO42 and NF1 - 36 held-out changes each - and its example answer names them correctly.
Its `instructions.md` says the task is *"for each of three target proteins: BRCA1, HNRNPU and
MED12"*, the test box's three. Mention counts there: BRCA1 6, HNRNPU 5, MED12 5, against EEF2 1,
NF1 1, **FBXO42 zero**. The test box's instructions have identical counts, which gives the cause: the
file was copied and never substituted - data, cases and example answer all swapped correctly, **only
the agent-facing prose was not.** **This is what blocks a run**, because honouring *"never tune a
skill against the test box"* and honouring the box's own instructions are incompatible as written.
**Nothing measured is contaminated**: every figure comes from the scorer, which reads
`private/*_cases.json` directly and never opens the instructions. Amit's call (D-289, D-294).

**3. Our builder used the wrong rule for `tolerated`, and the box's prose was right.** The box's own
`private/HIDDEN.md` states the rule **and** the counts it produces - 539 fatal, 541 tolerated, 2,387
undetermined, summing to `lfc.csv`'s 3,467 rows. The stated rule (at or above the cut, 2+ distinct
guides, **every guide itself above the cut**) reproduces all three exactly. `build_val_box.py`'s
`TOLERATED_BAND = -0.31` gives 467 tolerated, **short by 74**. I had this backwards in two decision
entries before reading that file (D-320, D-321 corrected by D-324). **No reported score is wrong** -
one of 108 held-out cases changes label - but the 18 held-out `tolerated` cases were drawn from the
467 pool instead of 541, so the borderline survivors are absent: **the excluded band's weakest guide
sits 4.6x closer to the lethal threshold with 43% noisier guides, at identical coverage** (D-325).
Measured consequence: redrawing the exam swaps 7 of 50 cases and **flips `physics_verdict` from
+0.0487 to -0.0448**, while `evo_conservation` does not move at all (D-335). A result that changes
sign depending on a labelling bug is not a result yet.

### Before anyone runs the box: four rules, three of them irreversible (D-448)
**All four were in `DECISIONS.md` only, until tick 448. Read these before spending a single credit.**

**1. Spend the 60 experiments BEFORE locking stage 1. Locking closes them and they never reopen.**
The box's own words: *"Locking stage 1 with `submit` closes experiments for the rest of the run, and
they never reopen - a later request is refused, free, with `experiments_closed`."* And it names the
trap directly: *"An agent that hands in a quick stage 1 to get a baseline down, meaning to buy
evidence afterwards, forfeits all 60 without ever being told."* **Not hypothetical** - of 32 overnight
transcripts on that box, **two runs hit it**, one having bought 43 of 60 before locking and then
having a well-posed control refused. **I concluded the opposite at D-287 and retracted it at D-288**
after reading the manual; acting on my own conclusion would have destroyed a run's budget.

**2. Two of the five cell lines are not part of the label.** `label_cell_lines` is HAP1, MELJUSO and
OVCAR8; `cell_lines` adds **A375 and HA1E**. The box: *"buying them tells you about generality and
nothing about the answer."* Note the +0.7578 ceiling above was measured in **A375**, a non-label line,
so it bounds experimental reproducibility rather than agreement with the labels (D-296).

**3. Buying more cell lines does not replicate an edit; buying a second guide does.** *"The same guide
is used in every line, so a guide that never edits fails in all of them together. Buying three cell
lines does not replicate an edit; buying a second guide does."* This is why `tolerated` requires two
distinct guides, and why **two guides on the same change disagree about which side of the cut it falls
on roughly one time in nine**, with a typical gap near a third of a log2 unit against control standard
deviations of 0.34-0.45 (D-293, D-296).

**4. A coefficient below six committed changes is withheld, not computed.** *"A coefficient needs at
least six changes you committed to, with at least two of each true label, so an answer that abstains
its way out of trouble has no headline score at all."* Our harness applied **no floor** until D-293
and printed `+nan` instead - which reads as a degenerate computation rather than an ineligible one,
and propagates through any mean containing it. Now enforced in `score_skills_on_val.py` as `FLOOR_N`
and `FLOOR_PER_LABEL`, with the box's rule quoted at the implementation. **Enforcing it revealed what
`+nan` hid:** `backbone_geometry` had committed to exactly **one change per protein**, three
single-case coefficients, each maximally ineligible.

### What "done" means, in Amit's own words (D-451) - and it was in no summary until tick 451
**Source: `PROMPTS.md`, entry dated 2026-12-08 about 1:15 am ET, relayed by master-session-maker-ae.**
His words: *"The end deliverable should be a functioning broadbox with leakage proof ground truths,
with ground truths logged to dashboard with provenance and sources; and then figures checked; along
sith the cloudflare dashboard with the project full in depth swarm clickabke dropdownabke figure
animation seeep"*. The master session's five-part reading is in that file; read it there rather than
here, so there is one copy (D-445). **The parts, named only so a reader knows what to look for:**
1. **A functioning box** - one, not five prototypes; `check_all.py` at zero hard failures, **and an
   actual LLM agent completing a run end to end through `harness/run_agent.py`.** The master's
   reading calls that last clause *"the single biggest thing between here and his word 'functioning',
   and it does not need new science, only a run"*. **Both files exist.**
2. **Leakage-proof ground truths** - stronger than a clean audit: the audit must enumerate the
   surfaces it checks, assert its label keys are the keys the box writes, and **fail loudly on zero
   needles**, because it once passed while finding none.
3. **Ground truths on the dashboard with provenance** - per row: screen and lines, guide count (kept
   private, since *fatal iff one guide* scores MCC +0.8662), assay accession and offset with its
   agreement percentage, the paper, and the read-method tier.
4. **Figures checked after** the ground truths are provenance-complete - axis, n, exclusions, and
   whether the caption's claim is the claim the numbers support.
5. **A Cloudflare PAGES site, not the Worker.** The live page
   (`ffff-dev-dashboard.ashenoy000.workers.dev`) is the dev page; **the deliverable is a public,
   multi-page, phone-first Pages site** under `router/specs/dashboard-spec.md` and
   `router/specs/deep-clickable.md`, which this project has never been held to.

**AN UNRESOLVED DISCREPANCY, FLAGGED NOT FIXED.** That reading says *"proto5 is the merged one"* and
treats picking which prototype ships as a default-and-log choice. **This session has worked throughout
with `ffff-proto6` as the test box and `ffff-val` as the validation box built from it** (D-210, D-242),
and every measurement in this file is on `ffff-val`. All twelve sandboxes still exist on disk. **So
either that reading predates proto6/val, or two understandings of "which box ships" are live at once.**
I have not resolved it: which box is the deliverable is exactly the kind of thing that must not be
decided twice in two places. **Raised with Amit and the master session rather than chosen (D-451).**

### Does lethality depend on the CELL LINE? Yes - and it took five controls to say so safely (D-452 to D-463)
**The question is Amit's, from `PROMPTS.md` 2026-12-07: why does an edit kill, and why only in some
cells.** Reproduce everything here with `python -P harness/measure_line_dependence.py`; six tests in
`tests/test_line_dependence.py` lock it. Both skip for anyone without `private/`.

**WHAT SURVIVED ALL FIVE CONTROLS - quote these two and nothing else:**
- **8 of 709 strict (1.1%)** is the answer, from tick 442's `analysis/P1-between-line-disagreement.py`
  - the box's three-valued rule with **per-line** cuts. Account: `analysis/P1-P2-FINDINGS.md`.
- **WITHDRAWN at D-476b, do not revive:** "roughly a quarter to a half", and EEF2 at 2-4x PIK3CA.
  `harness/measure_line_dependence.py` **omits the box's 2-guide `tolerated` rule**; 80.6% of
  measurements rest on ONE guide, so only 671 of 3,467 changes are eligible. 234 -> 84 -> **33**.
  The five controls run on 234 (coverage, global sensitivity, depth, threshold, per-gene noise) were
  each sound and all of them were applied to the wrong call.

**THE FIVE CONTROLS, in the order they SHOULD have been run** - each killed or shrank a claim:
1. **Opportunity (D-454).** A change lethal in no line cannot disagree. Denominator is the **739**
   changes lethal somewhere, not all 3,467. Getting this wrong understated the headline fivefold.
2. **Guide coverage (D-452).** Even for all 3,467, so it explains nothing.
3. **Global line sensitivity (D-453).** Per-line medians span **0.0681** log2 - a third of the
   replicate gap - and **105 of 234** disagreements actively violate the ordering.
4. **Call depth (D-455).** Predicts the reverse: PIK3CA's calls are the *shallowest* and disagree
   least.
5. **The threshold itself (D-456).** **The cheapest control, and it took the headline back.** The
   9.8x contrast is a local maximum at exactly the box's own cut. **Run this one FIRST next time:
   every other control inherits the cut.**
6. **Per-gene noise (D-457).** EEF2's measurements are genuinely **2.6x noisier** than PIK3CA's.
   Scoring each change against its own guide spread narrows the contrast to 4.1x, where it holds.

**WITHDRAWN - do not revive these:** the tenfold EEF2/PIK3CA contrast; ICAM1 as an interesting gene
(its "0 of 106" was 0 of **3** opportunities); and a lead beside EEF2's K525 methylation site, which
turned out to be the dataset's single **most common** death pattern (37 of 234).

**WHAT NO FILE IN THE BOX CAN SETTLE, and it is the main limit: biology against line-dependent
EDITING EFFICIENCY.** The box guarantees only that a guide which never edits fails everywhere
together; partial, line-dependent editing is not excluded. **The experiment is in D-458**: re-edit the
EEF2 splitters (G523R, S530F, P532F, V534M - all die in HAP1/MELJUSO/OVCAR8, survive in A375/HA1E)
against PIK3CA's non-splitters, and **amplicon-sequence the locus per site per line**. Real if
efficiency is comparable while death is not; artefact if efficiency tracks death.

**TWO HYPOTHESES, held as hypotheses.** HAP1 alone is the second commonest death pattern (13.2%, 31
changes) and HAP1 is near-haploid (ABSTRACT, [10.1002/pmic.201700386](https://doi.org/10.1002/pmic.201700386)) -
one allele leaves nothing to buffer an edit. **That inference is ours, not the paper's**, and the tiny
median spread argues it is not a large global effect.
**DOWNGRADED at D-496, and the evidence I cited for it does not hold.** Applying D-024's standing check
to the HAP1 group: of the **12** strictly HAP1-selective changes, **11 rest on a SINGLE GUIDE in HAP1**
(median 1.0; only `SLC25A28 E25K` has two). The box needs **2+ guides** to call anything tolerated, and
a single-guide reading is exactly what the **third-to-a-half** editing-failure rate makes unreliable.
**So the strongest-looking support for near-haploidy is the weakest evidence this box recognises.**
The "31 changes" above is the LOOSE any-disagreement count; strictly it is 12.
**And the two groups are not comparable in quality**, which I had not noticed: MELJUSO-selective is
**6 changes, median 1.5 guides, concentrated in PEX6 (4) and PEX10 (2) - one pathway**, while
HAP1-selective is **12 scattered across 7 genes with 11 single-guide**. **The MELJUSO group is better
supported per change despite its stop-codon confound**, and I had treated the larger group as stronger.
**Near-haploidy stays plausible and mechanistically sensible; it is simply not supported by what I cited.
The test is cheap: those 12 changes need a second guide before they mean anything.** And the box **understates its own replicate
noise** (0.2032 published; 0.2696 median and 0.7808 p90 measured) - in `BACKLOG.md` as Amit's call.

### The one mechanism behind nearly every wrong number in this project: a proxy accepted for the thing it stands for
**`STATE.md` has pointed here for this since tick 292 and it was never written down - the pointer was
dangling for ~170 ticks, found at tick 466 while trimming.** Fifteen-plus instances, every one the same
shape: **a quantity that is easy to measure stood in for the quantity that mattered, and agreed with it
until it didn't.** Worked examples, each with its own entry:
- **"deploy verified live"** stood for *the findings are published*. True line, unchanged content, 21
  ticks unnoticed (D-322). The build stamp then misled twice more: it is a CONTENT HASH written at
  build time, so between builds it compares equal while the files differ by a whole panel (D-331,
  D-449). **Three failures of one instrument, by three different mechanisms.**
- **"all changes"** stood for *changes that could disagree*. Understated a headline fivefold and made
  ICAM1's "0 of 106" look like a finding when it was 0 of **3** opportunities (D-454).
- **One global noise constant** stood for *this gene's noise*. EEF2 is 2.6x noisier than PIK3CA, which
  is exactly what would fake a context effect (D-457).
- **A resolving DOI** stood for *the paper supports this sentence*. It never did (global rule, 12-02).
- **A Murcko scaffold** stood for *chemical similarity*; **a ligand query** stood for *an inhibitor is
  present* (a peptide is deposited as a polymer chain, so four inhibitor-bound structures were
  invisible). Both from Amit's own standing rules, both the same error.
**The operational test, and it is the only one that has ever worked:** do not ask what the measure
found - ask **what it CANNOT REPRESENT**, then pick the second measure to cover exactly that. Two text
searches are one measure run twice.

### A statement can be correct when written and become the most misleading line in the file
`STATE.md` read *"D: has ~40 MB and is not the constraint for anything"* - **true when D-251 wrote it,
and false from 2026-12-06**, while D: being full was the sole reason nothing deployed, for ~190 ticks.
Nobody wrote anything wrong; the world moved and the sentence did not. **So a summary needs its claims
re-read against the machine, not just checked for internal consistency** - which is why the cheap test
(grep the summaries for the markers of what just happened) is run on `STATE.md` and not only on the
archive. It caught the same class again at tick 465: thirteen entries of a week's work in no summary,
**after I had named that exact failure at tick 451** - a failure mode you can name is not one you have
fixed.

### The fourth "our score" figure, for completeness
**+0.3513** is practice-mode, scored on committed rows only - the most flattering of the four and the
one least like the box's own metric. The other three and why they differ: section 4 above and D-329.
**Track 4** (oracle and foundation-model survey) is queued on resources by its own condition, not
blocked on Amit; it has never started, because the guard has read WARN or HALT all session.

### The biology we actually found - and BRAIN.md had NONE of it until tick 491
**Found while trimming `STATE.md`: `PEX6` appeared 0 times in this file and 25 times in
`DECISIONS.md`.** The durable-why file carried every methodological lesson and **not one scientific
finding.** Source for all of it: `analysis/P1-P2-FINDINGS.md` (tick 442), reproducible with
`python -P analysis/P1-between-line-disagreement.py` and `P2-line-selective-genes.py`.
- **PEX6 and PEX10, one pathway, one line.** Six PEX6 stop codons and four PEX10 changes are flat in
  four lines and lethal in **MELJUSO** only. They are adjacent steps of one cycle: PEX6 is the
  **AAA-ATPase motor** that pulls the PEX5 shuttle back out of the peroxisome, PEX10 the **RING
  ubiquitin ligase** that tags it for extraction. **The control that matters: MELJUSO is not a
  fragile line** - its genome-wide fatal rate is 14.7%, mid-pack and *below* HAP1's 17.5%.
- **A dominant-negative inversion, and it is the sharpest thing in the dataset.** PEX6 **T333I** and
  **G505R** - single swaps leaving a full-length protein - kill **all five lines**, while stop codons
  *upstream* of them are tolerated in four. **A broken protein is worse than no protein**: a seized
  motor still gripping PEX1 jams the complex, where absence frees it. Catalytically-dead AAA-ATPase
  mutants are the textbook dominant negative. **Hypothesis, not confirmed** - our feature table says
  only "Chain" at both positions, so neither residue is yet shown to sit in an ATP cassette.
- **SOX10 is the positive control the measure was never told about.** A375 and MELJUSO are the two
  melanoma lines; SOX10 is the pigment-cell lineage's master transcription factor. Given only numbers,
  the measure ranked **those two first and second** with the three non-melanoma lines flat near +0.3.
  **That is worth more than the headline count**: it says the between-line signal is biology.
- **A trap that applies to every death claim here: depletion is not death.** The screen counts cells
  vanishing, which cannot distinguish dying from merely stopping. According to PubMed, SOX10 knockdown
  in melanoma lines *"arrested cell growth ... and induced senescence"* - Cronin et al., *Cancer Res*
  2013;73(18):5709-18, [DOI](https://doi.org/10.1158/0008-5472.CAN-12-4620), **read method ABSTRACT
  only**. So our strongest lineage hit has a published mechanism that **is not death at all.**

### The headline's composition, which only STATE.md and the dashboard carried
**+0.0621 is an UNWEIGHTED mean of three per-gene MCCs**: EEF2 **+0.0833** on 33 scorable changes,
NF1 **-0.3162** on **six**, FBXO42 **+0.4193** on 15. So **54 changes are scored, not the 108 held
out**, and a third of the headline is an MCC on six changes - *"not a measurement"* in D-171's own
words. **Drop that gene and it is +0.2513, four times higher.** The figure is right and unstable.

### Why the box has THREE labels, and the number that limits every conclusion here (D-492)
**From `PROTO5-SPEC.md` section 1, read FULL at tick 509 - a file nothing had cited.** It calls this
*"the highest priority"* of the merged box's design, and the reason is a measurement failure a vanilla
agent found inside proto3 in five experiments:
- **A near-zero LFC is ambiguous between "tolerated" and "never edited".** The screen's table
  annotates the edit a guide is *predicted* to make. **If the deaminase misses the target cytosine in
  its narrow window, the cell keeps two wild-type copies and grows normally** - and the measurement
  records about zero for a change **that never happened**.
- Its anchors: **EEF2 Q415\* at +0.15 and SF3B1 196\* at +0.23**, both of which should be strongly
  lethal, against **CD81 88\* at +0.20**, which should be silent. Same reading, opposite meanings.
- **AND THE MAGNITUDE: "the failure rate looks like a third to a half."**

**THIS IS THE CONFOUND I TOLD AMIT COULD NOT BE CLOSED WITH THE BOX'S FILES, AND IT IS WORSE THAN I
CONVEYED.** Every between-line conclusion rests on it: a change reading ~0 in four lines and lethal in
one may simply have been **edited in one line and missed in four.** I reported the limit correctly and
**understated it, because the project had already quantified it on 2026-12-01 and I had not read that.**
`"third to a half"` appears **once** in `DECISIONS.md` and **zero** times in either summary.
**So: an honest `undetermined` is not caution, it is the only correct answer for a near-zero reading**,
which is why the box provides it as a third label and why D-045 made it the design's first priority.
**The experiment that closes it is unchanged** (D-477): amplicon-sequence the edited locus per site per
line. Until then, no between-line claim can distinguish biology from a guide that did not fire.

### What has ALREADY been tried and lost - read before adding a feature (D-498)
**From `aiscientist/FIVE-TRACKS.md` (Amit, 2026-12-02), read tick 515; uncited until then.** It states
the bar *"so nobody wastes a week beating nothing"*, and the warning was in neither summary:
- **A protein language model feature has already been tested and LOST.** A collaborator tried an
  **ESM-2 150M log-likelihood-ratio** feature: **-0.055 on a hillclimb and -0.016 on a grid**, because
  it **overfits two training proteins and loses on the third** (D-053). **So "add a PLM score as a
  feature" is a KNOWN FAILURE here**, not an untried idea. Nine mentions in `DECISIONS.md`, zero in
  either summary - the single most likely week for a successor to waste.
- **The bar to beat is the physics baseline at mean missense MCC `+0.091`, which is 20% of the
  `+0.441` pooled ceiling** (D-030). **`+0.091` appeared in no summary and on no page** while
  `STATE.md` claimed four figures circulate as our score. **It is the fifth.**
- **A model earns its place only by beating that, measured on the VALIDATION box, never the test box.**

**AND THERE ARE TWO CEILINGS, which I had been conflating.** `+0.441` is pooled over the whole panel
(D-030). `+0.7578` is from a single A375 technical replicate (D-057). **`HIERARCHY.md` says the
ceiling is PER BOX**, because it depends on that box's label reliability - so "23.5% of the achievable"
means nothing without naming which ceiling and which box. **The dashboard quotes `+0.7578` unqualified.**

**Also settled cheaply: `FIVE-TRACKS.md` does NOT conflict with `HIERARCHY.md`.** Its first line says
*"Tracks 1-3 are specified in HIERARCHY.md and running. This file adds 4 and 5."* Track 4 is the
oracle and foundation-model survey this project has carried as "queued on resources" - **its spec was
in the uncited file.**

## 5. Open questions
1. **Screen treatment labels for Zenodo Dataset 4 (`HUMAN_ATTENTION.md` #14):** The Zenodo files omit whether each arm was plain dropout viability or drug/stressor selection (the Hanna 2021 *Cell* full text returned HTTP 403 and was not opened). Obtaining the paper's supplementary screen table will verify whether apoptosis regulators (`BAX`, `BAK1`, `MCL1`) reflect baseline survival or drug selection.
2. **Hackathon Google Doc & Proprietary Evaluation Set (Blocked on Amit):** Sharing the Google Doc with BroadBox organizers (`DEADLINE.md`) and pointing the pipeline at the unpublished 283-gene Broad dataset (which closes the 0.32-second public Zenodo web-retrieval leak documented in `D-029`).
3. **BroadBox check notes requiring scientist sign-off (`D5` / `E16`):** Assistant notes record measurements only; scientific endorsement of continuous-vs-binary task promotion awaits Amit.

## 6. Vocabulary
- **LFC (Log2 Fold Change):** $\log_2(\text{treated guide fraction} / \text{starting plasmid fraction})$; negative means cells carrying that guide depleted, while near-zero is ambiguous between "tolerated mutation" and "unedited DNA".
- **CBE / ABE (Cytosine / Adenine Base Editor):** Catalytically impaired CRISPR-Cas9 fused to a deaminase enzyme that converts `C->T` (`G->A` antisense) or `A->G` (`T->C` antisense) inside a ~5-nucleotide window without cutting both DNA strands.
- **Bystander edit:** An unintended second `C` or `A` inside the guide's editing window mutated alongside the intended target nucleotide; an **attributable** guide has zero bystanders (`knowledge/evidence/hanna2021_measured_qc.json`).
- **MCC (Matthews Correlation Coefficient):** Binary classification correlation using all four confusion-matrix quadrants; invariant to class imbalance and undefined (reported as `not_comparable`, never `0`) when either predictions or labels are constant.
- **Read tags (`FULL`, `PART`, `SCAN`, `ABSTRACT`, `SUMMARY`, `SECONDHAND`, `NOT-OPENED`):** Mandatory provenance label on every claim (`CONTRIBUTING.md`); verbatim quotes are permitted **only** from `FULL` or `PART`.
- **Sealed / Private store:** Held-out truth tables (`private/` in BroadBox, `private/evaluator` in VariantBox, `sealed_pairs.csv` in `sandbox_eval`) excluded by `.gitignore` and audited by `harness/leak_audit.py`.

## 7. Pointers — to take this over, start here
1. **Read first:** [`STATE.md`](STATE.md) (what is running right now), [`INTEGRATION.md`](INTEGRATION.md) (how the four workstreams join), [`RUNNING.md`](RUNNING.md) (5-minute sandbox build), and [`AUDIT_AND_IMPROVEMENTS.md`](AUDIT_AND_IMPROVEMENTS.md).
2. **Verify everything works (`~20 s`, offline):** `python -P check_all.py` (runs JSON RFC 8259 check, provenance validators, chemistry/codon reconciliation, leak audits, `sandbox_eval` 147 tests, `mechanismbox` 39+43 checks, and `variantbox` 53 tests).
3. **Run or inspect sandboxes:** `starter/sandboxes/ffff-proto2` through `ffff-proto5` (mirrored without `private/` under [`sandboxes/`](sandboxes/)); live dashboard at https://ffff-dev-dashboard.ashenoy000.workers.dev.
4. **Who to ask:** Amit Shenoy (project lead & BroadBox sandbox design), Aleena (`sandbox_eval/`), Hoang (`knowledge/` & `src/mechanismbox/`), Patrick & Yoochan (`variantbox/` & features/cases).

