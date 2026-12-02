# Cross-pollination: Track 3's king reads Tracks 1 and 2 through structural engineering

King of Track 3 (network, data and the route to death), 2026-12-02. Lens assigned: **structural
engineering — load paths, and how a structure fails at the point you did not model.**

Required output per `aiscientist/HIERARCHY.md`: one transferable **mechanism**, stated as what acts on
what; then what it predicts about another track's skill that that track has not noticed; then the cost,
and whether I would do it.

**The point, first.** Under a fixed fatal budget, an abstention is not a neutral act. It is a transfer
of decision load. The load goes to whichever path is available everywhere at no cost, which in this
project is gene reputation (`DECISIONS.md` D-013) and guide count (D-051) — the two paths we have
already measured as not-biology. Every honest abstention in Tracks 1 and 2 moves load onto them, in
proportion to the abstention fraction, and no number in either track measures that. The abstention
fractions run from 11.2% to 90.7% across our five skills; the largest effect any track has measured is
+0.0132. The joint dominates the members.

Plain-language note, because a document is read alone. **MCC** is the Matthews correlation coefficient:
a score for a yes/no prediction computed from all four cells of the confusion matrix (true positives,
true negatives, false positives, false negatives), so it sits near zero for any constant answer.
**LFC** is log fold change, how much a cell population carrying one change shrank across the screen on
a doubling scale. **RSA** is relative solvent accessibility, the fraction of a residue's surface still
touching water once the protein folds; below about 0.25 we call it buried. **pLDDT** is AlphaFold's own
per-residue confidence in a **predicted** structure, 0 to 100. **Fatal budget**: our evaluator ranks a
group's changes by the predictor and calls the top *n* fatal, where *n* is the number that truly are, so
every predictor spends the same number of positive calls and none wins by being trigger-happy.

---

## 1. The mechanism, in structural-engineering terms, with no metaphor in it

Two words that are routinely confused and whose difference is the whole mechanism:

- **Strength** is the force at which a member breaks (kilonewtons).
- **Stiffness** is force per unit of deflection — how much force it takes to move the member a given
  distance (kilonewtons per millimetre).

Now the mechanism. Put two columns side by side under one rigid beam and press down. The beam is rigid,
so both columns must shorten by the *same* amount: that equal-displacement requirement is called the
**compatibility condition**. Equal displacement with unequal stiffness forces unequal load. Each column
takes a share

    F_i = F_total x k_i / sum(k_j)

where k is stiffness. **Stiffness decides where the load goes. Strength only decides whether the path
survives the share stiffness gave it.** A stiff weak column takes most of the load and fails; a
flexible strong one beside it is barely touched.

The second half, which is the part that kills people. Remove a member from the *analysis* — set it to
zero, idealise the joint as a frictionless pin, declare a partition "non-structural" — and the force it
was carrying **does not disappear from the building**. It redistributes along the next-stiffest path,
and that path is frequently a component that carries real force and has **no capacity term anywhere in
the model**. So the failure appears at a place the engineer never checked, because the model said there
was nothing there to check.

Two primary cases, both read SECONDHAND (standard engineering-failure literature recalled, no primary
investigation report opened in this unit — flagged so no number below rests on them):

- **Hyatt Regency walkway, Kansas City, 1981.** The walkway beams were adequate. A detail change
  replaced one continuous hanger rod with two shorter ones, which doubled the force at a box-beam
  connection that was never re-analysed because the original model treated it as a pass-through. The
  members were fine; the joint carried twice its force and had no capacity term.
- **Ronan Point, London, 1968.** The precast wall panels were adequate. A gas explosion removed one
  panel, and the floors above had no alternate path because the joints carried no ties. One local
  failure propagated through the whole corner of the building.

The code remedy after Ronan Point is instructive, because it is **not** "make the members stronger". It
is two things: **tie forces** — a minimum force every joint must be able to carry whether or not the
analysis assigns it one — and the **notional-removal (alternate-path) check** — delete each key element
in turn and demonstrate that the structure still stands. Both are statements about joints, imposed
precisely because the analysis is known to be silent there.

**The generalisable principle, which is why this travels:** in any system where parallel paths must
satisfy a shared completion requirement, the path that is *available* takes the load the path that
*declines* gives up, and the quality of the available path is irrelevant to whether it gets the load.
The same principle runs in network routing (traffic sheds to the lowest-latency surviving link, not the
highest-capacity one, which is how one failed link cascades), in hospital triage (removing a specialist
service routes those patients to the emergency department, which has capacity in no plan), and in
electrical power grids (tripping one line redistributes current by impedance, not by thermal rating,
which is the standard cascade). The signature is always the same: **the component that fails is the one
with force and no modelled capacity.**

---

## 2. What our structure actually is, member by member

| part of the building | part of this project |
|---|---|
| applied load | the fatal budget — the fixed number of fatal calls that must be spent |
| compatibility condition | the agent must rank **every** change of the protein in front of it; it cannot leave a row unranked |
| parallel load paths | `physics_verdict`, `evo_conservation`, `evo_coupling`, `scorability`, `propagate`, **plus gene reputation and guide count** |
| a path's stiffness | the fraction of rows on which it commits rather than abstains, weighted by what it costs to consult |
| a member's strength | its measured MCC on the rows it does commit on |
| the joint with no capacity term | what happens to the budget on the abstained rows |

Stiffness, measured. All five figures are read FULL from our own repository in this unit:

| path | commits on | abstains on | source, read FULL |
|---|---|---|---|
| gene reputation | 100% of rows, zero cost | 0% | D-013: precision@10 **0.30**, equal to the stop-gain-first no-experiment baseline, from an agent whose own notebook said its picks "rest on gene-essentiality prior" |
| guide count | 100% of rows, zero cost | 0% | D-051: "fatal if and only if one guide" scores MCC **+0.8662** with zero false positives on the three-valued label |
| `evo_conservation` | 88.8% | **11.2%** | `aiscientist/skills/evo_conservation.md` |
| `scorability` | 73.3% | **26.66%** | `aiscientist/skills/scorability.md` |
| `physics_verdict` | **50.09%** (8,380 of 16,729 rows) | 49.9% | `aiscientist/skills/physics_verdict_score.json`, `validation_headline/coverage_rows = 0.5009` |
| `evo_coupling` | 26.2% (8,184 of 31,272 positions) | **73.8%** | `aiscientist/skills/evo_coupling.md` |
| `propagate` | 9.3% | **90.7%** | `aiscientist/skills/propagate.md` |

Read that table as an engineer. The two stiffest members in the building are the two we have proved are
not biology, they are available on every row at zero cost, and every honest skill we have built declines
load in their favour. That is the load path.

---

## 3. What this predicts about Track 1's `physics_verdict` that Track 1 has not noticed

### First, the prediction I had and checked and withdrew — because that is the discipline

My opening hypothesis was that `physics_verdict` had committed Track 3's own measured failure mode F1:
carrying a fatal budget computed on all rows onto an abstention-reduced set, which
`aiscientist/track3-network/data/budget_shift.json` measures as worth **+0.0344 of free gain against
+0.0097 of honest gain, 3.5x**, with a random-ranking null of **-0.0002 over 200 seeds** — so no null
check can catch it, because it pays out only to a predictor that already has signal.

**That hypothesis is wrong and I am recording it as wrong.** `aiscientist/skills/physics_verdict_score.py`
lines 65-70, read FULL, with its own docstring verbatim:

> `def budget_confusion(scores, truth, speak, budget):`
> `    """Every row stays in the denominator. Only spoken rows may consume the budget."""`

and lines 157-158, where both arms are budgeted at the **full** group's fatal count `n_fatal`:

> `b = budget_confusion(base, truth, [True] * len(grp), n_fatal)`
> `v = budget_confusion(verd, truth, sp, n_fatal)`

Track 1 tied this joint, in the conservative direction. It also publishes the group-restriction effect
instead of hiding it: the baseline reads **+0.0879** over all 105 scorable groups and **+0.0985** over
the 93 groups where the verdict is defined, so dropping the fully-abstained groups is worth +0.0106 to
the *baseline*, and Track 1's `+0.0132` delta is quoted on the matched 93. The code comment says so:
"THE COMPARISON HAS TO BE ON THE SAME GROUPS."

So what follows is not a scoring error. It is the harder thing: **three correct harness conventions
that are mutually incomparable, none of which is the box's.**

### Prediction 1 — the forfeited quarter of the budget, computed from Track 1's own confusion matrices

From `physics_verdict_score.json`, `validation_headline` (read FULL by script):

| quantity | abstention ON (the headline) | abstention OFF |
|---|---|---|
| true positives + false negatives = fatal rows = budget | 369 + 1,372 = **1,741** | 548 + 1,193 = **1,741** |
| true positives + false positives = fatal calls actually spent | 369 + 929 = **1,298** | 548 + 1,193 = **1,741** |
| **budget forfeited** | **443 (25.4%)** | 0 |
| pooled MCC, verdict | **+0.1218** | **+0.1809** |
| pooled MCC, baseline | +0.1693 | +0.1693 |
| mean per-group MCC, verdict | **+0.1117** | +0.1001 |
| mean per-group MCC, baseline | +0.0985 | +0.0879 |

The 443 is **COMPUTED by me in this unit** by subtraction (1,741 − 1,298); Track 1 does not report it.
Measure: pooled confusion matrices over the 44 non-proto5 panel genes, missense only, at the
5-fatal/20-total gate, per-group budgets then pooled.

Two things Track 1 publishes and does not reconcile. **Switching abstention on raises the per-group mean
(+0.1001 → +0.1117) and lowers the pooled number (+0.1809 → +0.1218), taking it from above the
baseline's pooled +0.1693 to well below it.** The sign of the entire abstention channel flips with how
the budget is allowed to redistribute. That is not a paradox and it is not noise; it is the load-path
signature. The per-group mean lets each gene's budget redistribute *inside* that gene, so abstaining on
a gene's uncertain rows concentrates the budget on its confident ones — a local gain. The pooled number
makes all genes compete for one budget, so a gene the skill is silent on forfeits its whole share, and
the structure fails there.

**The prediction, and it is about deployment, not about the harness:** in the box, the agent's budget is
pooled-like, not per-gene — it ranks every change of one protein against every other, and it **cannot
forfeit**. So the quantity that transfers is not `+0.1117`. It is a mixture: 50.09% of rows at the
skill's own accuracy, 49.9% of rows at whatever the agent's zero-cost fallback is worth, and 443 fatal
calls per 1,741 that the harness throws away and the box must spend. Nothing in Track 1's score file
measures the second term. Its own "what the SCORE does not cover" list names the three-valued label, the
contaminated negatives, guide depth, independence and isoform choice — five real limits — and does not
name this one.

### Prediction 2 — the Ronan Point case: two proteins with no alternate path, declared nowhere

`physics_verdict_score.json` reports 12 of 105 scorable groups with `coverage: 0.0` — the skill abstains
on **every row** — and names them: BRCA2 and NF1 (BRCA2 be3 A375 at n=159 with 54 fatal, BRCA2 be3 HA1E
at n=159 with 59 fatal, and ten more). Track 1 handles this correctly for scoring: "undefined is not
zero (D-021)", and those groups are dropped from the matched comparison.

Undefined is not what the box gets. The box gets one protein at a time. For a protein where the tool
abstains on 100% of rows, the tool contributes nothing while still consuming the agent's attention and
its tool budget — and **the agent discovers this by calling the tool and getting silence, row by row**.
There is no tie force: no adapter returns, per protein, before anything is spent, "my coverage on this
protein is zero, use another path". `sidechain_environment`'s own cannot-say already states the physical
reason — no AlphaFold model for BRCA2, and NF1 past canonical ~593 is a different 593-residue isoform —
and NF1 is one of D-300's four non-canonical genes (P21359-2). So the two largest proteins in the panel
are structurally invisible to the whole physics track, and the headline per-group mean is computed on a
set that excludes them **by construction**. A reader of the headline cannot see that; a reader of the
`groups_where_verdict_mcc_undefined` list can, and the headline does not point at it.

### Prediction 3 — the cheapest to check, and the one that bites a cross-track claim already in print

The three tracks use **three different boundary conditions at the same joint.** All three verbatim, all
read FULL in this unit:

- **Track 1**, `physics_verdict_score.py`: *"Every row stays in the denominator. Only spoken rows may
  consume the budget."* → abstained rows are scored as predicted-negative; the budget is held at the
  full group's fatal count; the unspendable share is **forfeited**. This **penalises** abstention.
- **Track 2**, `evo_conservation_score.py`: *"abstained rows are DROPPED from the pair, not filled with
  a middle rank, so a pair survives only if at least 20 committed rows and 5 fatal ones remain."* → the
  denominator **shrinks**. This **forgives** abstention.
- **Track 3**, `budget_shift.json`: *"the fixed fatal budget MUST be recomputed on the reduced set ...
  Carrying it over is failure mode F1 and inflates the score with no new biology."* → shrink, with the
  artefact's size measured (+0.0344 free against +0.0097 honest; random-ranking null −0.0002).

`aiscientist/skills/evo_conservation.md` already prints, as its own headline conclusion: *"On validation
it reaches 9.8% of the pooled ceiling against physics's 23.1%."* **That comparison is made across two
conventions.** Physics abstains on 49.9% of rows under the convention that charges for abstention;
conservation abstains on 11.2% under the convention that does not.

Direction, stated so it cannot be argued away later: this particular mismatch runs *against* the winner
— physics is quoted under the harsher rule and still wins — so Track 2's **conclusion** ("conservation
is not a better predictor here; use it for the disagreement, not the score") is robust and I am not
disputing it. The **magnitudes** are not comparable, and the next comparison made across these
conventions has no such protection, because which way the bias runs depends only on which skill abstains
more. With abstention fractions spread from 11.2% to 90.7% and the largest measured effect in the
project at +0.0132, **the choice of convention at this joint is roughly an order of magnitude larger
than any biology we have found.** It is the single most powerful free parameter in the project and nobody
owns it.

One joint that *is* already tied, and should be credited rather than re-litigated: every scorer imports
`features/baseline.py`'s `control_thresholds()`, `evaluate()`, `mcc()` and `confusion()` **unchanged and
on purpose**, so the labels and the budget rule cannot drift between tracks. Track 2 also states the
cost of that tie correctly — both sequence-side negatives share one label set, so they are not
independent with respect to a defect in the labels (D-034). That is the right kind of fix: a shared
member with a declared capacity.

---

## 4. The design change: a tie force, a stiffness register, and a notional-removal check

Not "make the members stronger". Three things, all about joints.

**(a) One declared convention, and it is the box's, not a harness's.** Every skill's score file reports
the same number three ways, named: **forfeit** (Track 1's rule — a floor on the skill's value),
**shrink** (Track 2's and Track 3's rule — a ceiling), and **fill**, the deployed one: abstained rows
stay in the denominator and are ranked by the stiffest zero-cost path actually available in the box.
Two fills, because we have measured both: gene-mean rank (D-013) and guide count (D-051, MCC +0.8662).
"Fill" is the only one of the three that answers the question the box asks, which is *what is this skill
worth to an agent that cannot abstain.* Why not just pick one of the existing two: because both are
statements about a scoring script, and the box's boundary condition is neither. Why not drop "forfeit"
and "shrink": because the floor-and-ceiling pair is how a reader checks that the fill was not chosen to
flatter.

**(b) The tie force: per-protein coverage, returned before anything is spent.** One extra field on every
adapter's response — this skill's committed-row fraction for the protein in front of the agent, with
`0.0` where it is zero. BRCA2 and NF1 get declared, not discovered. This is literally the post-Ronan-Point
minimum tie: a capacity the joint must state whether or not the analysis asked for one.

**(c) The stiffness register.** One table, one row per skill: committed-row fraction; the MCC of each
zero-cost fallback **on exactly that skill's abstained rows**; and the product. A skill whose abstained
rows are rows the gene prior already ranks correctly is carrying no load at all, however good its score
on the rows it speaks on. This is the number that tells five skills apart from one skill and four
non-structural partitions.

**(d) The notional-removal check (alternate-path analysis).** For each skill in turn, recompute the
composite under convention "fill" with that skill deleted and its rows returned. The drop is what that
member carries. Blocked: there is no cross-track composite, and `ffff-val` does not exist (top item of
`aiscientist/BACKLOG.md`). Specification now, implementation after.

Track 2 has already executed this kind of fix once, in the right place, and it should be the template
for (c) rather than a one-off: it measured that a floor on effective sequence count selects on the
property under study (median Neff correlating +0.8852 with an independent conservation measure, deleting
every column of KRAS, NRAS, MED12, PIK3CA, SF3B1, RPS20 and SNRPD1 at Neff ≥ 3), swapped the gate for an
unweighted species count at rho −0.1701, and recovered SF3B1 from zero coverage to +0.2739 on 152 fatal
calls. That is a gate-selection audit, and it is the only one in the project. Track 1 performed the
measurement for its own gate — fraction buried runs 0.012 / 0.126 / 0.399 / 0.561 across pLDDT bands
0-50 / 50-70 / 70-90 / 90-100, so its pLDDT floor **is** a burial filter — and reported it without
changing anything. Nobody has run it on the **composite** gate, whose selection is the product of five
gates chosen independently.

---

## 5. Cost, and whether I would do it

| item | cost | would I |
|---|---|---|
| (a) three-convention reporting | **~half a day, one script, no new data.** Every adapter runs and takes a change list; `baseline.py`'s `evaluate()`, `control_thresholds()` and `mcc()` are already imported unchanged by three separate scorers, so all three conventions compute from one row table in one pass. Both fallback rankers exist (D-051's rule is implemented; `propagate` already computes `score_minus_gene_mean`). | **Yes, now.** |
| (b) per-protein coverage field | **~an hour per adapter, five adapters.** Pure addition; changes no score. | **Yes, now.** |
| (c) stiffness register | **~half a day**, same row table as (a). | **Yes, now.** |
| (d) notional-removal check | **Blocked.** Needs a cross-track composite (does not exist) and `ffff-val` (does not exist, top BACKLOG blocker). Spec is ~2 hours. | **Spec yes, build no.** |
| raising any skill's coverage by loosening its threshold | — | **No.** That is strengthening a member when the joint is the problem, and Track 1 already measured that its own floor is a burial filter, so loosening it would re-couple the skill to the baseline's RSA feature. |

**Why now and not later, and this is the only argument that matters.** `ffff-proto5` is touched **once**
(HIERARCHY.md). The convention at this joint is chosen at that moment whether or not anyone chooses it,
because the agent will fill the abstained rows with something. After the run the number is spent and the
convention cannot be re-chosen without burning the box. Items (a) to (c) cost about a day and a half
total, need no new data, need no box, and are not blocked by `ffff-val` — they are measurements *about
our own skills*, not about either box. The validation-to-test gap that HIERARCHY.md calls the most useful
result this structure can produce will be produced in part by the composite gate, and if the gate is
unmeasured that part of the gap will be read as biology. That is retraction number ten, pre-booked.

Machine state when this was written: resource guard **WARN** (ram_free 25.7 GB / 20%, cpu 18%,
commit 87%, C: 24.3 GB free, D: 3.7 GB free, 57 Claude processes). Nothing in this unit was heavy — one
markdown file and four read-only scripted reads of repository files.

---

## 6. What this does not cover

- **I ran no experiment and fitted nothing.** Every number is read from a file in this repository in
  this unit, except the 443 forfeited budget calls, which is my own subtraction from Track 1's published
  confusion matrices and is **COMPUTED**, not reported by Track 1.
- **My first hypothesis was wrong** and is recorded above as wrong: `physics_verdict` does **not** carry
  a stale budget onto a reduced set. Had I written the note without reading
  `physics_verdict_score.py`, this document would have accused Track 1 of Track 3's own failure mode on
  the strength of a plausible mechanism. The lens generated a correct mechanism and an incorrect target;
  only the code read separated them.
- **The stiffness-share equation is exact only for linear elastic parallel members under a compatibility
  constraint.** An agent is neither linear nor elastic. What transfers is the **direction** — an
  always-available zero-cost path takes the load an abstaining path gives up — not the coefficient. I
  claim no `k_i / sum(k_j)` for agent behaviour, which is exactly why item (c) *measures* the share
  rather than predicting it.
- **No claim that the deployed mixture is worse than the reported number.** It could be better: the
  agent's prior on the abstained rows might beat the skill's accuracy on the rows it commits on. That is
  the thing nobody has measured, and the asymmetry is the finding, not its sign.
- **Nothing here touches the one-sidedness of the assay.** A near-zero LFC stays ambiguous between
  tolerated and never-edited at an editing-failure rate of roughly a third (D-045). Every MCC quoted
  above, on every convention, rests on a negative class known to be contaminated, and all three
  conventions inherit that equally. Fixing the joint does not fix the labels.
- **`ffff-proto5` was not opened and its `private/` was not read or listed in this unit.** Its three
  target gene names (BRCA1, HNRNPU, MED12) are quoted from `physics_verdict_score.json`'s
  `_meta/test_set`, a file in our own repository.
- **The two engineering failure cases are SECONDHAND** — standard failure literature recalled, no
  primary investigation report opened. They illustrate the mechanism; no number in this document rests
  on them. The mechanism itself (parallel-path share by stiffness under a compatibility condition) is
  elementary statics and needs no citation to be checked: it follows from equal displacement and
  unequal k.
- **No fetched content.** No network call was made in this unit, so no fetched text could have acted as
  an instruction.
- **What the checks I ran do not cover:** I read the two scorers' abstention handling and the three
  conventions' own words. I did **not** re-run either score, did not verify that
  `physics_verdict_score.json` was produced by the version of `physics_verdict_score.py` now on disk, and
  did not check Track 2's `evaluate()` call path line by line beyond its own stated note. A mismatch
  between a published score file and its current script would pass every reading above.
