# Overnight harness hillclimb, 2026-12-01/02

Box: `ffff-proto2` (team repo pulled to `2e89969`; the box itself is unchanged by that pull).
Headline: mean missense MCC over HNRNPU, KPNB1, SF3B1. Ceiling about +0.45.

## Protocol

The scored box reads one fixed held-out set. Tuning a rule against scored runs fits that set and
nothing else, so every search below ran offline on changes the box leaves open to anyone, measured
through the local oracle (`probe_oracle.py`), never touching `private/` or any held-out value. A
candidate counted as better only if it won under nested selection (chosen without the protein or
gene it was read on). Paid trials were reserved for confirming a candidate that had already won
offline.

## Scored runs (sonnet, 3 replicates each)

| harness | mean missense MCC | HNRNPU | KPNB1 | SF3B1 |
|---|---|---|---|---|
| none (sonnet baseline) | -0.005 | +0.026 | -0.167 | +0.125 |
| v3 (burial + order, call 42%) | **+0.238** | +0.350 | +0.273 | +0.091 |
| v4 (neighbour-corrected, call 30%) | +0.191 | **+0.531** | -0.083 | +0.125 |

Reference bars: coin flip +0.117, random 95th percentile +0.184, team reference +0.107.

All three replicates of each harness scored identically. The agent is a faithful executor: on v4
its 24 fatal calls match, 24 of 24, the rule applied to its own 60 measurements
(scratchpad `obey.py`). So a paid run is a deterministic readout of one rule on one fixed
held-out draw, and repeating it adds no information.

## Offline evidence (simulated held-out draws of open changes)

| rule | simulated MCC | how it was read |
|---|---|---|
| v3 | +0.28 to +0.30 | fixed rule |
| v4 | +0.37 to +0.38 | fixed rule, fresh seeds, real budget; ahead on all three proteins |
| v4 learned, nested leave-one-protein-out | +0.325 (v3 +0.280) | honest estimate of v4's selection |
| 10-seed hillclimb over 12 features, nested | +0.379 (v4 +0.377) | harder search buys nothing |
| hillclimb, in-sample | +0.54 | selection optimism, not signal |
| + AlphaMissense on v4, best weight | +0.38 to +0.39 | helps HNRNPU, SF3B1; hurts KPNB1; rejected |
| AlphaMissense alone | +0.29 to +0.30 | strong, but redundant with burial and order |
| rule chosen on 13 other scoreable genes, read on targets | +0.16 to +0.33 over 3 seeds (v4 +0.37) | other genes are mostly non-essential; their labels teach little |
| inside those 13 genes, leave-one-gene-out | search +0.06 to +0.10, AlphaMissense alone +0.10 to +0.11, v4 +0.05 | near-noise everywhere; nothing transfers to the targets |

## Conclusions

1. **The agent side is done.** Sonnet carries out the harness rule exactly. Further prompt work
   cannot raise the score; only a better rule can.
2. **The rule is at the ceiling of the free information.** Structure, chemistry, AlphaMissense,
   3,172 open changes over 36 more genes and 10 seeds of search all plateau at about +0.38 simulated. v4 is on that plateau.
3. **v3 against v4 on the real held-out set is one draw.** v4 is ahead by +0.05 to +0.08 in every
   offline test and behind by 0.047 on the one scored draw, whose draw-to-draw sd is about 0.08.
   Picking whichever scored higher on the held-out set would be selecting on the test set. Which to
   submit is a call for the team; the offline evidence favours v4, the one scored draw favours v3.
4. **What would move the ceiling** is information the box does not offer for free: edit efficiency
   (the near-zero LFC ambiguity in `PROTO5-SPEC.md` section 1), per-guide reliability, or a box
   with more than three targets to select on.

## Maximisation pass: nested search, null, exhaustion (2026-12-02)

Question: is anything inside a declared, reproducible search space better than v3 and v4? Tool:
`agent/nested_eval.py`. Every number below comes from `agent/out/nested-summary.json`.

**Range.** On the open pool the three targets give: random/permuted labels about 0.00 (null p95
+0.08 to +0.12 depending on the method), v3 +0.30, v4 +0.376, ceiling of the free information
about +0.45. Draw noise within one simulated held-out set is sd 0.08 to 0.09.

**Method.** Every repetition selects on one set of draws (seed 1000+s) and is read on disjoint
draws (5000+s), nested leave-one-protein-out, 12 repetitions of 3000 climb iterations each.
Held-out size 28/26/28, budget 18 neighbours, neighbours chosen nearest the held-out residues.
Two extra readings must not regress: draws matched to the held-out tier composition, and a
half-size held-out set (denser neighbours). The objective is 0.75 mean + 0.25 worst protein.
`n_guides` enters only as a weight on neighbours the agent measures, never as a held-out feature.

**Search space.** Feature weights (the 12-feature menu), neighbour window 10 to 60, strength K
0 to 3, nearest or coverage selection, shrinkage to the protein mean, guide-count weighting,
triangular kernel, call fraction 0.20 to 0.45. Two procedures: stochastic hillclimb and an
exhaustive grid over the v3/v4 interpolation family.

| rule, nested LOPO, primary regime | MCC | vs v4 (95% CI over repetitions) |
|---|---|---|
| v3 | +0.302 | -0.074 |
| v4 | +0.376 | |
| hillclimb, 12 features | +0.341 | -0.035 (-0.062, -0.009) |
| interpolation grid | +0.357 | -0.019 (-0.026, -0.013) |
| hillclimb + ESM-2 150M LLR feature | +0.321 | -0.055 (-0.080, -0.030) |
| grid + ESM-2 feature | +0.361 | -0.016 (-0.020, -0.011) |
| grid, matched draws | +0.376 | +0.002 (-0.006, +0.011) |
| grid, dense draws | +0.358 | -0.010 (-0.026, +0.005) |
| call fraction that follows the measured fatal rate | +0.376 | +0.002 (-0.004, +0.007) |

Nothing beat v4. The grid ties it in the matched regime and loses by 0.02 in the primary one, and
both searched procedures sit well above the permutation null (p95 +0.08 hillclimb, +0.12 grid), so
the signal is real and the search just does not find more of it. Richer search (12 features, an
ESM-2 feature) overfits the two training proteins and loses on the third. Doubling compute (1500
to 3000 iterations, new seeds) did not change a ranking. The leave-one-gene-out recheck on the 13
other scoreable genes again gave a search rule of +0.32, +0.21, +0.16 on the targets against v4
+0.39, +0.38, +0.37.

**v4 against v3.** Offline v4 beats v3 by +0.07 (paired simulation sd 0.088,
P(v4 > v3) = 0.80). The one scored draw had v3 ahead by 0.047, which is inside the 9% lower tail
of that distribution: unlucky for v4, not contradictory. It does not justify selecting on that
draw, so the default stays as shipped; the choice between v3 and v4 remains the team's.

**What was not claimed.** "Maximal" means no better candidate in this search space. The finite
140-variant pool and three proteins dominate the uncertainty, which the draw-level intervals do
not include. `nested_eval.py final` (pooled finalist on fresh seeds) is in-pool and optimistic by
construction; it is labelled so in the code and was not used as evidence. The bounded budget
sweep (flat above 12 neighbours) was exploratory and its output was not archived.

**Stopping evidence.** Two procedures, two reading regimes, ESM ablation, doubled compute,
permutation null and leave-one-gene-out all agree: no candidate improves on v4, and gains from
further search sit inside the repetition noise.

## Files

- `agent/nested_eval.py` multi-seed nested evaluator, search, null, paired and adaptive checks
- `agent/esm_features.py` ESM-2 masked-marginal feature (needs torch; not part of the repo env)
- `agent/out/nested-summary.json` summaries behind the table above (no variant-level data)
- `tests/test_nested_eval.py` synthetic-data tests of draws, leakage, neighbour term, MCC

- `agent/learn_rule.py` nested leave-one-protein-out learner (produced v4)
- `agent/hillclimb.py` 12-feature stochastic hillclimb with nested estimate
- `agent/hillclimb_logo.py` leave-one-gene-out search over every menu gene
- `agent/fetch_structures.py`, `agent/build_features.py` UniProt numbering, AlphaMissense join
- `agent/build_preamble.py --rule v4`, `agent/run_one.sh v4` the v4 harness
