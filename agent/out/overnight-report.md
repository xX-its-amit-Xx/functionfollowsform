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

## Files

- `agent/learn_rule.py` nested leave-one-protein-out learner (produced v4)
- `agent/hillclimb.py` 12-feature stochastic hillclimb with nested estimate
- `agent/hillclimb_logo.py` leave-one-gene-out search over every menu gene
- `agent/fetch_structures.py`, `agent/build_features.py` UniProt numbering, AlphaMissense join
- `agent/build_preamble.py --rule v4`, `agent/run_one.sh v4` the v4 harness
