# How the ground truth is baked into BroadBox (D-007, draft 2026-12-01)
One curated table is the single source of truth. A script `curate.py` (to write) reads it and emits everything, so the box, the dashboard and the report can never disagree:
  curated table (gene, position, ref, alt, LFC, lethal, mechanism_class, evidence_tier, difficulty, db_support, sources)
   -> starter/sandboxes/ffff/private/lfc.csv         replay oracle table (dev set; value column = LFC)
   -> private/held_out_{easy,medium,hard}.json       held-out cases per tier (never public)
   -> private/reference.json                         reference answer per stage
   -> public mechanisms list (the fixed classes + "unexplained")
   -> cases.json                                     dev rows only, for the dashboard
Mapping to BroadBox features (checked against starter/REFERENCE.md):
- Oracle: `replay` over the dev table; key columns gene+position+alt_aa, value column LFC. Agent spends budget to "measure" residues in dev genes. `group_column` = difficulty or mechanism_class.
- Held-out: three listed `new_entity` sets (held_out_easy/medium/hard), keyed by gene+position+alt_aa; the agent can never measure them. Case files in private/.
- Stages (REFERENCE "Stages"): stage 1 `lethal` = `selection` of k=10 per tier (or `values` 0..1); stage 2 `lfc` = `values` per held-out case; stage 3 `mechanism` = `choice` from public:mechanisms + `claims` text (role reviewed) naming the cited assay. Budget 0 from stage 2 on so later stages cannot query.
- Results: 3 stages x 3 tiers = 9 named results, each with `over` its held-out set (precision@10 via top_k_overlap; Spearman via rank_correlation; mechanism accuracy via custom evaluate). Two answer tables, so `evaluate` goes in sandbox.py and the reference in private/reference.json; we write our own reference strategies (conservation baseline, literature-only).
- Variants: only settings/budget/framing differ, so difficulty is NOT a variant; it is the three held-out sets.
- Stage 3 truth only where T2/T3 evidence exists; other held-out cases are excluded from stage 3 scoring and said so in the specification.
Safety: held-out files and Broad data only under private/ or local/; `broadbox check` (hidden-answer checks) must pass; dashboard reads only cases.json (dev) and aggregate run scores.
Open: confirm step order with Amit; need the 283-gene list/BE3D data to build curate.py.

## D-008 addendum: oracle variants (boxes A-D)
A replay, B damp (BE3D), C dry, D hybrid. Same held-out sets and stages. BE3D must be fit on dev genes only. Needs: BE3D repo read, licence, data-sharing OK.

## D-009 addendum: stage 1 distinct regions and feedback modes
Stage 1 answer = 10 residues pairwise >=5 A (AlphaFold structure in the box). Feedback mode F0/F1/F2 set per variant; evaluate rejects overlapping picks. See DECISIONS.md D-009.

## D-010 addendum: learning study
request_schema adds `expected_hits` and `testing`; analysis script `analyze_runs.py` (to write) reads reasoning records -> runs/*.json -> dashboard timeline.

## D-008 revision addendum
Box B = residue-level holdout inside screened genes (BE3D refit after masking); distinct-region distance >= 6 A, default 10 A, sensitivity tested. See DECISIONS.md.
