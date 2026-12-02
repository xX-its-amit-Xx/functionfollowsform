# Backlog — newest decisions at the top. The loop takes the top unblocked item.

- [x] ~~**PROTO6: the pending box changes in ONE edit**~~ **BUILT AND TESTED** (D-059): be_editor,
      base_rate and the measured-ceiling text; 0 hard failures, leak audit clean, all four behaviours
      verified on a served box. The measure list was struck - proto5 already published it. REMAINING:
      pack proto6, re-run holdout_probe with be_editor in its list, regenerate SUBMISSION for v6.
- [ ] ~~PROTO6 original scope~~ (D-058 explains why they are batched - each
      prose edit invalidates check_notes and forces a repair, a repack and a re-send):
      1. the measured +0.7578 ceiling and the 64.8% fatal-replication rate in the agent-visible text,
      2. a purchasable `be_editor` - the same change under the other base editor, a real replicate
         (measurable changes only; it needs its OWN hold-out gate, which D-058 showed is not inherited),
      3. a purchasable calibration item - the fatal base rate among the MEASURABLE changes of the
         protein in front of the agent (D-056: calibration doubled what a weak ranking delivered),
      4. a MEASURE LIST up front (D-055: a collaborator's agent had 15 of 16 experiments refused as
         never-measured and gave up after one success).
      Then `broadbox check`, `leak_audit.py`, `holdout_probe.py` with be_editor in its list, and pack.

- [x] ~~ASK THE COLLABORATOR ABOUT DISTANCE-ZERO NEIGHBOURS~~ **SETTLED without asking** (D-058):
      every box's replay table has one row per change, 3,467 of 3,467, with no editor or cell-line
      column, so a pool built by probing our box cannot hold an editor twin. The artefact was in my
      script only. Their number is unaffected.
- [ ] **QUOTE EVERY TASK-1 SCORE AGAINST +0.7578** (D-057): done in SUBMISSION.md and the dashboard;
      the BOX TEXT is the remainder and rides with the proto6 edit below.
- [ ] **ADD A STRUCTURAL DUPLICATE CHECK TO leak_audit.py** (D-057): a held-out change whose twin
      measurement is purchasable is a leak that no string search can see, because the twin carries a
      different number for the same biology. proto5 passes today (0 of 122); the check should keep it
      that way.
- [ ] **Sell `be_editor`** (D-057): the same change measured by the other base editor - a real
      replicate, free orthogonal evidence, and the kind of purchase Amit asked for. Measurable
      changes only, exactly as `be_guide` is, or it hands over any A375 held-out answer.
- [ ] **Make calibration PURCHASABLE** (D-056): an item that returns the fatal base rate for the
      protein in front of the agent, or a few labelled anchors spanning the cut. Cheap, not the answer
      key, and it removes a failure mode we have now measured.
- [x] ~~Give proto5 a MEASURE LIST~~ **ALREADY EXISTED** (D-059): measured_conditions publishes all
      3,467 purchasable changes, with assay_coverage, positions, guide_counts and five anchors. The
      collaborator's stalled agent was in proto2, which lacked it. Original note: (D-055): a collaborator's agent had 15 of 16 experiment attempts
      refused as never-measured and gave up. Say up front what is purchasable for the protein in
      front of the agent instead of letting it discover the menu by refusal. Track 5.
- [ ] **Track 4 launch (QUEUED on resources)**: exhaustive oracle and foundation-model survey - Evo 2,
      AlphaGenome, CellGemma, Marin, Perturb-seq models, Ensembl VEP, AlphaMissense, stability
      predictors, inverse folding, complex prediction. Brief is aiscientist/FIVE-TRACKS.md. Launch when
      a running workflow finishes; do NOT add a third swarm at WARN with CPU above 55%.
- [x] ~~Bake the DisMech + functional mechanism vocabulary into proto5~~ **DONE** (D-054): two tiers,
      consequence and mechanism, scored separately; packed and emailed.

- [ ] **Settle metric comparability with hoang/knowledge-harness** before any score comparison: read agent/nested_eval.py and establish whether their MCC includes stop-gains. Ours is missense-only on purpose (D-023). Blocks every cross-team claim about which approach is better.
- [ ] **Build `ffff-val`**, the validation box, with targets DISJOINT from proto5's (BRCA1, HNRNPU,
      MED12). Assert disjointness in the build script. Blocks all skill tuning.
- [ ] **Measure the ceiling for each box separately** (the +0.441 is pooled over the whole panel).
- [ ] Track 1: first-principles skill — physics and chemistry rule chart, extending the existing
      baseline (missense MCC +0.091, 20% of pooled ceiling). Needs a rotation/torsion term.
- [ ] Track 2: evolutionary skill - BUT a collaborator already tested an ESM-2 LLR feature and it LOST (-0.055 and -0.016, overfits 2 training proteins and loses on the third; D-053). Do something structurally different or explain why ours would not overfit the same way.
      honestly whether a sequence-to-function model can run locally, or whether a conservation proxy
      from alignments is what we can actually build.
- [ ] Track 3: network skill — apoptosis pathway bank, sub-interactome inference, propagation.
- [ ] Apoptosis pathway bank: curate the known routes first, from primary sources, before generating
      any hypothetical ones.
- [ ] Harness adapters so the box's agent can call each skill as a tool.
- [ ] Live trace sync: budget decisions and notebook entries streaming to the dashboard.
- [ ] Fetch the remaining priority assay datasets (ERBB2 abundance, HRAS activity, KRAS binding:LZTR1).
- [ ] Perturb-seq: no public set with endogenous base edits was found (two searches, u6). Re-check
      the new consortium releases Amit mentioned.

- [ ] **RE-RUN THE 760-CHANGE POWER TEST RESTRICTED TO SINGLE-EDIT GUIDES** (D-069), and again
      stratified by edit count. At two edits the silent fatal rate equals the missense one (11.7% vs
      11.8%), so the label there carries almost no protein information. This decides whether
      physics_verdict's +0.572 is protein signal or editing burden - and with it, how much of task 1
      is real. Nothing else should be built on D-068 until this is run.
- [ ] **SELL THE SILENT-GUIDE ROWS AS A PURCHASABLE NEGATIVE CONTROL** (D-069): 10,716 rows, not
      held-out truth about any protein change, and the one purchase that lets an agent discover the
      editing-burden floor rather than being told it. Sell `n_edits` alongside.
