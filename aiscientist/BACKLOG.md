# Backlog — newest decisions at the top. The loop takes the top unblocked item.

- [ ] **ASK THE COLLABORATOR WHETHER THEIR POOL ALLOWS DISTANCE-ZERO NEIGHBOURS** (D-057): their
      nb_term uses d <= W, which includes d = 0. If any of their three target proteins carries A375
      rows, a change's be4 twin is a distance-zero neighbour of its be3 row and informs itself - the
      exact artefact that gave me Spearman +0.606 before I excluded the residue. Their targets may
      well be single-editor, in which case this does not touch them. Ask; do not assume.
- [ ] **QUOTE EVERY TASK-1 SCORE AGAINST THE MEASURED +0.7578 REPLICATE CEILING** (D-057), not only
      against the estimated +0.441. Update the box text, SUBMISSION.md and the dashboard.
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
- [ ] **Give proto5 a MEASURE LIST** (D-055): a collaborator's agent had 15 of 16 experiment attempts
      refused as never-measured and gave up. Say up front what is purchasable for the protein in
      front of the agent instead of letting it discover the menu by refusal. Track 5.
- [ ] **Track 4 launch (QUEUED on resources)**: exhaustive oracle and foundation-model survey - Evo 2,
      AlphaGenome, CellGemma, Marin, Perturb-seq models, Ensembl VEP, AlphaMissense, stability
      predictors, inverse folding, complex prediction. Brief is aiscientist/FIVE-TRACKS.md. Launch when
      a running workflow finishes; do NOT add a third swarm at WARN with CPU above 55%.
- [ ] **Bake the DisMech + functional mechanism VOCABULARY into proto5** (Amit, 2026-12-02): 4,724
      mechanism units, 1,390 distinct after splitting on semicolons, 366 recurring terms. NOT as ground
      truth - D-049 measured 0 usable rows - but as the controlled language the agent uses to NAME a
      mechanism. Then repack, leak-audit, update the Doc, and email both archives.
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
