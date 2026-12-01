# Pipeline plan (2026-12-01). Resource guard was WARN: max 3 agents at once, one swarm, units saved to disk.
Phases (each phase saves to disk; skip-if-done):
1. Research swarm (RUNNING): research/u1-base-editing.json, u2-cell-death.json, u3-predictors-evals.json
2. Decision research (next, 3 agents): D1 oracle type (replay vs model) + feedback style; D2 lethality threshold and metric (precision@10 vs Spearman); D3 data curation (public BE3D/Hanna/DMS tables: what is downloadable, licence, gene overlap, leakage).
3. Data curation: public data -> private/ table in starter/sandboxes/ffff/ (never public). Proxy for Broad set; swap at grading.
4. Build box: copy examples/recorded-measurements -> sandboxes/ffff; sandbox.json (replay oracle, key gene+residue, value LFC, held_out genes), instructions.md, SPECIFICATION.md. `uv run broadbox check`.
5. Test agents in box: random, conservation baseline, LLM agent via `broadbox serve`; log to runs/*.json -> dashboard.
6. Present: interactive page (glance/deep, nested terms, excerpts, figures, decision log w/ options + chosen + why) on Cloudflare; link for team.
Decisions are logged in DECISIONS.md with options, evidence, choice, date.
Phase 1b (queued): u4 surprises and unexplained lethal variants, see research/QUEUED-u4-surprises.md. Feeds HUMAN_ATTENTION.md and a "strange cases" section of the page.
Phase 1c (queued): u6 Perturb-seq/DepMap surrogate data, see research/QUEUED-u6-perturbseq.md. Phase 1d: u5 gap-fill (running).
Phase 1e (queued): u7 database alignment (gnomAD, ClinVar, STRING/PPI, DisMech), see research/QUEUED-u7-alignment.md. u6 running.
Case set structure: easy/medium/hard (D-003). Curation phase builds the tiered table; per-tier scores go on the dashboard.
Phase 1f (queued): u8 spatial proteomics (HPA, OpenCell, proximity labelling), see research/QUEUED-u8-spatial.md.
Eval structure: 3 stages (D-005) x 3 difficulty tiers (D-003). Dashboard shows the 3x3 grid. u6 done; need the 283-gene list for overlap and DepMap strange-case list.
Curation phase output: cases.json (dev, public) + private table (held-out). Dashboard has a Cases browser (empty until data). Not yet redeployed.
Build order: curate.py (needs data) -> sandboxes/ffff from examples/recorded-measurements per BOX_DESIGN.md -> broadbox check -> baselines -> dashboard.
Box comparison (D-008): build A/B/C/D, run same agents, compare per stage x tier. Need BE3D repo review (next research unit u9).
Learning study (D-010): calibration per query, revision after contradiction, precision gain per query; dashboard timeline. Done: u1-u8. Running: u9 (BE3D repo).
Phase now: start with the 47 genes (D-011). u10 extracting list; u11 testing the box skeleton on fake data (is our design accepted by broadbox check?). Case studies logged in casestudies/ and shown on the dashboard.
