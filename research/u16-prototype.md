# u16: ffff-proto, a prototype BroadBox on real public data (2026-12-01)

Folder: `starter/sandboxes/ffff-proto/` (copied from `ffff-skeleton`). `src/` and `tests/` untouched.
Build scripts: `research/u16_build.py` (data to private/ tables), `research/u16_baselines.py` (run with `uv run python` from the sandbox folder).

## Result of `uv run broadbox check`
78 tests: 40 passed, 0 hard failures, 3 flags (B10 and F2 answered by assistant notes in `check_notes`; D6 no reference strategy, optional), 16 not run in this version. Check was not run with a trial agent, `pack` or Docker.

## What it is
- Data: Zenodo dataset 4 (Hanna et al. 2021 repackaging, CC BY 4.0), `C:\Temp\ffff\curated\guide_lfc.csv`. Screens: BE3 editor in HAP1, MELJUSO, OVCAR8 (best stop-gain vs control separation, u12).
- Row = gene + position + amino-acid change (`*` = stop); value `lfc` = mean over all guides and the 3 screens making that change; `n_guides` kept. A guide with several edits is counted under its first edit (the stop-gain if any), so multi-edit guides add noise.
- 39 usable genes (at least 3 stop-gain guides in a screen). 29 development genes: 2199 rows in the replay table. 10 held-out genes: BAX, ICAM1, ERBB2, PEX6, FBXO42, MED12, SF3B1, KPNB1, CUL3, BCL2L1 (stop-gain vs control AUC from 0.19 to 0.96; classes: 2 apoptosis, 2 other, 1 oncogene, 2 tumour suppressor, 1 transcription factor, 2 core machinery). Gene classes are my hand labels (unverified).
- Held-out set = 12 cases per gene = 120 cases (40 stop codons, 80 missense), sampled with seed 16. ONE set; easy/medium/hard tiers not assigned.
- Stage 1 `select`: 10 picks from the 120; no two in one gene within 10 residues (proxy for the 10 A distinct-region rule; 3D distance is a later upgrade). Score = overlap with the 10 most depleted distinct changes (greedy on truth with the same rule, so the reference scores 1.0).
- Stage 2 `values`: LFC for all 120. Score = Spearman (ties get average ranks; a constant answer scores 0).
- Stage 3 `claims`: reviewed text, not scored.
- Conditions: specification states that viability vs drug could not be verified (u15-conditions.json was present and is cited): LFC is a proxy and may include drug-response screens; UniProt numbering match unverified.

## Changes vs BOX_DESIGN
1. Held-out rows must be IN the replay table (BroadBox refuses requests for them at no cost; E5 fails otherwise). To keep whole-gene hold-out, the table holds only the 120 listed held-out rows for held-out genes, and all other rows of those genes are dropped, so the agent cannot measure neighbours. The truth is therefore also in private/lfc.csv (public data, still under private/).
2. `framing.origin` must be `real_physical`; context `real_names`; `elsewhere` = published (a well-read agent may recall the paper).
3. Request schema is written by hand (gene free text, position integer range, alt_aa enum) because the derived one listed 1093 positions (B10).
4. No `public:` lists in schemas, no group column, no mechanism table, no `expected_hits`/`testing` fields (all unsupported with replay, u11). Custom `evaluate` is used (distance rule); built-in strategies are therefore not derived.
5. `examples/` written by hand (request, report with list form, submission).
6. Unpicked: 3-tier results, stage-3 scoring, feedback modes F0-F2, damp oracle.

## Baselines (`starter/sandboxes/ffff-proto/runs/<id>.json`; precision at 10 / Spearman; no oracle calls)
| id | precision@10 | Spearman |
|---|---|---|
| broadbox-reference-answer (ceiling) | 1.00 | 1.00 |
| broadbox-uninformed-random (check, 100 draws) | 0.10 | 0.00 |
| broadbox-placeholder-last10-zeros | 0.00 | 0.00 |
| random-picks (mine, 1000 draws) | 0.084 | 0.003 |
| nearest-start (mine; closest to residue 1) | 0.10 | 0.031 |
| stopgain-then-start (mine) | 0.30 | 0.137 |
| stopgain-random-order (mine, 1000 draws) | 0.151 | 0.140 |
Random picks reach 0.20 at the 95th percentile (n=10 picks, so one result moves 0.1). Stop codons alone give most of the gain; "nearest the start" alone does nothing. The 0.30 is one fixed deterministic answer on 120 cases: a single number, not a distribution.

## Problems and open points
- No scripted reference strategy exists (D6 flag): Gate 1 (a sensible approach gets somewhere) is not demonstrated; the baselines above use zero experiments. A strategy that spends the 30 experiments on dev genes is the next piece.
- Held-out truth is noisy: many changes rest on 1 guide per screen (n_guides 1 to 4); noise caps achievable Spearman.
- Spearman is "supporting; information only" in check, precision@10 is primary.
- Gene-pooling over three screens hides screen differences; the 120-case cap means some genes have few lethal changes (ranking is dominated by KPNB1, SF3B1, CUL3).
- `describe.txt` shown to the agent is about 260 KB (it lists the 2199 measurable conditions); may be too long for some agents.
- Check does not test tools such as `serve`; uses uncommitted changes.
