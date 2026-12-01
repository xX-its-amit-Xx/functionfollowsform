# u17: a stage 3 ("why is this change lethal?") that BroadBox accepts

SYNTHETIC test data only (6 invented genes, 60 cases, seed 7). Nothing in `src/`, `tests/` or the original `ffff-skeleton/` was edited. Tests ran in copies: `starter/sandboxes/ffff-stage3-test/` (alternatives 2 and 3, plus the anchor fix) and `starter/sandboxes/ffff-stage3-test-perfield/` (alternative 1, one choice field per case). Snapshots of the intermediate configs and reports: `C:\Temp\ffff-s3\`.

Terms: **E3** is BroadBox's hard-failure test "no never-shown value appears in a public place". The **reference answer** is the creator's best possible answer, which BroadBox scores to set the top of each result's scale. **Tier T2/T3** (D-001): T2 is follow-up cell data, T3 is a single-protein assay.

## 1. Exactly why E3 fired

Source: `src/broadbox/check/leak.py`, function `never_shown`.

1. E3 collects every text value of `private/reference.json` ("strict strings", at least 8 characters, per `check-policy.json` `scan.min_string_chars`). Our reference had the mechanism labels `catalytic_site`, `structural_core`, `localisation_signal`, `unexplained`, `interface`.
2. It searches every public file and everything the agent can read (`public.json`, `lab/public/mechanisms.json`, `sandbox.json`, `examples/submission.json`). The label list is public by design (the agent must pick from it), so it matches: hard failure.
3. The one escape is `_interface_values`: strings that are public *by the interface itself* are not findings. That set is built from the lists named by a **top-level** field's `from`, `of` or `keys`, plus held-out set names, listed case ids and settings. Our `choice` sat inside a table **column**, and the code reads only `d.get("from")` at the field's own level. So `public:mechanisms` was never recognised as interface, and the labels counted as leaked answers.
4. Reproduced exactly: true labels in the reference with a table-only stage 3 gives 1 hard failure (E3, "a text value of the reference answer" in 6+ places). Emptying the reference rows (u11's workaround) clears it but makes the reference score 0.

**Fix (tested, 0 hard failures, reference 1.00):** make the class list interface. Either (a) add one top-level field whose `from` is `public:mechanisms` (I used a `role: recorded` field), or (b) avoid a table and use one top-level `choice` field per case (alternative 1 below). Same fix for any other list the reference repeats (papers, tiers): each needs a top-level field naming it.

## 2. The alternatives

| | (1) `choice` per case, custom evaluate, graded only where T2/T3 evidence | (2) `text` claims, role `reviewed`, judged result | (3) structured row: class + tier + paper id, consistency scored |
|---|---|---|---|
| Built as | 60 `choice` fields `mech_<case>` (not required, "leave blank if unsure"); evaluate scores only the 37 cases with evidence | `claims` text + `method: judged` result + `rubrics/stage3.json` (3 questions, 2 people) | table columns case, mechanism, tier, paper (each `choice` from a public list) + anchor fields; evaluate: class right AND paper covers case AND paper reports that class AND tier matches |
| `check` passes? | Yes: 40 passed, 0 hard failures, 3 flags | Yes: 39 passed, 0 hard failures | Yes after anchors: 39 passed, 0 hard failures. Without anchors: E3 |
| Reference scores | 1.00 | none (judged result stays `pending`; this version cannot load judgments) | 1.00 on both class accuracy and "supported" |
| Floor (random answers) | Available: random 0.20 (95th percentile 0.42), so BroadBox can test that the reference beats chance | Not available | Not available (tables have no random-answer generator) |
| What it rewards | Naming the right class, per case | Whatever people judge: a named assay that really bears on the mechanism, naming a rival | Right class plus a real, covering citation |
| Known problems | 60 fields is long for the agent; check logged C1 (its own example-score bookkeeping, 0.0 vs None; not a failure) | Nothing scored by code; judging not built; pending forever in this version | Table limits as above; the paper list leaks (see gaming) |

## 3. How each can be gamed (simulated, 2000 runs over the 37 graded cases)

| Strategy | class accuracy | strict "supported" | loose consistency |
|---|---|---|---|
| random class, random paper | 0.20 | 0.01 | 0.04 |
| always the commonest class (27% of cases), random paper | 0.27 | 0.01 | 0.02 |
| random class + a paper matched to the gene and the class (needs only the paper-to-gene table) | 0.20 | 0.20 | **1.00** |
| commonest class + gene-matched paper | 0.27 | 0.27 | **1.00** |

- (1): guessing gives 0.2 to 0.27. Not gameable beyond base rates; the unexplained option is a safe 16% (6 of 37) for a coward. It does not require evidence, only the right label, so a right guess from conservation or gene-name priors scores the same as a grounded one. Agent cannot see which cases are graded; blanks count as wrong.
- (2): a fluent claim naming a plausible paper id can mislead two tired judges; it is as strong as the rubric. Cheap for a model to produce, so judges need the paper list to check.
- (3) loose "consistency only" (cited paper supports the class for that gene, truth not used) is trivially 1.00: pick any class, cite the paper that reports it. So consistency alone rewards nothing. Strict version (paper must cover the case) equals accuracy once the agent knows which paper covers which case, so it adds no information about the class; its value is only that guesses without literature knowledge score near 0 and that decoy papers catch fabricated citations. Also leaks: a paper id that exists for a case reveals the case has evidence and often its class; the list needs decoys (papers on the same gene reporting other classes) and opaque ids.

## 4. Fit with "agents must explain, with evidence"

(1) scores the answer, not the explanation. (2) scores the explanation but only by people, later. (3) scores the link between answer and evidence by code, but is easy to inflate unless the paper list is opaque and padded with decoys, and it shows what the agent claims to rely on, not that it understood the mechanism.

## 5. Recommendation

Use (1) as the scored part and (2) for the explanation, and collect (3)'s citation as an unscored record:

1. Stage 3 scored result: per-case `choice` fields graded on T2/T3 cases only (alternative 1). It passes `check`, the reference is 1.00, and a random floor exists, so the box can show the reference beats chance and that conservation baselines score near 0.2 to 0.3.
2. Add one `text` claims field per tier, role `reviewed`, with a judged result and the rubric above (names an assay, assay really tests that mechanism, says what would separate rivals). Report it as "pending, judged by people", never combined with the numbers (matches AGENTS.md rule 6).
3. Collect paper id and tier per row as a `role: recorded` table, plus top-level anchor fields for the lists. Do not headline it; study it later (do cited papers cover the cases?). Promote it to a scored result only after the paper list has decoys and Amit's mapping is checked.

Open: whether the 60-field form is acceptable to the BroadBox team (a per-tier `values` field only holds numbers; a `choice`-valued table with a random generator needs `uninformed` in `public.py`, "not available in this version" per check). Ask BroadBox for either a categorical table type or an E3 fix that reads `from` inside table columns; either removes the workaround.

Files: `starter/sandboxes/ffff-stage3-test/{sandbox.json,sandbox.py,private/papers.json,rubrics/stage3.json}`, `starter/sandboxes/ffff-stage3-test-perfield/`, reports in each `.broadbox/check-report.txt`.
