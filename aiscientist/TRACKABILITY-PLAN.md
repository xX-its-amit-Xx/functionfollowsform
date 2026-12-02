# Making a BroadBox run universally trackable

*Written 2 December 2026, on Amit's instruction: every agent should keep a lab notebook automatically
and animate its findings to a dashboard or runnable HTML, and it should work on API models,
subscription models and local models alike.*

The useful thing about this request is that **most of it already exists in BroadBox and we have been
using it without noticing it was the feature.** What follows separates what is already true from what
has to be built, because a plan that re-proposes working machinery wastes the effort it was meant to
save.

---

## 1. What already works, measured on 32 real runs

**The notebook is not optional and the box enforces it.** From the agent-visible prompt: *"The first
experiment is refused until your notebook has an entry. An experiment without a rationale is refused.
`submit` is refused until your notebook has an entry written after your last charged experiment. Each
of these refusals is free."* So an agent cannot buy anything without first writing down why, and cannot
hand in without writing what it concluded. **Every one of the 32 overnight runs produced a notebook**,
including the five that bought nothing.

**Every purchase is already structured, machine-readable, and carries its reason.** `experiments.jsonl`
holds one JSON object per experiment with `experiment`, `at`, `request`, `rationale`, `cost` and
`report`. That is a complete, timestamped trace of what was asked, why, what it cost and what came
back. 1,208 of them across the set.

**It is already model-agnostic in practice, not in theory.** The 32 runs span Claude Code, Codex,
OpenCode and Antigravity CLI, driving Anthropic, OpenAI, Google, DeepSeek, Zhipu and open-weight models.
The format is identical across all four harnesses because the box writes it, not the agent. That is the
property the request is really asking for, and it is already held.

**And the animation path exists.** `harness/figure_search_tree_animation.py` reads those same
`experiments.jsonl` files and renders the search space with the agents' paths through it, as an
animated GIF plus a still. `harness/overnight_inventory.py` produces the per-run roll-up.

So the honest status is: **tracking is solved, aggregation is half solved, and presentation is manual.**

---

## 2. What is actually missing

| gap | what it costs today |
|---|---|
| **The notebook is prose, not structured** | A claim, its evidence and its confidence are one free-text blob. Nothing can be charted from it without a model re-reading it. |
| **Aggregation is per-run, by hand** | Every figure this session came from a script I invoked. Nothing watches a results directory. |
| **Scores live elsewhere** | The organizers' bundle contains no scores; its README puts them in a Google Doc. So the one number a dashboard most wants is the one not in the trace. |
| **No per-run HTML artifact** | A run produces JSONL and Markdown. A reader wants a page. |

---

## 3. The plan, in the order the pieces depend on each other

### Step 1 — give the notebook optional structure, without taking the prose away
Add a `claims` block the agent *may* write alongside its free text:
```json
{"claim": "...", "evidence_ids": ["exp-7", "exp-12"], "confidence": "medium",
 "would_refute": "an abundance assay reading near wild-type"}
```
Keep the prose entry mandatory and the structure optional, because a required schema is a tax on the
agents that reason well in sentences, and the box's own stage-3 rubric already grades whether a claim
names what would refute it. Scoring the structured block is a later question; emitting it is the point.

### Step 2 — one reader, many writers
`harness/run_report.py <results dir>` producing a single self-contained `report.html` per run: the
purchase timeline, the budget curve, the search-space figure, the notebook rendered, and the final
submission. **Self-contained** matters - inline the CSS, inline the figures as data URIs - so the file
can be emailed, opened offline, or dropped in a Drive folder without breaking. This is the piece that
turns a trace into something a person reads.

### Step 3 — a watcher, not a command
A small loop over `results/*/` that regenerates any `report.html` older than its run's
`experiments.jsonl`, then rebuilds one index page across all runs. The existing dashboard already
deploys from a directory; this adds the per-run pages under it.

### Step 4 — close the score gap at the source
A run's own `evaluate()` output should be written into its results directory when the box is served
locally, so the dashboard never depends on a number living in a document elsewhere. Where the
organizers hold the scores, the index page should show the field as **absent** rather than blank - the
distinction between "zero" and "not reported" is exactly the kind this project keeps getting wrong.

---

## 4. Running on API, subscription and local models

This falls out of the two-layer isolation already written into the box's instructions, and needs no
new abstraction:

- **The box does not know what model is driving.** It speaks MCP to whatever connects. Swapping Claude
  Code for a local llama.cpp server behind an OpenAI-compatible endpoint changes nothing the box sees.
- **One gateway, every provider.** The same middleware that strips server-side web-tool definitions is
  the natural place to hold the provider choice - API key, subscription session, or
  `http://localhost:8080/v1`. Point `BROADBOX_URL` at the box and the gateway at the model.
- **The trace is written by the box, not the agent**, so a weaker local model produces the same
  `experiments.jsonl` shape as a frontier one. That is what makes cross-model comparison honest, and it
  is why the 32-run comparison in this project was possible at all.

**One caveat that belongs in the plan rather than in a footnote.** A local model with no web access is
the configuration in which this box's scores mean the most - and it is also the configuration our own
measurements say is hardest, because 12 of 13 `no_web` runs spent their entire budget while most `web`
runs did not need to. Trackability will make that contrast visible per run, which is the point.

---

## 5. What I would not build

**A scoring dashboard that ranks agents.** This box's own metric has a chance band of ±0.38 over its 30
scored changes (D-096). A leaderboard built on it would present noise as a ranking, and would do it
with the authority of a chart. Show the trace, the coverage and the spread; let the number be one
column among several, with its interval beside it.
