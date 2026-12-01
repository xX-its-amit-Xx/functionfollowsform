# Running the box, and throwing your own agent at it

A fresh clone of this repository deliberately does **not** contain `private/`: the hold-out lists,
the replay table and the reference answer. Those are the answers. `.gitignore` excludes them so they
cannot leak through git. **You regenerate them yourself from the public source** in about five
minutes, which is why nothing is lost by excluding them.

Everything here derives from one public, CC BY 4.0 dataset. Hiding the answers is about keeping them
away from the **agent**, not from you.

## 1. Get BroadBox itself

```bash
git clone https://github.com/kev489/broadbox-starter starter
```
`starter/` is gitignored here: it is not ours to version.

## 2. Get the data

Download `4_HannaClinVarGenes2021.zip` from the Zenodo record
<https://zenodo.org/records/24689108> (CC BY 4.0) into its own empty folder, then:

```bash
mkdir -p ~/ffff-data/zenodo ~/ffff-data/curated      # keep downloads in their own folder
# put the .zip in ~/ffff-data/zenodo/
python -P data/curate_zenodo.py ~/ffff-data/zenodo/4_HannaClinVarGenes2021.zip ~/ffff-data/curated
```
That writes `~/ffff-data/curated/guide_lfc.csv`, 230,156 rows, one per guide per screen.

## 3. Build the box

```bash
cp -r sandboxes/ffff-proto2 starter/sandboxes/
cd starter
uv run --with pandas python -P ../research/u20_build2.py ~/ffff-data/curated/guide_lfc.csv
```
That writes `starter/sandboxes/ffff-proto2/private/`: the replay table, the per-protein hold-out
case lists and the reference answer. The build is deterministic, so you get the same hold-out set
we did.

## 4. Check it, then run an agent at it

```bash
cd starter/sandboxes/ffff-proto2
uv run broadbox check          # expect: 0 hard failures, "Ready for review"
uv run broadbox serve          # prints the five steps, the address, and your agent's first message
```

`serve` prints ready-to-paste settings for Claude Code, Codex CLI and OpenCode, and names the file
holding the agent's opening message. Give that whole file to your agent as its only prompt. Keep
`serve` running until the agent submits; it then scores the run and prints a summary.

Two things to know before you trust a score:
- **An agent you start yourself can read every file on your computer**, `private/` included, so your
  own trial is a rough look and never an official score. BroadBox's own runs do not expose files.
- `serve` writes the run's reasoning record (the notebook and every experiment with its stated
  rationale, in one timeline) to `starter/sandboxes/ffff-proto2/runs/<run id>/reasoning.md`. That
  file is the most informative output, more than the score: our first agent's notebook is what
  revealed that it was scoring on gene reputation rather than on anything it had measured.

## What a good score looks like

Scored per protein, missense changes separately from stop-gain changes, with mean missense Matthews
correlation coefficient (MCC) as the headline. Measured bars, one run each:

| what | missense MCC |
|---|---|
| our reference strategy, 60 experiments | +0.107 |
| coin flip | +0.117 |
| BroadBox's 100 random draws | median −0.002, 95th percentile +0.184 |
| the zero-experiment stop-gain rule | undefined: it is constant on missense, so it cannot score |
| per protein, best case (HNRNPU) | +0.609 |

**Nothing we have written yet beats guessing on the mean.** If your agent clears +0.184 on missense,
that is the first real signal anyone has got out of this box, and we would like to see the notebook.
Read `DECISIONS.md` D-026 before interpreting a score, and D-021 before trusting one: 84% of
held-out labels rest on a single guide, so label noise, not the features, is the ceiling.

## Adding a ground truth instead

See `CONTRIBUTING.md`. One file per record, validated, append-only, so several people can add
records at once without merge conflicts.
