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

**One practical warning from a clean-room run of these very steps.** `curl` can exit 0 while writing a
**zero-byte file** if the disk is full. Four of six testers hit that. Check the byte count of anything
you download before using it, not the exit code.


## 3. Build the box

```bash
cp -r sandboxes/ffff-proto5 starter/sandboxes/
cd starter
uv run --with pandas python -P ../research/u34_build5.py ~/ffff-data/curated/guide_lfc.csv
```
That writes `starter/sandboxes/ffff-proto5/private/`: the replay table, the per-protein hold-out
case lists and the reference answer. The build is deterministic, so you get the same hold-out set
we did.

## 3b. If you want ffff-proto4 instead, the box that was submitted

`ffff-proto4` has **no build script of its own**, and nothing else in this repository will tell you
that. It reuses `ffff-proto3`'s `private/` folder byte for byte, because the two boxes differ only in
their public stage-3 definition. So build proto3 and copy the folder:

```bash
cp -r sandboxes/ffff-proto3 sandboxes/ffff-proto4 starter/sandboxes/
cd starter
uv run --with pandas python -P ../research/u31_build3.py ~/ffff-data/curated/guide_lfc.csv
cp -r sandboxes/ffff-proto3/private sandboxes/ffff-proto4/private
cd sandboxes/ffff-proto4 && uv run broadbox check
```

Expect `78 tests, 42 passed, 0 hard failures, 0 errors, 6 flags`. If you skip the copy you get three
hard failures naming `private/HNRNPU_cases.json`, `private/MED12_cases.json` and
`private/NFE2L2_cases.json` as absent. That is the missing folder, not a broken box.

Do **not** try to build proto4 with proto2's script: proto2 targets HNRNPU, KPNB1 and SF3B1 while
proto4 targets HNRNPU, MED12 and NFE2L2, so it writes two wrong gene files and the box will not load.

## 4. Check it, then run an agent at it

```bash
cd starter/sandboxes/ffff-proto5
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
  rationale, in one timeline) to `starter/sandboxes/ffff-proto5/runs/<run id>/reasoning.md`. That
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

**Always read a score against the measured ceiling, never on its own.** The ceiling was measured by
using one guide's fatal/not call to predict a different guide's call on the same change: a perfect
measurement of the same biology, so no predictor can beat it. Two independent implementations put it
at **MCC +0.441** and **+0.462**, so take **+0.45**.

That makes the numbers above mean something quite different from how they look:

| | raw missense MCC | share of the ceiling |
|---|---|---|
| our reference strategy, 60 experiments | +0.107 | 24% |
| physics baseline (chemistry and burial) | +0.091 | 20% |
| a perfect predictor | +0.45 | 100% |

So **the features are genuinely weak and there is roughly five-fold headroom.** A low score here says
something about the agent, not only about the data. An agent reaching +0.30 would be at 68% of
achievable, which nobody would guess from +0.30 looking small.

**Nothing we have written yet beats guessing on the mean**, so if your agent clears +0.184 on missense
(the 95th percentile of random draws) that is the first real signal anyone has got out of this box,
and we would like to see the notebook.

Two things to read before trusting a score, both measured:
- `DECISIONS.md` **D-030**: label reliability varies enormously **by gene**, from +0.009 (YAP1) and
  negative (BAK1, NRAS) up to +0.946 (CUL3). A pooled "share of ceiling" misleads per gene in both
  directions, and a gene with near-zero reliability is unscorable for task 2 however many changes it
  contributes.
- `DECISIONS.md` **D-026**: task 1 is scored on missense **separately** from stop-gain changes. A
  pooled score rewards recognising which proteins are essential, which no experiment in the box can
  inform. An earlier version of this box was beaten by a model that ran zero experiments.

An earlier version of this file said label noise was the ceiling and that a low score did not mean a
bad agent. That was wrong, and the measurement above is the correction.

## Adding a ground truth instead

See `CONTRIBUTING.md`. One file per record, validated, append-only, so several people can add
records at once without merge conflicts.
