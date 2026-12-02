# Q1 (Track 2, Queen 1) — index of this unit's files, and one note on where they live

**Question answered:** settle **by trying** what can actually run on this machine for the
evolutionary / sequence-and-structure track — a protein language model, a precomputed score table,
real alignments, or coevolution at panel scale — and write the honest verdict, including the honest
"proxy, because the model will not run here" if that is the answer.

**The answer in one line.** It is **not** a proxy verdict: ESM-2 runs here at every length in the
panel, and the whole 47-gene panel costs **76.7 seconds** and **1,107 MiB** of peak memory. What is
unavailable is most of the *published precomputed tables* — three of five are behind a login wall or
too large for this disk.

## Two corrections made before this unit closed, both from reading the folder rather than the probe

1. **The `Q1-` prefix in this folder was already taken.** Track 1's own Queen 1 wrote `Q1-SPEC.md`,
   `Q1-rama_rule.md`, `Q1-inputs.md`, `Q1-diagnostics.json` and others here, about a Ramachandran
   backbone-geometry rule. None of my filenames collide with theirs, but a reader scanning for `Q1-`
   will find two different queens. Mine are the six listed below; everything else beginning `Q1-` is
   Track 1's.
2. **Four of this probe's eight Compara mismatches were not its discovery, and one was misdiagnosed.**
   Queen 2 of this track found FOXA2, STEAP3 and KRAS first, and established that SNRPD1's apparent
   one-residue mismatch is the symbol endpoint returning **SNRPD2, a paralogous gene**, not an
   isoform. Their alignment layer is built and authenticated (47 of 47, 0 failures). An earlier draft
   of `Q1-RUNTIME-VERDICT.md` called those four new; it was corrected, and Module 1 of
   `Q1-SPEC-worker.md` now says *do not rebuild what Q2 built* and carries the one correction this
   probe does contribute: **query Compara by Ensembl gene id, not by gene symbol.**

## A note on the directory, because two instructions disagreed

My brief names my directory as `aiscientist/track1-firstprinciples/` with every file prefixed `Q1-`,
while the deliverable paths it specifies are `track2-evolutionary/runtime/probe.py`,
`track2-evolutionary/runtime/runnable.json` and `track2-evolutionary/RUNTIME-VERDICT.md`. The content
is Track 2's work (the king's plan for this unit is `aiscientist/track2-evolutionary/KING-PLAN.md`
§2). I satisfied both rather than choosing: the runnable code lives at the specified Track 2 paths,
and every Q1 artefact is also present here under the `Q1-` prefix. The code is **not** duplicated —
duplicated code drifts — so this file points at it.

## Files

| file | what it is |
|---|---|
| `Q1-RUNTIME-VERDICT.md` | **the deliverable.** Byte-identical copy of `aiscientist/track2-evolutionary/RUNTIME-VERDICT.md` |
| `Q1-runnable.json` | **machine-readable verdict**, 16 candidates, each with verdict ∈ {runs, runs-with-windowing, precomputed-only, unavailable}, wall time, peak RAM, bytes, licence, blocking reason. Byte-identical copy of `aiscientist/track2-evolutionary/runtime/runnable.json` |
| `Q1-panel-runtime.csv` | **curated data**, 47 rows × 26 columns: per gene, our reference and its length, Compara orthologue counts and alignment authentication, Pfam domain coverage, measured ESM-2 150M cost, and the two coevolution feasibility verdicts |
| `Q1-panel-runtime-SOURCES.md` | where every column of that CSV came from, with read methods, and what the data cannot support |
| `Q1-SPEC-worker.md` | **the spec a worker implements from**: three modules, exact inputs, outputs, rules, constants, expected results and failure modes |
| `Q1-build-panel-table.py` | builds `Q1-panel-runtime.csv` from the probe records |
| `Q1-INDEX.md` | this file |

## Files that live at the Track 2 paths the brief specified

| file | what it is |
|---|---|
| `aiscientist/track2-evolutionary/runtime/probe.py` | **the probe.** 11 candidates, each run in its own child process, memory-capped and timed, with the resource guard read before and after, one JSON record per candidate |
| `aiscientist/track2-evolutionary/runtime/build_runnable.py` | assembles `runnable.json` from the records, so no number in the verdict was typed by hand |
| `aiscientist/track2-evolutionary/runtime/runnable.json` | the machine-readable verdict |
| `aiscientist/track2-evolutionary/RUNTIME-VERDICT.md` | the one-page verdict |
| `C:\Temp\ffff-track2\probe-records\*.json` | the raw records: 11 candidates with every per-step wall time, peak working set, HTTP status and error string |
| `C:\Temp\ffff-track2\msa\compara_panel_*.json` | 47 cached Compara payloads, 21.0 MB, so Module 1 need not refetch |

## How to reproduce

```
cd aiscientist/track2-evolutionary/runtime
python probe.py --list                                      # the 11 candidates
python probe.py --candidate esm2-150m --cap-gb 8             # one candidate
python probe.py --all --cap-gb 8 --timeout-s 2400            # all of them, sequentially
python build_runnable.py                                     # -> runnable.json and Q1-runnable.json
cd ../../track1-firstprinciples
python Q1-build-panel-table.py                               # -> Q1-panel-runtime.csv
```

`--all` is roughly 20 minutes of wall time on an idle box and peaks above 10 GiB on the
`coevolution` candidate, which is **meant** to be killed by the cap — that kill is the measurement.
Check the resource guard first and do not run it at HALT.

## The restriction this unit exists to put in writing

ESM-2 runs. We are nonetheless **not** adding its log-likelihood ratio as a feature to a fitted rule,
because that experiment has been run in this project and lost (`DECISIONS.md` D-053, read FULL). The
single admitted use of a protein language model here is as an **independent second witness on the
abstention decision only**, reduced to one bit per position before it touches anything, with every
constant fixed and swept rather than fitted. `Q1-SPEC-worker.md` Module 3 is that use, written out.
