# u23: splitting task 1's score into missense and stop-gain (2026-12-01)

One focused change to `starter/sandboxes/ffff-proto2`, carrying out decision **D-023**. Backup of the sandbox
as it stood before the change: `_backup/ffff-proto2-pre-u23/` (28 files; taken before anything was edited, and
moved out of `starter/sandboxes/` afterwards so it cannot be mistaken for a submittable sandbox).
`starter/src` and `starter/tests` were not touched; `ffff-proto` was not touched.

Abbreviations, spelled out here because this file is read on its own. **LFC** = log2 fold change: the base-2
logarithm of how much rarer a guide RNA became during the screen, so LFC -1 means half as common and negative
means the cells carrying that edit were lost. **MCC** = Matthews correlation coefficient: the ordinary
correlation coefficient computed between two columns of zeros and ones, here the labels an answer gives and
the true labels. It runs from -1 to +1. **Missense** change = one amino acid is swapped for another and the
protein stays whole. **Stop-gain** change (`alt_aa == "*"`) = the amino acid's codon becomes a stop codon, so
the ribosome stops there and the whole rest of the protein is never made.

## 1. Why, down to the mechanism

A stop-gain deletes everything downstream of the edit. Whether that kills a cell is therefore almost entirely
a question about the protein - is this cell's survival dependent on it at all - and almost not a question
about chemistry. A missense change leaves the protein whole and the damage, if any, comes from the new side
chain: a flipped charge turning a salt bridge's attraction into a repulsion, a bigger side chain with nowhere
to go in a packed core, a greasy patch on a surface that faces water (D-014).

So the two classes answer different questions, and pooling them lets an answer earn its score on the easier
one. D-304/D-023 measured exactly that across 135 gene x cell-line pairs: the physics baseline's per-pair MCC
tracks the stop-gain share of the FATAL set (Spearman rho +0.567, t 7.93) and not the quality of the
structural information behind it (rho -0.041); removing stop-gains collapses that dependence to -0.067. The
stop-gain share of ALL changes is uncorrelated (+0.035) - it is specifically "genes whose truncations really
are lethal", which is "essential genes", which is gene reputation. That is the D-013 failure, which we removed
at the gene level, coming back at the label level.

**Generalisable principle, worth carrying to any mixed-population score:** when a scored set contains two
kinds of case whose difficulty differs by a lot, the pooled score is mostly a detector for which kind is
present. The test for it is the one used here - correlate the per-stratum score against the share of the easy
kind, then recompute with the easy kind removed and see whether the correlation collapses. The same arithmetic
is why a diagnostic test's reported accuracy on a mixed cohort tells you the prevalence as much as the test.

## 2. What changed, file by file

**`sandbox.py`, `evaluate`.** The pooled per-protein `mcc_<gene>` is gone. Per target protein it now returns
`mcc_missense_<gene>`, `precision_missense_<gene>`, `recall_missense_<gene>` and `mcc_stopgain_<gene>`; the
headline is `mean_missense_mcc` over the three proteins, with `mean_stopgain_mcc` beside it as a control. The
three `spearman_<gene>` results are unchanged and still cover every held-out change of the protein, stop-gains
included, because a rank correlation is not a class-balanced score and the stop-gains are part of the range it
has to order.

**Undefined is now reported as undefined (D-021).** `_mcc` returns `None` where its denominator is zero, and
`_class_mcc` turns that into `not_comparable(...)` with the reason. A constant answer - every label the same -
can no longer collect a 0.0 that reads as "no skill" when the honest reading is "this answer cannot be
correlated with anything". The old code returned 0.0 there, which was the convention but was the wrong
convention for this box.

**A class too thin to score says so.** `MIN_CASES = 6` and `MIN_PER_LABEL = 2`: a class carries a coefficient
only if the protein holds out at least 6 changes of that kind, of which at least 2 are truly fatal and at
least 2 truly not. Otherwise `not_comparable(...)` names the counts. Measured composition of the 96 held-out
changes:

| protein | missense | of those fatal | stop-gain | of those fatal | stop-gain MCC reportable? |
|---|---|---|---|---|---|
| HNRNPU | 28 | 5 | 4 | 3 | no: 4 changes, fewer than 6 |
| KPNB1 | 26 | 8 | 4 | 3 | no: 4 changes, fewer than 6 |
| SF3B1 | 28 | 8 | 6 | 4 | yes: 6 changes, 4 to 2 |

So the stop-gain control is honestly reportable on SF3B1 only, and `mean_stopgain_mcc` is the mean over the
proteins that qualify with `n` saying how many did (1 of 3 here). This is a real limit of the hold-out as
drawn: the proportional stratification that kept each protein's stop-gain ratio (good for realism) left too
few stop-gains per protein to score them. A future draw that wants a usable stop-gain control must
over-sample that class on purpose and say so.

**`sandbox.json`.** The `results` block was regenerated so the declared names, directions, ranges, `over`,
`reads` and meanings match exactly what `evaluate` returns: 17 results, `mean_missense_mcc` with
`role: primary` and `mean_stopgain_mcc` with `role: supporting`. Nothing outside `results` changed (verified
by diffing the two files with `results` removed). One hard failure came from this and was cleared in one
minute: `role` accepts only `primary`, `supporting`, `completion`, `reasoning` - `secondary` is not a value.
`ties_within` is 0.3 on both stop-gain results, which is an honest statement that a coefficient on six cases
cannot separate two strategies.

**`instructions.md` and `SPECIFICATION.md`** each say in plain words that the headline counts missense only,
that stop-gains stay in the replay table and in the held-out lists, that the agent should still label them and
may still measure them, and that they are scored separately as the control that the assay can tell a destroyed
protein from a working one.

## 3. The strategies re-run, and the result

`uv run broadbox check` from the sandbox folder: **78 tests, 44 passed, 0 hard failures, 2 flags, 16 skipped,
0 errors, 16 not run in this version. "Ready for review."** Same standing as before the change. The two flags
are the same two as before: B10 (request-format size, answered in `check_notes` by the assistant) and D5 (a
scientific advisory, deliberately left for Amit to answer in his own words).

Scores, from `.broadbox/check-report.json`, one run of each scripted strategy. `n/c` = not comparable, with a
reason attached in the report.

| strategy | experiments | **mean missense MCC** | mean stop-gain MCC | missense HNRNPU | missense KPNB1 | missense SF3B1 | mean Spearman |
|---|---|---|---|---|---|---|---|
| the true answer (ceiling) | - | **+1.000** | +1.000 | +1.00 | +1.00 | +1.00 | +1.000 |
| `neighbour_scan` (reference) | **60** | **+0.107** | n/c | **+0.609** | -0.167 | -0.122 | +0.326 |
| `stop_gain` (shortcut) | 0 | **n/c** | n/c | n/c | n/c | n/c | +0.300 |
| `uninformed` (coin flip) | 0 | **+0.117** | +0.250 | +0.121 | +0.116 | +0.113 | -0.178 |
| `all_ones` | 0 | **n/c** | n/c | n/c | n/c | n/c | 0.000 |
| `all_zeros` | 0 | **n/c** | n/c | n/c | n/c | n/c | 0.000 |
| BroadBox's 100 uninformed draws | 0 | median -0.002, SD 0.119, 95th pct +0.184, best +0.253 | | | | | |

**Does the reference strategy beat the zero-experiment stop-gain strategy on missense? It is not beaten; it is
removed from the comparison, and that is the honest statement.** `stop_gain` labels every stop codon fatal and
every amino-acid swap not fatal, so on missense changes alone it is a constant answer: its coefficient has no
denominator and the box now reports `not_comparable` instead of a number. The free shortcut that tied the
reference on the pooled headline (0.351 against 0.316 in u20) has no missense score at all. The split did what
D-023 asked of it.

**What the split does NOT deliver, and it must not be tuned away.** On the new headline the reference strategy
scores +0.107 with 60 experiments while a single coin flip scored +0.117, a difference of 0.010, well inside
the 0.05 `ties_within` the box declares for that result. BroadBox's own 100 uninformed draws put the 95th
percentile at +0.184, so +0.107 is **below** the bar for "better than guessing" and the check report says so.
The reference earns a real score on exactly one of three proteins: HNRNPU +0.609 against the coin flip's
+0.121, and it is negative on KPNB1 (-0.167) and SF3B1 (-0.122). That matches what u20 measured offline: LFC
correlation between neighbouring changes along the sequence is 0.56 in HNRNPU, 0.20 in KPNB1 and 0.19 in
SF3B1, so the reference's one method only has something to average where neighbours agree.

Two honest readings, and this run cannot separate them. (a) There is little learnable within-protein missense
signal at this depth: mean 1.2 guides per change, a single guide's spread (SD 0.43) is half the distance from
zero to the fatal cut, so a neighbour is a weak witness (D-021's label-noise ceiling). (b) `neighbour_scan` is
one weak method and a better one exists - the chemistry-aware baseline of D-014, which is still unbuilt
(u21). The reference's +0.107 does sit close to the standing missense bar of **+0.091** from D-023, but those
numbers are not interchangeable: +0.091 is a mean over 135 gene x cell-line pairs with a physics predictor,
+0.107 is three proteins with a neighbour-averaging predictor, and a 96-case hold-out moves by about 0.05 per
flipped label.

**What the constant floors now show, which is the point of D-021.** `all_ones` has recall 1.000 on every
protein's missense changes and a precision of 0.18 to 0.31, and its MCC is `not_comparable`, not 0.000.
`all_zeros` has recall 0.000 and a `not_comparable` precision ("no missense change was called fatal, so there
is no set of calls whose share could be taken"). The gaming floor is visible in the check report as an absence
of a number rather than as a zero that could be mistaken for a score.

## 4. Pack and the leak check

`uv run broadbox pack`, after check reported 0 hard failures:

| archive | files | bytes | sha256 |
|---|---|---|---|
| `ffff-proto2.public.tar.gz` | 12 | 17,111 | `2fc4294b7c86424de2368fd75c21ef9837887e7462e7ba66a2aa73d67cbd20a1` |
| `ffff-proto2.private.tar.gz` | 7 | 27,851 | `76886bc944aec304a9400d54b79496418b015267f831d67b7dfb36433b011576` |

Both digests were recomputed from the files on disk with `Get-FileHash -Algorithm SHA256` and agree with what
`pack` printed, so the digests are of the archive files themselves.

**Leak check on the PUBLIC archive.** It was extracted to a fresh empty folder
(`<scratchpad>/u23-leak/pub`) and read by `<scratchpad>/u23_leakcheck.py`, kept outside the data folder and
run as `uv run python -P <script> <data dir> <private dir>` so that nothing on the data path can be imported
(the house rule: `-P`, not `-I`, because `-I` also removes the user site-packages this box needs). Five tests:

1. **No private truth value.** Each of the 96 held-out changes' true LFC was searched for in every public
   file, as its full repr and rounded to four decimals, with and without its sign, as a whole number token:
   **0 hits**.
2. **No per-case truth label.** Every public JSON file was walked for any number keyed by a held-out case id.
   Only `examples/submission.json` has them, which is what an example answer is for; it is checked next.
3. **The example answer is not the true answer.** `examples/submission.json` calls **all 96** changes fatal,
   of which **31 really are**, so it agrees with the truth on 32.3% and is BroadBox's own all-ones
   placeholder; under the new scoring its headline is `not_comparable`, so it cannot even be read as a score.
   Its 96 predicted LFC values match the true value exactly in **0** cases. Its label table is not the
   reference answer's.
4. **No private file inside the public archive.** The 12 public members are `sandbox.json`, `sandbox.py`,
   `instructions.md`, `SPECIFICATION.md`, `public.json`, `strategies/plays.py`, `examples/request.json`,
   `examples/report.json`, `examples/submission.json` and the three `examples/refused/*.json`. No `private/`
   entry of any kind. The private file NAMES appear in `sandbox.json` and `sandbox.py` as `private:`
   configuration references, which is how the box declares where its truths live and carries no value.
5. **No run of eight 0/1 numbers in a public file matching the reference answer's label sequence:** 0. This is
   my own re-run of what BroadBox's test E3 does; E3 is the authority and it passed.

Verdict: no leak found by these five tests. What they would miss, stated because a negative result is the
easiest kind to get by accident: a rounded, rescaled or re-encoded copy of a truth (E3 says the same of
itself), a truth reconstructable by reasoning over two allowed experiments (BroadBox lists that as not
tested), and the structural leaks of D-105 - the ORDER, LENGTH and GROUPING of a public list derived from
hidden data. On that last point this box is better placed than ffff-proto was, because the held-out lists are
per protein and sorted along the sequence rather than by `alt_aa`, so the stop-gains are not a contiguous
block at the head; but a list whose membership was drawn from the hidden table still carries some structure
and no automated test of ours looks for it.

## 5. What a reader should take from this unit

- The headline bar for ffff-proto2 is now `mean_missense_mcc`, and the number to beat in this box is the
  reference's **+0.107** with the understanding that it is inside noise of a coin flip and below BroadBox's
  95th-percentile guessing bar of +0.184.
- The free stop-gain shortcut is gone from the headline by construction, not by tuning. Nothing was changed to
  make a number look better; the two numbers that got worse (the reference falling below the guessing bar, the
  stop-gain control becoming unreportable on two of three proteins) are reported as they came out.
- The next unit that could change the answer is the chemistry-aware predictor of D-014 (queued as u21), not a
  bigger budget: u20 measured that letting the reference buy every measurable change of a protein, far past
  the budget, raises it by about 0.03.
