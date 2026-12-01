# What drives the baseline's per-pair score?

Asked because ffff-cases noticed that my baseline's score does **not** track the quality of the
structural features it is built on: PEX6 at 56% confidently modelled scores +0.502, while CUL3 at
88% scores +0.343. If better features do not give better scores, something else is giving the
scores - and a bar that measures something other than physics is not a bar for physics.

Spearman rank correlation across the **135** scorable gene x cell-line pairs. Rank
correlation because none of these relationships should be linear. **These are associations, not
causes**: the pairs come from 47 genes, so the same gene recurs in up to six cell lines and the
pairs are not independent.

| candidate driver | vs physics MCC | vs annotation MCC |
|---|---|---|
| `stop_gain_frac_of_fatal` | rho = +0.567 (t = 7.928, n = 135) | rho = +0.734 (t = 12.468, n = 135) |
| `stop_gain_frac_of_all` | rho = +0.035 (t = 0.409, n = 135) | rho = +0.285 (t = 3.428, n = 135) |
| `fatal_rate` | rho = +0.376 (t = 4.673, n = 135) | rho = +0.125 (t = 1.448, n = 135) |
| `n_changes` | rho = -0.041 (t = -0.472, n = 135) | rho = +0.140 (t = 1.633, n = 135) |
| `frac_confident_structure` | rho = -0.041 (t = -0.478, n = 135) | rho = -0.161 (t = -1.883, n = 135) |
| `frac_single_guide` | rho = -0.047 (t = -0.539, n = 135) | rho = -0.195 (t = -2.29, n = 135) |

## The answer, and it is not flattering to the headline number

**The dominant driver is the stop-gain fraction of the fatal set** - rho = +0.567 against the
physics score and **+0.734** against the annotation score. Meanwhile **structural quality
contributes nothing at all**: rho = -0.041, t = -0.48. The property the baseline is supposed to
be testing does not move its score; the composition of the labels does.

The mechanism is visible in a second pair of numbers. The stop-gain fraction of **all** changes
is uncorrelated (rho = +0.035), while the stop-gain fraction of the **fatal** changes is strongly
correlated (+0.567). So it is not "genes with more truncations score better". It is **genes
whose truncations are actually lethal** - which is to say, genes that are genuinely essential in
that cell line. **That is gene essentiality leaking back into the score**, the precise failure
D-013 was written to remove. Both predictors award stop-gains a large fixed bonus, so a pair
whose fatal set is mostly truncations scores well without any chemistry being right.

### Removing stop-gains removes the confound

Scored on missense changes only (123 pairs, mean MCC **+0.0906**):

| candidate driver | vs missense physics MCC |
|---|---|
| `stop_gain_frac_of_fatal` | rho = -0.067 (t = -0.736, n = 123) |
| `missense_fatal_rate` | rho = +0.018 (t = 0.197, n = 123) |
| `frac_confident_structure` | rho = +0.075 (t = 0.829, n = 123) |
| `n_missense` | rho = +0.083 (t = 0.92, n = 123) |

The stop-gain association collapses from **+0.567 to -0.067** (t = -0.74) and the label-balance
association from +0.376 to +0.018. **So the missense-only score is the clean bar, and the
headline all-changes number should not be used as one.** This is the second independent reason to
prefer it: the first was that missense is the task the project is actually about.

### One thing still unexplained

Even on missense, structural quality does not predict performance: rho = +0.075, t = 0.83, which
at n = 123 is indistinguishable from zero. The sign is at least no longer negative, but a
better-modelled protein still does not give the physics baseline a better score.

The likeliest reason is the one ffff-cases identified, and it is structural rather than
statistical: **an AlphaFold model is a single chain with no partner bound, so a burial feature is
blind by construction to two whole mechanism classes.** A residue at a protein-protein interface
is exposed in the monomer and only becomes buried once the partner arrives, so a burial rule reads
it as "exposed, unconstrained, probably tolerant" - the opposite of the truth. A short linear
motif is worse still: it must sit in a flexible stretch for its partner to reach it, so model
confidence is at the floor exactly there. Improving the model's confidence cannot help a feature
that is looking at the wrong state of the protein.

An honest alternative that cannot be ruled out with this data: with mean MCC near +0.09 and 80% of
labels resting on a single guide, the data may simply lack the power to show a structural-quality
effect of any realistic size. Both explanations argue for the same next step - test burial against
structures of actual COMPLEXES where our 47 genes have them - so the ambiguity does not block
progress, but it should not be written up as settled.


