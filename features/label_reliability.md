# How reliable is a single log fold change, and what score is achievable at best?

This replaces an argument with a number. D-303 showed that 80.5% of labels rest on one guide and
that multi-guide changes score roughly twice as well, which diagnosed noise as the binding
constraint but never sized it; the follow-up rested on 7 gene x cell-line pairs, too few to lean
on. This uses **4266 changes**.

## The idea

If two different guide RNAs make the same amino-acid change, they should report the same biology.
Whatever they disagree about is measurement noise. So correlating one guide's value against the
other's, across many changes, estimates how much of a single measurement is signal - its
**reliability**.

**Why that is a ceiling.** A measurement cannot correlate with the truth better than it correlates
with itself. If a label has reliability *r*, any predictor's observable correlation with it is
capped near **sqrt(r)**, however good the predictor. That converts "the agent scored low" into
"the agent scored low against a ceiling of X", which is the number the box actually needs.

## Independence, checked rather than assumed

ffff-cases found a split-half of +0.939 on BRCA2 that was an artefact: the two "distinct guide
ids" were the same sgRNA in the be3 and be4 libraries. That cannot reach this calculation, and
the check is recorded: every change counted has two or more **distinct guide ids within a single
editor, cell line, screen and library**. On the full table, 4,266 such changes, **zero** with a
repeated guide id, **zero** with a guide id reused across screens (0 excluded).

## Result

- Single-guide reliability (Pearson split-half): **0.6359**
- Spearman version: 0.569
- **Implied ceiling on any correlation with a single-guide label: 0.7974**
- Reliability of the mean of two guides (Spearman-Brown): 0.7774, ceiling 0.8817
- Mean absolute difference between two guides on the same change: **0.3486 LFC** (median 0.2599)
- Non-targeting control standard deviation, for scale: be3/A375 0.4338, be3/HA1E 0.3403, be3/HAP1 0.436, be3/MELJUSO 0.4122, be3/OVCAR8 0.4399, be4/A375 0.4519

## Per editor and cell line

| editor / line | changes | reliability | ceiling sqrt(r) | mean abs inter-guide diff | control SD |
|---|---|---|---|---|---|
| be3/A375 | 711 | 0.6064 | 0.7787 | 0.3571 | 0.4338 |
| be3/HA1E | 711 | 0.5696 | 0.7547 | 0.2976 | 0.3403 |
| be3/HAP1 | 711 | 0.671 | 0.8192 | 0.3968 | 0.436 |
| be3/MELJUSO | 711 | 0.6508 | 0.8067 | 0.3507 | 0.4122 |
| be3/OVCAR8 | 711 | 0.6576 | 0.8109 | 0.3428 | 0.4399 |
| be4/A375 | 711 | 0.6039 | 0.7771 | 0.3538 | 0.4519 |

## And on the binary label the box actually scores

Two independent guides on the same change agree on fatal-versus-not **88.5%** of the time and **disagree 11.5%** of the
time (492 of 4266 changes). Threshold as in the baseline:
the 5th percentile of that line's non-targeting controls.

That disagreement rate is the more alarming number of the two, because the binary label is what
task 1 is scored on. Where two guides for the same change disagree, **one of them is wrong by
construction**, and no agent can be right about both.

## The ceiling for task 1, measured rather than derived

Take guide A's fatal-or-not call and use it to *predict* guide B's, on the same change. Guide A
is a perfect measurement of the same underlying biology, so **no predictor of any kind can beat
this.** Whatever it scores is the ceiling - not inferred from a formula, but the thing itself:

- **Ceiling MCC for the binary task: 0.4408** (n = 4266)
- Physics baseline on missense: 0.0906
- So the baseline reaches **20.6% of what is achievable**

### What this does to the measurement-capacity worry, and it is a correction

I had told the orchestrator and Amit that the box's ability to separate a good agent from a
mediocre one is limited by the screen rather than by the agents. **On these numbers that is
wrong, or at least far weaker than I put it.** A single-guide label has reliability 0.64 and
supports correlations up to about 0.80; the binary task has a measured ceiling well above what
the physics baseline achieves. The baseline is not bumping against a ceiling - **there is a
large amount of room, and the features are genuinely weak.** That is a much better position for
the box to be in: a low score now means something.

What survives of the original worry is narrower and sharper. Two guides disagree on the BINARY
label 11.5% of the time against a fatal base rate near 15%, so for changes sitting near the
threshold the label is close to a coin flip - thresholding a continuous value is what manufactures
that, and it is why **task 2 on the continuous log fold change remains the better headline than
task 1 on the binary label.** Same recommendation as before, now for a measured reason rather
than a suspected one.

